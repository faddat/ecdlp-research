"""T-0835: word-level operation accounting for p = 2^k - c, folded vs generic (Montgomery) reduction.
Word size w = 32 bits (limb count L = ceil(k/32)). Counted: word multiplies (m), word adds (a).
No o(sqrt(r)) claim is made or implied."""
import json, math, random, sys, time, statistics
W = 32; BASE = 1 << W; MASK = BASE - 1

def is_prime(n):
    if n < 2: return False
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % q == 0: return n == q
    d, s = n-1, 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x = pow(a, d, n)
        if x in (1, n-1): continue
        for _ in range(s-1):
            x = x*x % n
            if x == n-1: break
        else: return False
    return True

def limbs(x, n): return [(x >> (W*i)) & MASK for i in range(n)]
def val(ls): return sum(v << (W*i) for i, v in enumerate(ls))

class Cnt:
    def __init__(self): self.m = 0; self.a = 0

def mul_limbs(x, y, c):
    """schoolbook product of two limb vectors, counts word mult / word add"""
    r = [0]*(len(x)+len(y))
    for i, xi in enumerate(x):
        carry = 0
        for j, yj in enumerate(y):
            t = xi*yj + r[i+j] + carry; c.m += 1; c.a += 2
            r[i+j] = t & MASK; carry = t >> W
        r[i+len(y)] += carry
    return r

def fold_reduce(prod, k, cc, c):
    """reduce prod (< 2^(2k)) mod 2^k - cc with cc single-word: x = hi*2^k + lo -> lo + hi*cc, repeat.
    Returns (value, folds). The product hi*cc is a (limbs(hi) x 1-word) multiply."""
    folds = 0; x = prod
    while x >> k:
        hi = x >> k; lo = x & ((1 << k) - 1)
        nl = (hi.bit_length() + W - 1)//W or 1
        c.m += nl; c.a += 2*nl  # hi * cc : one word mult per limb of hi (+carry adds)
        c.a += max(nl, (k + W - 1)//W)  # add lo
        x = lo + hi*cc; folds += 1
    # final conditional subtraction(s) of p
    p = (1 << k) - cc
    L = (k + W - 1)//W
    while x >= p: x -= p; c.a += L
    c.a += L  # compare
    return x, folds

def redc(T, p, L, pinv, c):
    """word-serial Montgomery REDC on limb vector T (len 2L) -- counts word mults"""
    t = T[:] + [0]
    pl = limbs(p, L)
    for i in range(L):
        m = (t[i]*pinv) & MASK; c.m += 1
        carry = 0
        for j in range(L):
            s = t[i+j] + m*pl[j] + carry; c.m += 1; c.a += 2
            t[i+j] = s & MASK; carry = s >> W
        k_ = i+L
        while carry:
            s = t[k_] + carry; t[k_] = s & MASK; carry = s >> W; k_ += 1; c.a += 1
    res = val(t[L:])
    if res >= p: res -= p; c.a += L
    c.a += L
    return res

def count_mul(k, cc, n, rng):
    p = (1 << k) - cc; L = (k + W - 1)//W
    R = 1 << (W*L); pinv = (-pow(p, -1, BASE)) % BASE
    fm = []; fa = []; ff = []; gm = []; ga = []; pm = None
    for _ in range(n):
        x, y = rng.randrange(p), rng.randrange(p)
        c1 = Cnt(); pr = mul_limbs(limbs(x, L), limbs(y, L), c1); pm = c1.m
        c2 = Cnt(); r1, f = fold_reduce(val(pr), k, cc, c2)
        assert r1 == x*y % p, "fold wrong"
        c3 = Cnt(); xm, ym = x*R % p, y*R % p
        pr2 = mul_limbs(limbs(xm, L), limbs(ym, L), Cnt())
        r2 = redc(pr2 + [0]*0, p, L, pinv, c3)
        assert r2 == xm*ym*pow(R, -1, p) % p, "redc wrong"
        fm.append(c2.m); fa.append(c2.a); ff.append(f); gm.append(c3.m); ga.append(c3.a)
    return dict(k=k, c=cc, L=L, product_m=pm, fold_m_min=min(fm), fold_m_mean=round(statistics.mean(fm), 3), fold_m_max=max(fm),
                folds_min=min(ff), folds_mean=round(statistics.mean(ff), 3), folds_max=max(ff),
                redc_m=gm[0], redc_m_const=len(set(gm)) == 1, redc_a_mean=round(statistics.mean(ga), 2), fold_a_mean=round(statistics.mean(fa), 2))

# per-addition field-op model, affine batched (Montgomery batch inversion over n additions):
#   per addition: 3M (batch: prefix, back-multiply x2) + 1M (lambda) + 1S (lambda^2) + 1M (lambda*(x1-x3)) = 5M + 1S, plus 1 inversion / n
def per_add(Mw, Sw): return 5*Mw + Sw
def timing(k, cc, rng, n=20000):
    p = (1 << k) - cc; L = (k + W - 1)//W; R = 1 << (W*L)
    xs = [rng.randrange(p) for _ in range(n)]; ys = [rng.randrange(p) for _ in range(n)]
    t = time.perf_counter()
    for x, y in zip(xs, ys):
        z = x*y; hi = z >> k
        while hi: z = (z & ((1 << k)-1)) + hi*cc; hi = z >> k
        if z >= p: z -= p
    tf = time.perf_counter() - t
    t = time.perf_counter()
    for x, y in zip(xs, ys): z = x*y % p
    tg = time.perf_counter() - t
    return tf, tg

def main():
    t0 = time.time(); rng = random.Random(20261214)
    table = []; ok = True
    ks = list(range(24, 65, 4))
    for k in ks:
        found = []
        cc = 1
        while len(found) < 2:           # two smallest c with p prime, p = 1 mod 3
            cc += 2; p = (1 << k) - cc
            if p % 3 == 1 and is_prime(p): found.append(cc)
        for cc in found:
            table.append(count_mul(k, cc, 3000, rng))
    # one representative c per k for the symbolic table
    rep = {}
    for t in table: rep.setdefault(t["k"], t)
    rows = []
    for k, t in sorted(rep.items()):
        L = t["L"]
        sym_prod = L*L; sym_redc = L*L + L
        ok &= (t["product_m"] == sym_prod and t["redc_m"] == sym_redc)
        Mf = sym_prod + t["fold_m_mean"]; Mg = sym_prod + sym_redc
        rows.append(dict(k=k, L=L, product_m=sym_prod, redc_m=sym_redc, fold_m_mean=t["fold_m_mean"], fold_m_max=t["fold_m_max"],
                         mulmod_generic_m=Mg, mulmod_folded_m_mean=round(Mf, 2), add_generic_m=per_add(Mg, Mg), add_folded_m=round(per_add(Mf, Mf), 2),
                         ratio_m=round(per_add(Mf, Mf)/per_add(Mg, Mg), 3)))
    for t in table: print(json.dumps(t), file=sys.stderr)
    for r in rows: print(json.dumps(r), file=sys.stderr)
    tr = []
    for t in table:
        k, cc = t["k"], t["c"]
        if k not in (24, 32, 48, 64) or any(x[0] == k for x in tr): continue
        p = (1 << k) - cc; L = (k + W - 1)//W; R = 1 << (W*L); pinv = (-pow(p, -1, BASE)) % BASE
        prods = [mul_limbs(limbs(rng.randrange(p), L), limbs(rng.randrange(p), L), Cnt()) for _ in range(4000)]
        t1 = time.perf_counter()
        for pr in prods: fold_reduce(val(pr), k, cc, Cnt())
        tf = time.perf_counter() - t1
        t1 = time.perf_counter()
        for pr in prods: redc(pr, p, L, pinv, Cnt())
        tg = time.perf_counter() - t1
        tr.append((k, round(tf/tg, 2)))
    print("wall-clock reduction-only folded/generic, same Python limb-level code (interpreter-bound, indicative):", tr, file=sys.stderr)
    # walk cost: ops(walk) = c0*sqrt(r) additions; time = ops * per_add; a constant-factor field gain f scales time by 1/f, exponent stays 1/2
    r = 1 << 40; walk = {"adds": "c0*sqrt(r)", "time_ratio_equals_field_ratio": True}
    print(json.dumps(dict(ok=bool(ok), k_values=len(rep), configs=len(table), products_per_config=3000,
                          max_ratio_m=max(x["ratio_m"] for x in rows), min_ratio_m=min(x["ratio_m"] for x in rows),
                          reduction_time_ratio=tr, secs=round(time.time()-t0, 1)), separators=(",", ":")))
main()
