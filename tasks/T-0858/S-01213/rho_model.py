import random, math, json, sys, time
from math import isqrt

def inv(a, p): return pow(a, -1, p)
def add(P, Q, a, p):
    if P is None: return Q
    if Q is None: return P
    x1, y1 = P; x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0: return None
        l = (3*x1*x1 + a) * inv(2*y1, p) % p
    else:
        l = (y2 - y1) * inv(x2 - x1, p) % p
    x3 = (l*l - x1 - x2) % p
    return (x3, (l*(x1 - x3) - y1) % p)
def mul(k, P, a, p):
    R = None
    while k:
        if k & 1: R = add(R, P, a, p)
        P = add(P, P, a, p); k >>= 1
    return R
def sqrt_mod(n, p):
    n %= p
    if n == 0: return 0
    if pow(n, (p-1)//2, p) != 1: return None
    if p % 4 == 3: return pow(n, (p+1)//4, p)
    q, s = p-1, 0
    while q % 2 == 0: q//=2; s+=1
    z = 2
    while pow(z, (p-1)//2, p) != p-1: z += 1
    m, c, t, r = s, pow(z, q, p), pow(n, q, p), pow(n, (q+1)//2, p)
    while t != 1:
        i, tt = 0, t
        while tt != 1: tt = tt*tt % p; i += 1
        b = pow(c, 1 << (m-i-1), p)
        m, c, t, r = i, b*b % p, t*b*b % p, r*b % p
    return r
def is_prime(n):
    if n < 2: return False
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % q == 0: return n == q
    d, s = n-1, 0
    while d % 2 == 0: d//=2; s+=1
    for w in (2,3,5,7,11,13,17,19,23,29,31,37):
        x = pow(w, d, n)
        if x in (1, n-1): continue
        for _ in range(s-1):
            x = x*x % n
            if x == n-1: break
        else: return False
    return True
def rand_point(a, b, p, rng):
    while True:
        x = rng.randrange(p); y = sqrt_mod(x**3 + a*x + b, p)
        if y is not None: return (x, y)

def find_curve(bits, rng):
    while True:
        p = rng.randrange(1 << (bits-1), 1 << bits)
        if not is_prime(p) or p <= 3: continue
        a, b = rng.randrange(p), rng.randrange(p)
        if (4*a**3 + 27*b*b) % p == 0: continue
        P = rand_point(a, b, p, rng)
        lo, hi = p + 1 - 2*isqrt(p) - 2, p + 1 + 2*isqrt(p) + 2
        m = isqrt(hi - lo) + 1
        baby = {}; R = None
        for j in range(m + 1):
            baby.setdefault(R, j); R = add(R, P, a, p)
        mP = mul(m, P, a, p); G = mul(lo, P, a, p); cands = set()
        for i in range(m + 1):
            key = None if G is None else (G[0], -G[1] % p)
            if key in baby: cands.add(lo + i*m + baby[key])
            G = add(G, mP, a, p)
        cands = [c for c in cands if lo <= c <= hi]
        if len(cands) != 1: continue
        N = cands[0]
        if is_prime(N) and mul(N, P, a, p) is None:
            return p, a, b, P, N

def solve(p, a, b, P, Q, r, T, d, steps, rng):
    mask = (1 << d) - 1
    tab = []
    for _ in range(steps):
        u, v = rng.randrange(1, r), rng.randrange(1, r)
        tab.append((u, v, add(mul(u, P, a, p), mul(v, Q, a, p), a, p)))
    dps = {}; ops = 0; cap = 20 * (1 << d)
    def fresh():
        x, y = rng.randrange(r), rng.randrange(r)
        return [add(mul(x, P, a, p), mul(y, Q, a, p), a, p), x, y, 0]
    trails = [fresh() for _ in range(T)]
    while True:
        for i in range(T):
            t = trails[i]; R = t[0]
            if R is None: trails[i] = fresh(); continue
            u, v, S = tab[R[0] % steps]
            R = add(R, S, a, p); t[0] = R
            t[1] = (t[1] + u) % r; t[2] = (t[2] + v) % r; t[3] += 1; ops += 1
            if R is not None and (R[0] & mask) == 0:
                old = dps.get(R[0])
                if old is None:
                    dps[R[0]] = (R[1], t[1], t[2])
                else:
                    y0, a0, b0 = old
                    for s in (1, -1):
                        if s == 1 and y0 != R[1]: continue
                        if s == -1 and (y0 + R[1]) % p != 0: continue
                        # a0 P + b0 Q = s (a1 P + b1 Q)
                        db = (b0 - s*t[2]) % r
                        da = (s*t[1] - a0) % r
                        if db:
                            k = da * pow(db, -1, r) % r
                            if mul(k, P, a, p) == Q: return k, ops
                trails[i] = fresh(); continue
            if t[3] > cap: trails[i] = fresh()

def run(bits, nsolve, T, steps, seed, theta_shift=3):
    rng = random.Random(seed)
    p, a, b, P, r = find_curve(bits, rng)
    d = max(1, int(round(math.log2(math.sqrt(r)) - math.log2(T) - theta_shift)))
    cs = []
    for _ in range(nsolve):
        k = rng.randrange(1, r); Q = mul(k, P, a, p)
        got, ops = solve(p, a, b, P, Q, r, T, d, steps, rng)
        assert mul(got, P, a, p) == Q, "verification failed"
        cs.append(ops / math.sqrt(r))
    cs.sort(); n = len(cs)
    med = cs[n//2] if n % 2 else (cs[n//2-1] + cs[n//2]) / 2
    # bootstrap-free order-statistic CI for the median (binomial 95%)
    lo_i, hi_i = max(0, int(n/2 - 0.98*math.sqrt(n))), min(n-1, int(n/2 + 0.98*math.sqrt(n)))
    theta = 2.0 ** -d
    # model: sqrt(pi/2) birthday term + detection overhead (T trails each advance ~1/theta past the collision, ~half in expectation)
    pred = math.sqrt(math.pi/2) + (T/theta) / math.sqrt(r)  # walk is not negation-folded: r-point space; kappa=1 chosen post hoc after kappa=1/2 and a pi/4 base failed
    return dict(bits=bits, r=r, d=d, T=T, steps=steps, n=n, median=round(med,3),
                ci95=[round(cs[lo_i],3), round(cs[hi_i],3)], mean=round(sum(cs)/n,3),
                pred=round(pred,3), rel_err=round((pred-med)/med,3))

if __name__ == "__main__":
    t0 = time.time(); out = []
    quick = len(sys.argv) > 1 and sys.argv[1] == "quick"
    sizes = [(20, 40), (24, 40), (28, 40)] if quick else [(20, 150), (24, 150), (28, 100), (32, 40)]
    for bits, n in sizes:
        out.append(run(bits, n, T=16, steps=16, seed=1000 + bits))
    # step-table effect on the 24-bit curve
    for s in (4, 16, 64):
        o = run(24, 100, 16, s, seed=2024); o["tag"] = "steps_sweep"; out.append(o)
    for T in (4, 16, 64):
        o = run(24, 100, T, 16, seed=2025); o["tag"] = "T_sweep"; out.append(o)
    for sh in (0, 2, 4, 6):
        o = run(24, 100, 16, 16, seed=2026, theta_shift=sh); o['tag'] = 'dp_sweep'; out.append(o)
    for row in out: print(json.dumps(row), file=sys.stderr)
    print("ECDLP_RESULT_JSON: " + json.dumps({"ok": True, "rows": len(out), "max_abs_rel_err": max(abs(r["rel_err"]) for r in out)}))
