#!/usr/bin/env python3
"""G6 (order-6 automorphism) class-rho campaign with a shared distinguished-point table.

Setting: E/F_p : y^2 = x^3 + b, a j = 0 curve with p = 1 mod 3 and prime group order r.
The automorphism phi(x, y) = (beta x, y), beta^3 = 1, acts on E(F_p) = <P> as multiplication
by a scalar lam with lam^2 + lam + 1 = 0 mod r.  The class of a point is {+-R, +-phi R,
+-phi^2 R}, i.e. the unordered triple of x-coordinates {x, beta x, beta^2 x}; the class has 6
points because r does not divide lam - 1.  A class has N = (r - 1) / 6 + 1 elements.

Walk bookkeeping.  A walk state is (point, alpha, offset) with the invariant

    point  =  [alpha] * ( Q + [offset] P ),      alpha in {+-1, +-lam, +-lam^2}.

Adding a step [s]P:      offset += s * alpha^{-1}          (alpha unchanged)
Canonicalising a class:  point <- [nu] point,  alpha <- nu * alpha,  nu in {+-lam^j}

so a state whose class equals a table entry (class_x -> a) with canonical representative [a]P
satisfies [alpha](Q + [offset]P) = [a]P, hence n = a * alpha^{-1} - offset mod r.

Table walk: alpha = 1, offset = a0, so a table record (class_x -> a) means the canonical
representative is exactly [a]P.

Memory-bounded table: the number of stored distinguished points D is capped by `max_table`
so that D is set by RAM, not by sqrt(M N).
"""
import json, math, random, time

# ---------------------------------------------------------------- field / curve basics
def inv(x, p): return pow(x % p, p - 2, p)

def sqrt_mod(x, p):
    x %= p
    if x == 0: return 0
    if pow(x, (p - 1) // 2, p) != 1: return None
    if p % 4 == 3: return pow(x, (p + 1) // 4, p)
    q = p - 1; s = 0
    while q % 2 == 0: q //= 2; s += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1: z += 1
    m = s; c = pow(z, q, p); t = pow(x, q, p); r = pow(x, (q + 1) // 2, p)
    while t != 1:
        i = 0; tt = t
        while tt != 1: tt = tt * tt % p; i += 1
        bb = pow(c, 1 << (m - i - 1), p)
        m = i; c = bb * bb % p; t = t * c % p; r = r * bb % p
    return r

def is_prime(n):
    if n < 2: return False
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % q == 0: return n == q
    d = n - 1; s = 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x = pow(a, d, n)
        if x in (1, n - 1): continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1: break
        else: return False
    return True

def add(Pt, Qt, p):
    x1, y1 = Pt; x2, y2 = Qt
    if x1 == x2:
        if (y1 + y2) % p == 0: return None
        lam = (3 * x1 * x1) * inv(2 * y1, p) % p
    else:
        lam = (y2 - y1) * inv(x2 - x1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    return (x3, (lam * (x1 - x3) - y1) % p)

def mul(Pt, k, p):
    R = None; Q = Pt
    while k:
        if k & 1: R = Q if R is None else add(R, Q, p)
        Q = add(Q, Q, p); k >>= 1
    return R

# ---------------------------------------------------------------- j = 0 curve generator
def gen_j0(bits, seed=0, want_prime_order=True):
    """p = 1 mod 3, E: y^2 = x^3 + b with derivative 6x^2 = 0 only at x = 0, b != 0; prime order."""
    rng = random.Random(seed)
    while True:
        p = rng.getrandbits(bits) | (1 << (bits - 1)) | 1
        while p % 3 != 1:
            p += 2
        if not is_prime(p): continue
        b = rng.randrange(1, p)
        if (4 * 0 + 27 * b * b) % p == 0: continue
        N = order_hasse(p, b, rng)
        if N is None or not is_prime(N): continue
        # generator
        for _ in range(50):
            x = rng.randrange(0, p)
            y = sqrt_mod((x * x * x + b) % p, p)
            if y is None: continue
            Pt = (x, y)
            if mul(Pt, N, p) is None:
                k = rng.randrange(2, N)
                return {"p": p, "b": b, "r": N, "P": Pt, "Q": mul(Pt, k, p), "n": k}
    return None

def order_hasse(p, b, rng):
    """Point count by locating ord(R) in the Hasse interval."""
    W = 2 * math.isqrt(p) + 2
    m = math.isqrt(4 * W) + 1
    x = rng.randrange(0, p)
    y = sqrt_mod((x * x * x + b) % p, p)
    if y is None: return None
    R = (x, y)
    L = p + 1 - W
    baby = {}
    cur = None
    for j in range(m):
        baby[cur if cur is not None else "O"] = j
        cur = R if cur is None else add(cur, R, p)
        if cur is None: break
    mR = mul(R, m, p)
    negmR = (mR[0], (-mR[1]) % p)
    V = mul(R, L, p)
    V = None if V is None else (V[0], (-V[1]) % p)
    for i in range(0, (2 * W) // m + 3):
        key = V if V is not None else "O"
        if key in baby:
            N = L + i * m + baby[key]
            if N > 1 and mul(R, N, p) is None:
                return N
        V = add(V, negmR, p) if V is not None else None
    return None

# ---------------------------------------------------------------- G6 machinery
def cube_root_unity(p):
    """beta != 1 with beta^3 = 1 mod p (p = 1 mod 3)."""
    g = 2
    while True:
        beta = pow(g, (p - 1) // 3, p)
        if beta != 1 and (beta * beta + beta + 1) % p == 0:
            return beta
        g += 1

def lam_scalar(p, b, r, P, beta):
    """lam with phi(P) = [lam]P for phi(x,y) = (beta x, y); solve lam^2 + lam + 1 = 0 mod r."""
    # roots of x^2 + x + 1 mod r: (2x + 1)^2 = -3
    s = sqrt_mod((r - 3) % r, r)
    if s is None:
        return None
    cands = [(( -1 + s) * inv(2, r)) % r, ((-1 - s) * inv(2, r)) % r]
    phiP = ((beta * P[0]) % p, P[1])
    for lam in cands:
        if mul(P, lam, p) == phiP:
            return lam
    return None

def canon_class(x, y, p, beta, betasq):
    """Return (x_c, y_c, j, neg) with (x_c, y_c) = nu * (x, y), nu = (-1)^neg * phi^j."""
    xs = [x, (beta * x) % p, (betasq * x) % p]
    j = 0
    if xs[1] < xs[j]: j = 1
    if xs[2] < xs[j]: j = 2
    xc = xs[j]
    yc = y
    neg = 0
    if yc > (p - 1) // 2:
        yc = p - yc; neg = 1
    return xc, yc, j, neg

def build_steps(p, b, r, P, ntab, seed):
    rng = random.Random(seed)
    steps = []
    for _ in range(ntab):
        s = rng.randrange(1, max(2, r // 3))
        Pt = mul(P, s, p)
        steps.append((Pt[0], Pt[1], s))
    return steps

def class_hash(x, ntab):
    return ((x * 0x9E3779B97F4A7C15) >> 20) % ntab

# ---------------------------------------------------------------- campaign
def campaign(cfg, M, D_target, dp_bits, seed=1, timeout=3600):
    """Build a memory-bounded DP table of <= D_target class distinguished points, then solve
    M targets that share it.  Returns work counters and verified scalars."""
    p, b, r, P = cfg["p"], cfg["b"], cfg["r"], cfg["P"]
    beta, betasq = cfg["beta"], cfg["betasq"]
    lam = cfg["lam"]
    steps_tab = cfg["steps"]
    ntab = len(steps_tab)
    rng = random.Random(seed)
    t0 = time.time()
    table = {}
    work = 0
    # ---- table build: alpha = 1, offset = a0
    a0 = rng.randrange(1, r)
    R = mul(P, a0, p); acoef = a0
    while len(table) < D_target and work < timeout * 10**6:
        x, y = R
        i = class_hash(canon_class(x, y, p, beta, betasq)[0], ntab)
        si, ti, s = steps_tab[i]
        R2 = add(R, (si, ti), p)
        acoef = (acoef + s) % r
        xc, yc, j, neg = canon_class(R2[0], R2[1], p, beta, betasq)
        if j:
            for _ in range(j):
                acoef = acoef * lam % r
        if neg:
            acoef = (-acoef) % r
        R = (xc, yc)
        work += 1
        if (xc & ((1 << dp_bits) - 1)) == 0:
            table.setdefault(xc, acoef)
    D = len(table)
    # ---- target searches
    targets = cfg["targets"][:M]
    solved = []
    twork = 0
    for (Q, n_true) in targets:
        alpha = 1; offset = 0
        R = Q
        alpha_inv = inv(alpha, r)
        while True:
            x, y = R
            i = class_hash(canon_class(x, y, p, beta, betasq)[0], ntab)
            si, ti, s = steps_tab[i]
            R2 = add(R, (si, ti), p)
            offset = (offset + s * alpha_inv) % r
            xc, yc, j, neg = canon_class(R2[0], R2[1], p, beta, betasq)
            nu = 1
            for _ in range(j):
                nu = nu * lam % r
            if neg:
                nu = (-nu) % r
            alpha = alpha * nu % r
            alpha_inv = inv(alpha, r)
            R = (xc, yc)
            twork += 1
            if (xc & ((1 << dp_bits) - 1)) == 0:
                a = table.get(xc)
                if a is not None:
                    n = (a * inv(alpha, r) - offset) % r
                    ok = mul(P, n, p) == Q
                    solved.append((n, ok, n == n_true))
                    break
            if twork > timeout * 10**6:
                solved.append((None, False, False)); break
    return {"M": M, "D": D, "table_work": work, "target_work": twork,
            "total": work + twork, "solved": solved,
            "all_verified": all(s[1] for s in solved), "seconds": round(time.time() - t0, 3)}

def make_cfg(bits, seed=7, M_max=64, ntab=32, dp_extra=0):
    curve = gen_j0(bits, seed)
    p, b, r, P = curve["p"], curve["b"], curve["r"], curve["P"]
    beta = cube_root_unity(p)
    betasq = beta * beta % p
    lam = lam_scalar(p, b, r, P, beta)
    assert lam is not None, "no cube root scalar"
    steps = build_steps(p, b, r, P, ntab, seed + 11)
    targets = []
    for idx in range(M_max):
        k = random.Random(seed * 1000 + idx).randrange(2, r)
        targets.append((mul(P, k, p), k))
    return {"p": p, "b": b, "r": r, "P": P, "beta": beta, "betasq": betasq,
            "lam": lam, "steps": steps, "targets": targets, "curve": curve}

if __name__ == "__main__":
    cfg = make_cfg(32, seed=5, M_max=8)
    print(json.dumps({"p": cfg["p"], "r": cfg["r"], "lam": cfg["lam"]}))
    for dp in (6, 8):
        for M in (1, 4):
            D = int(math.sqrt(M * ((cfg["r"] - 1) // 6 + 1)))
            out = campaign(cfg, M, max(64, D // 4096), dp, seed=3)
            print(json.dumps({k: out[k] for k in ("M", "D", "table_work", "target_work", "total", "all_verified", "seconds")}))
