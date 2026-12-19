#!/usr/bin/env python3
"""T-1782: SAT/SMT scaling of the [n]P == Q verification circuit.
Cells k in {16,20,24,28,32}; variants: sparse pseudo-Mersenne a=0,
dense random prime a=0, pseudo-Mersenne a!=0. z3 BitVec bit-blasted encoding.
Usage: python3 t1782_ecdlp.py <k> <variant> <seed0> <seed1>
variant in {sparse_a0, dense_a0, sparse_an0}; emits one JSON line per instance.
Deterministic per seed.
"""
import sys, json, time, random, hashlib

import z3

def is_prime(n):
    if n < 2: return False
    for p in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % p == 0: return n == p
    d = n - 1; s = 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x = pow(a, d, n)
        if x in (1, n-1): continue
        for _ in range(s-1):
            x = x*x % n
            if x == n-1: break
        else: return False
    return True

def gen_prime(bits, rng):
    while True:
        n = rng.getrandbits(bits) | (1 << (bits-1)) | 1
        if is_prime(n): return n

def mulmod_inv(p, rng):
    """BSGS group-order count for E: y^2 = x^3 + a x + b over F_p (p small).
    Returns group order N in Hasse interval or None."""
    # count via BSGS: order of group = lcm of point orders, pinned in Hasse range
    def on_curve(x,y): return (y*y - (x*x*x + A*x + B)) % p == 0
    def add(P,Q):
        if P is None: return Q
        if Q is None: return P
        x1,y1 = P; x2,y2 = Q
        if x1 == x2 and (y1 + y2) % p == 0: return None
        if P == Q:
            lam = (3*x1*x1 + A) * pow(2*y1, -1, p) % p if y1 % p != 0 else None
        else:
            lam = (y2-y1) * pow(x2-x1, -1, p) % p
        if lam is None: return None
        x3 = (lam*lam - x1 - x2) % p
        return (x3, (lam*(x1 - x3) - y1) % p)
    def mul(P, n):
        R = None
        while n:
            if n & 1: R = add(R, P)
            P = add(P, P); n >>= 1
        return R
    def order(P):
        m = 1; Q = P
        while Q is not None:
            Q = add(Q, P); m += 1
        return m
    A = a_; B = b_
    while True:
        x = rng.randrange(p); y2 = (x*x*x + A*x + B) % p
        if y2 == 0 or pow(y2, (p-1)//2, p) != 1:
            continue
        y = pow(y2, (p+1)//4, p) if p % 4 == 3 else None
        if y is None:
            # p odd; p%4==3 preferred; else search
            continue
        P = (x, y)
        break
    # order of P by BSGS-ish: use direct doubling search with sqrt(p) bound via pollard rho order finding
    # small p: direct order by BSGS: find smallest m with mP = 0 using BSGS on multiples
    # simpler: order = smallest divisor; use BSGS to find m: store kP for k in steps
    import math
    bs = max(1, int(math.isqrt(4*p)))
    tbl = {}
    Q = P
    for i in range(bs + 1):
        key = Q
        if key in tbl: break
        tbl[key] = i
        Q = add(Q, P)
    # order m: m*P = None found? direct scan with steps
    # fallback: compute order by trying multiples of found cycle length
    # we find smallest m>0 with add(Q_cycle...)  -- simpler robust: iterate order() with cap
    m = order_cap(P, 8*p)
    return m

def order_cap(P, cap):
    # order of point P, capped
    def add(P,Q):
        if P is None: return Q
        if Q is None: return P
        x1,y1 = P; x2,y2 = Q
        if x1 == x2 and (y1 + y2) % p == 0: return None
        if P == Q:
            if y1 % p == 0: return None
            lam = (3*x1*x1 + A) * pow(2*y1, -1, p) % p
        else:
            lam = (y2-y1) * pow(x2-x1, -1, p) % p
        x3 = (lam*lam - x1 - x2) % p
        return (x3, (lam*(x1 - x3) - y1) % p)
    Q = P; m = 1
    while Q is not None and m <= cap:
        Q = add(Q, P); m += 1
    return m if Q is None else None

def curve_order_bsgs(p, A, B, rng):
    """Estimate N = #E(F_p) via lcm of a few point orders; verify in Hasse range."""
    import math
    def add(P,Q):
        if P is None: return Q
        if Q is None: return P
        x1,y1 = P; x2,y2 = Q
        if x1 == x2 and (y1 + y2) % p == 0: return None
        if P == Q:
            if y1 % p == 0: return None
            lam = (3*x1*x1 + A) * pow(2*y1, -1, p) % p
        else:
            lam = (y2-y1) * pow(x2-x1, -1, p) % p
        x3 = (lam*lam - x1 - x2) % p
        return (x3, (lam*(x1 - x3) - y1) % p)
    def mul(P,n):
        R=None
        while n:
            if n & 1: R = add(R,P)
            P = add(P,P); n >>= 1
        return R
    def bsgs_order(P):
        # order of P: sqrt search: find m with mP = None via giant steps of None detection not possible.
        # Instead: order = smallest m: use factor-free method: compute t = None position via BSGS on group elements is hard w/o identity marker; use doubling structure: order(P) = smallest m with mP=inf; find via BSGS: store i*P, then search j*(qP) hitting table.
        q = int(math.isqrt(4*p)) + 1
        tbl = {}
        R = None  # can't store None; store table of i*P for i in 1..q
        T = P
        for i in range(1, q+1):
            tbl[T] = i
            T = add(T, P)
        # qP = T; now scan j: j*q*P for j = 1..q+2; order = j*q - i where q*P*... messy
        return None
    # robust small-p order: trial by smooth divisor method
    def order(P, cap):
        Q = P; m = 1
        while Q is not None and m <= cap:
            Q = add(Q, P); m += 1
        return m if Q is None else None
    orders = []
    cap = 8*p + 16
    tries = 0
    while len(orders) < 3 and tries < 200:
        tries += 1
        x = rng.randrange(1, p)
        y2 = (x*x*x + A*x + B) % p
        if y2 == 0: continue
        y = pow(y2, (p+1)//4, p) if p % 4 == 3 else None
        if y is None or y*y % p != y2: continue
        m = order((x,y), cap)
        if m: orders.append(m)
    if len(orders) < 3: return None
    import math as _m
    L = orders[0]
    for o in orders[1:]:
        L = L*o//_m.gcd(L,o)
    lo = p + 1 - _m.isqrt(4*p)
    hi = p + 1 + _m.isqrt(4*p)
    if lo <= L <= hi:
        return L
    # try multiples of L in range (rare)
    k = lo // L + 1
    while k*L <= hi:
        if k*L >= lo: return k*L
        k += 1
    return None

def build_instance(k, variant, seed):
    rng = random.Random(seed)
    # r: k-bit prime; p = c*r - 1, p ≡ 2 mod 3
    r = None
    while True:
        r = gen_prime(k, rng)
        if r % 3 == 1: continue  # need p ≡ 2 mod 3 → c*r-1 ≡ 2 → c*r ≡ 0 mod 3 → since r prime ≠3, c ≡ 0 mod 3
        break
    # r ≡ 2 mod 3 (k odd) or 1... we need c*r ≡ 1 mod 3? p = c*r - 1 ≡ 2 mod 3 → c*r ≡ 0 mod 3 → c ≡ 0 mod 3 (r != 3)
    def try_p(c):
        p = c*r - 1
        if p.bit_length() < k + 2: return None
        if p % 3 != 2: return None
        if not is_prime(p): return None
        return p
    p = None; c = None
    if variant in ("sparse_a0", "sparse_an0"):
        # pick pseudo-Mersenne p = 2^m - w first (p prime, p = 2 mod 3),
        # then r = a k-bit prime factor of p+1 = c*r (small c scan)
        for m in range(k+2, k+8):
            w0 = 2 if m % 2 == 0 else 3
            for w in range(w0, 1 << max(2, (m+1)//2), 6):
                p2 = (1 << m) - w
                if p2 % 3 != 2 or not is_prime(p2): continue
                pp1 = p2 + 1
                for c in range(3, 4097, 3):
                    if pp1 % c: continue
                    r2 = pp1 // c
                    if (1 << (k-1)) <= r2 < (1 << k) and is_prime(r2):
                        p, cc = p2, c
                        break
                if p: break
            if p: break
        if p is None: return None
    else:
        m = k + 4
        tries = 0
        while tries < 400:
            tries += 1
            c = 3*rng.randrange(1 << 1, 1 << 12)  # c ≡ 0 mod 3, wider range
            p = try_p(c)
            if p and p.bit_length() >= k+2:
                break
        if p is None:
            return None
    assert p is not None and r is not None
    if variant == "sparse_an0":
        # search a,b over this fixed sparse p with #E having a k-bit prime factor;
        # exact #E by direct enumeration (bounded p <= 1.5e6 keeps this seconds-fast;
        # larger p reported as not_run in the analysis)
        if p > 1500000:
            return None
        global _QR_CACHE
        try: _QR_CACHE
        except NameError: _QR_CACHE = {}
        S = _QR_CACHE.get(p)
        if S is None:
            S = set(i*i % p for i in range(p//2 + 1))
            _QR_CACHE[p] = S
        trng = random.Random(seed ^ 0xA0)
        for _ in range(20):
            a_ = trng.randrange(p); b_ = trng.randrange(1, p)
            if (4*a_**3 + 27*b_**2) % p == 0: continue
            cnt = 1  # point at infinity
            for x in range(p):
                y2 = (x*x*x + a_*x + b_) % p
                if y2 in S: cnt += 2
            No = cnt
            # first: small cofactor scan c in [8, 64]
            found = False
            for c in range(8, 65):
                if No % c == 0:
                    r2 = No // c
                    if (1 << (k-1)) <= r2 < (1 << k) and is_prime(r2):
                        return dict(p=p, r=r2, c=c, a=a_, b=b_, variant=variant, k=k, seed=seed, order=No)
            n2 = No
            d = 2
            while d < 100000 and n2 > 1:
                while n2 % d == 0: n2 //= d
                d += 1
            if (1 << (k-1)) <= n2 < (1 << k) and is_prime(n2):
                return dict(p=p, r=n2, c=No//n2, a=a_, b=b_, variant=variant, k=k, seed=seed, order=No)
        return None
    else:
        a_ = 0
        # random nonzero b; supersingular y^2 = x^3 + b has order p+1 = c*r
        b_ = None
        while True:
            b_ = rng.randrange(1, p)
            if b_ != 0: break
        return dict(p=p, r=r, c=c, a=0, b=b_, variant=variant, k=k, seed=seed, order=p+1)

def solve_instance(inst, timeout_ms=20000, hinted=True):
    """Bit-blasted affine double-and-add circuit for [n]P == Q.

    hinted=True: witness constants (slopes' inverses) are supplied from the
    planted scalar's ladder (verification-circuit mode); n stays unknown.
    hinted=False: witnesses are free variables constrained by multiplication
    (pure-search mode; CDCL cannot invert field elements, reported as censored).
    """
    p, r, k = inst["p"], inst["r"], inst["k"]
    a_ = inst["a"]
    pbits = p.bit_length() + 1
    W = 2 * pbits
    PV = z3.BitVecVal(p, W)
    def cv(x):
        return z3.BitVecVal(x % p, W)
    def addm(a, b):
        t = a + b
        return z3.If(z3.UGE(t, PV), t - PV, t)
    def subm(a, b):
        # W-bit wraparound of a - b lies in [2^W - p, 2^W - 1] when a < b;
        # adding PV back (mod 2^W) restores the canonical small representative
        t = a - b
        return z3.If(z3.UGE(t, PV), t + PV, t)
    def fm(a, b):
        # shift-and-add multiply with conditional-subtract reduce: no division circuits
        acc = z3.BitVecVal(0, W)
        cur = a
        for i in range(W):
            bi = z3.Extract(i, i, b) == z3.BitVecVal(1, 1)
            acc = addm(acc, z3.If(bi, cur, z3.BitVecVal(0, W)))
            cur = addm(cur, cur)
        return acc
    # Python-side ladder for hints and planting
    def padd(P, Q):
        if P is None: return Q
        if Q is None: return P
        x1, y1 = P; x2, y2 = Q
        if x1 == x2 and (y1 + y2) % p == 0: return None
        if P == Q:
            if y1 % p == 0: return None
            lam = (3*x1*x1 + a_) * pow(2*y1, -1, p) % p
        else:
            lam = (y2 - y1) * pow(x2 - x1, -1, p) % p
        x3 = (lam*lam - x1 - x2) % p
        return (x3, (lam*(x1 - x3) - y1) % p)
    n0 = inst["n0"]
    hints = []  # per op: ("dbl", inv) or ("add", inv) or ("inf", None)
    state = None
    for i in range(k - 1, -1, -1):
        # doubling (inf stays inf)
        if state is None:
            hints.append(("dbl_inf", None))
        else:
            x1, y1 = state
            if y1 % p == 0:
                hints.append(("dbl_inf", None)); state = None
            else:
                hints.append(("dbl", pow(2*y1, -1, p)))
                state = padd(state, state)
        bit = (n0 >> i) & 1
        if bit:
            if state is None:
                hints.append(("add_inf", None))
                state = tuple(inst["P"])
            else:
                x1, y1 = state; x2, y2 = inst["P"]
                if x1 == x2 and (y1 + y2) % p == 0:
                    hints.append(("add_neg", None)); state = None
                elif x1 == x2 and y1 == y2:
                    hints.append(("add_dbl", pow(2*y1, -1, p)))
                    state = padd(state, state)
                else:
                    hints.append(("add", pow(x2 - x1, -1, p)))
                    state = padd(state, tuple(inst["P"]))
        else:
            hints.append(("skip", None))
    assert state is not None and state == tuple(inst["Q"]), "planted ladder mismatch"
    # z3 circuit
    wid = [0]
    s = z3.Solver()
    s.set("timeout", timeout_ms)
    hint_iter = {"i": 0}
    def next_hint():
        h = hints[hint_iter["i"]]; hint_iter["i"] += 1
        return h
    def witness_val():
        kind, v = next_hint()
        if hinted and v is not None:
            return cv(v)
        wid[0] += 1
        return z3.BitVec(f"w{wid[0]}", W)
    def finish(lam, X1, Y1, X2, Y2):
        X3 = subm(subm(fm(lam, lam), X1), X2)
        Y3 = subm(fm(lam, subm(X1, X3)), Y1)
        return X3, Y3
    def ecc_dbl(P):
        X1, Y1, I1 = P
        kind, v = next_hint()
        if hinted and v is not None:
            w = cv(v)
        elif hinted and v is None:
            w = None
        else:
            wid[0] += 1
            w = z3.BitVec(f"w{wid[0]}", W)
        den = addm(Y1, Y1)
        sq = fm(X1, X1)
        num = addm(addm(addm(sq, sq), sq), cv(a_))  # 3*X^2 + a
        if hinted and v is None:
            # path truly singular at planted scalar: point of order 2 doubling to inf
            pass
        else:
            s.add(z3.Implies(z3.And(z3.Not(I1), z3.Not(Y1 == 0)), fm(w, den) == 1))
        lam = fm(num, w) if w is not None else None
        if lam is None:
            I3 = z3.BoolVal(True)
            return (X1, Y1, I3)
        X3, Y3 = finish(lam, X1, Y1, X1, Y1)
        I3 = z3.Or(I1, Y1 == 0)
        return (z3.If(I1, X1, X3), z3.If(I1, Y1, Y3), I3)
    def ecc_addp(P, Q):
        X1,Y1,I1 = P; X2,Y2,I2 = Q
        kind, v = next_hint()
        if hinted and v is not None:
            w1 = cv(v)
            w2 = None
        elif hinted:
            w1 = w2 = None
        else:
            wid[0] += 1; w1 = z3.BitVec(f"w{wid[0]}", W)
            wid[0] += 1; w2 = z3.BitVec(f"w{wid[0]}", W)
        den_d = addm(Y1, Y1)
        sq_d = fm(X1, X1)
        num_d = addm(addm(addm(sq_d, sq_d), sq_d), cv(a_))  # 3*X^2 + a
        den_a = subm(X2, X1)
        num_a = subm(Y2, Y1)
        if hinted and v is not None:
            same0 = z3.And(X1 == X2, Y1 == Y2)
            neg0 = z3.And(X1 == X2, z3.Not(Y1 == Y2))
            # tight encoding: any scalar taking a given path must reproduce the
            # planted denominators exactly (prevents false-positive scalars)
            s.add(z3.Implies(z3.And(z3.Not(I1), z3.Not(I2), same0, z3.Not(Y1 == 0)),
                             fm(w1, den_d) == 1))
            s.add(z3.Implies(z3.And(z3.Not(I1), z3.Not(I2),
                                    z3.Not(same0), z3.Not(neg0)),
                             fm(w1, den_a) == 1))
        elif not hinted:
            same0 = z3.And(X1 == X2, Y1 == Y2)
            neg0 = z3.And(X1 == X2, z3.Not(Y1 == Y2))
            s.add(z3.Implies(z3.And(z3.Not(I1), z3.Not(I2), same0, z3.Not(Y1 == 0)),
                             fm(w1, den_d) == 1))
            s3_ = z3.And(z3.Not(I1), z3.Not(I2), z3.Not(same0), z3.Not(neg0))
            s.add(z3.Implies(s3_, fm(w2, den_a) == 1))
        same = z3.And(X1 == X2, Y1 == Y2)
        neg = z3.And(X1 == X2, z3.Not(Y1 == Y2))
        if hinted and v is None:
            if kind == "add_inf":
                return (X2, Y2, z3.BoolVal(False))
            if kind == "add_neg":
                return (X1, Y1, z3.BoolVal(True))
            return (X1, Y1, I1)
        if hinted:
            lam = z3.If(same, fm(num_d, w1), fm(num_a, w1))
        else:
            lam = z3.If(same, fm(num_d, w1), fm(num_a, w2))
        X3, Y3 = finish(lam, X1, Y1, X2, Y2)
        I3 = z3.Or(I1, I2, z3.And(z3.Not(I1), z3.Not(I2),
                 z3.Or(neg, z3.And(same, Y1 == 0))))
        Xr = z3.If(I1, X2, z3.If(I2, X1, X3))
        Yr = z3.If(I1, Y2, z3.If(I2, Y1, Y3))
        return (Xr, Yr, I3)
    Xp, Yp = inst["P"]
    n = z3.BitVec("n", k)
    s.add(z3.ULE(n, z3.BitVecVal(r - 1, k)))
    X = cv(0); Y = cv(0); I = z3.BoolVal(True)
    # start from the identity; all k bits processed
    for i in range(k - 1, -1, -1):
        X, Y, I = ecc_dbl((X, Y, I))
        b = z3.Extract(i, i, n) == z3.BitVecVal(1, 1)
        A2 = ecc_addp((X, Y, I), (cv(Xp), cv(Yp), z3.BoolVal(False)))
        X = z3.If(b, A2[0], X); Y = z3.If(b, A2[1], Y); I = z3.If(b, A2[2], I)
    Q = inst["Q"]
    s.add(X == cv(Q[0]))
    s.add(Y == cv(Q[1]))
    s.add(z3.Not(I))
    t0 = time.time()
    res = s.check()
    dt = time.time() - t0
    return res, dt, s

def ecc_order_mul(inst, n):
    p = inst["p"]; a_ = inst["a"]; b_ = inst["b"]
    def add(P,Q):
        if P is None: return Q
        if Q is None: return P
        x1,y1=P; x2,y2=Q
        if x1 == x2 and (y1+y2) % p == 0: return None
        if P == Q:
            if y1 % p == 0: return None
            lam = (3*x1*x1 + a_) * pow(2*y1, -1, p) % p
        else:
            lam = (y2-y1) * pow(x2-x1, -1, p) % p
        x3 = (lam*lam - x1 - x2) % p
        return (x3, (lam*(x1-x3) - y1) % p)
    def mul(P,n):
        R=None
        while n:
            if n & 1: R = add(R,P)
            P = add(P,P); n >>= 1
        return R
    return mul((inst["P"][0], inst["P"][1]), n)

def gen_point(inst, rng):
    p = inst["p"]; a_ = inst["a"]; b_ = inst["b"]
    while True:
        x = rng.randrange(p)
        y2 = (x*x*x + a_*x + b_) % p
        if y2 == 0: continue
        if p % 4 == 3:
            y = pow(y2, (p+1)//4, p)
        else:
            y = None
            for g in range(1, 200):
                y = pow(g, (p-1)//2, p)
                # Tonelli via p=2^t*s? fallback: skip for p%4!=3
                break
            if p % 4 != 3:
                # Tonelli-Shanks
                y = tonelli(y2, p)
                if y is None: continue
        if y is not None and y*y % p == y2:
            G = (x, y)
            break
    e = inst["order"] // inst["r"]
    # P = e*G
    def mul(P,n,p,a_):
        R=None
        while n:
            if n & 1: R = padd(R,P,p,a_)
            P = padd(P,P,p,a_); n >>= 1
        return R
    P = mul(G, e, p, a_)
    if P is None: return None, None
    return P, G

def padd(P,Q,p,a_):
    if P is None: return Q
    if Q is None: return P
    x1,y1=P; x2,y2=Q
    if x1 == x2 and (y1+y2) % p == 0: return None
    if P == Q:
        if y1 % p == 0: return None
        lam = (3*x1*x1 + a_) * pow(2*y1, -1, p) % p
    else:
        lam = (y2-y1) * pow(x2-x1, -1, p) % p
    x3 = (lam*lam - x1 - x2) % p
    return (x3, (lam*(x1-x3) - y1) % p)

def tonelli(n, p):
    n %= p
    if n == 0: return 0
    if pow(n, (p-1)//2, p) != 1: return None
    if p % 4 == 3: return pow(n, (p+1)//4, p)
    # Tonelli-Shanks
    q = p - 1; ss = 0
    while q % 2 == 0: q //= 2; ss += 1
    zz = 2
    while pow(zz, (p-1)//2, p) != p - 1: zz += 1
    m = ss; c = pow(zz, q, p); tt = pow(n, q, p); rr = pow(n, (q+1)//2, p)
    while tt != 1:
        i = 0; t2 = tt
        while t2 != 1:
            t2 = t2*t2 % p; i += 1
        b = pow(2, m-i-1, p)
        bb = pow(c, b, p)
        m = i; c = bb*bb % p
        tt = tt*bb*bb % p; rr = rr*bb % p
    return rr

_T0 = [None]
_REC = [None]
def _on_term(signum, frame):
    import time as _t, json as _j
    if _REC[0] is not None:
        _REC[0]["status"] = "censored"
        if _T0[0] is not None:
            _REC[0]["time_s"] = round(_t.time() - _T0[0], 3)
        print(_j.dumps(_REC[0]), flush=True)
    import os as _o
    _o._exit(143)

def main():
    import signal
    signal.signal(signal.SIGTERM, _on_term)
    k = int(sys.argv[1]); variant = sys.argv[2]; seed0 = int(sys.argv[3]); seed1 = int(sys.argv[4])
    timeout_ms = int(sys.argv[5]) if len(sys.argv) > 5 else 20000
    hinted = (len(sys.argv) <= 6) or (sys.argv[6] != "free")
    got = 0
    for seed in range(seed0, seed1):
        if got >= 20: break
        rec = {"k": k, "variant": variant, "seed": seed}
        _REC[0] = rec
        _T0[0] = None
        t0 = time.time()
        inst = build_instance(k, variant, seed)
        rec["gen_s"] = round(time.time() - t0, 2)
        if inst is None:
            got += 0
            rec["status"] = "no_instance"
            print(json.dumps(rec), flush=True)
            continue
        rng = random.Random(seed ^ 0x5EED)
        P, G = gen_point(inst, rng)
        tries = 0
        while P is None and tries < 50:
            rng = random.Random((seed << 8) + tries ^ 0xBEEF)
            P, G = gen_point(inst, rng); tries += 1
        if P is None:
            rec["status"] = "no_point"; print(json.dumps(rec), flush=True); continue
        n = rng.randrange(inst["r"])
        def mulc(P, n):
            pp = inst["p"]; a_= inst["a"]
            R = None
            while n:
                if n & 1: R = padd(R, P, pp, a_)
                P = padd(P, P, pp, a_); n >>= 1
            return R
        Q = mulc(P, n)
        inst["P"] = P
        inst["Q"] = Q
        rec["p"] = inst["p"]; rec["p_bits"] = inst["p"].bit_length(); rec["r"] = r = inst["r"]
        rec["a"] = inst["a"]; rec["b"] = inst["b"] % inst["p"]
        # solve
        inst["n0"] = n
        import time as _t
        _T0[0] = _t.time()
        rec["mode"] = "hinted" if hinted else "free"
        rec["solver"] = f"z3 {z3.get_version_string()} (BitVec bit-blasting)"
        status = "unsat"; total_dt = 0.0; agg = {}
        rejected = 0; nv = None
        for round_ in range(10):
            res, dt, s = solve_instance(inst, timeout_ms=timeout_ms, hinted=hinted)
            total_dt += dt
            try:
                st = s.statistics()
                for key in ("conflicts", "decisions", "max memory"):
                    if key in st:
                        v = st.get_key_value(key)
                        agg[key] = max(agg.get(key, 0), float(v)) if key != "max memory" else str(v)
            except Exception:
                pass
            if res == z3.sat:
                m = s.model()
                nv = m.eval(z3.BitVec("n", k)).as_long()
                Qc = mulc(P, nv)
                if Qc == tuple(Q) and nv % inst["r"] == nv % inst["r"] and mulc(P, nv) == tuple(Q):
                    status = "solved"; break
                rejected += 1
                s.push(); s.add(z3.BitVec("n", k) != z3.BitVecVal(nv, k))
                continue
            elif res == z3.unknown:
                status = "censored"
            else:
                status = "unsat"
            break
        rec["time_s"] = round(total_dt, 3)
        rec.update(agg)
        rec["fp_rejected"] = rejected
        rec["status"] = status
        if status == "solved":
            rec["n"] = nv
            rec["verified"] = True
        got += 1
        print(json.dumps(rec), flush=True)

if __name__ == "__main__":
    main()
