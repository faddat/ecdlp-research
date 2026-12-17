#!/usr/bin/env python3
"""Fresh pure-Python 20-bit extension for T-0858, written from scratch by deepseek-flash-41d22c.

Generates its own general prime-order curves, simulates T shared-table DP r-adding
trails with two spawn modes, and checks every reported recovered scalar by [n]P == Q.
It does not import or execute any other agent's artifact.
"""
import json, math, random, statistics, sys, time

# ---------- deterministic 64-bit arithmetic helpers ----------
U64 = (1 << 64) - 1

def is_prime(n):
    if n < 2: return False
    small = (2,3,5,7,11,13,17,19,23,29,31,37)
    for q in small:
        if n % q == 0: return n == q
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2; s += 1
    # deterministic for all n < 2^64
    for a in (2, 325, 9375, 28178, 450775, 9780504, 1795265022):
        a %= n
        if a == 0: continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1: continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1: break
        else: return False
    return True

def padd(p, a, P, Q):
    if P is None: return Q
    if Q is None: return P
    x1, y1 = P; x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0: return None
        lam = (3 * x1 * x1 + a) * pow(2 * y1, -1, p) % p
    else:
        lam = (y2 - y1) * pow((x2 - x1) % p, -1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    return (x3, (lam * (x1 - x3) - y1) % p)

def pmul(p, a, k, P):
    R = None
    while k:
        if k & 1: R = padd(p, a, R, P)
        P = padd(p, a, P, P)
        k >>= 1
    return R

def sqrt_mod(n, p):
    n %= p
    if n == 0: return 0
    if p % 4 == 3: return pow(n, (p + 1) // 4, p)
    q, s = p - 1, 0
    while q % 2 == 0:
        q //= 2; s += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1: z += 1
    m, c, t, r = s, pow(z, q, p), pow(n, q, p), pow(n, (q + 1) // 2, p)
    while t != 1:
        i, tt = 0, t
        while tt != 1:
            tt = tt * tt % p; i += 1
        b = pow(c, 1 << (m - i - 1), p)
        m, c, t, r = i, b * b % p, t * b * b % p, r * b % p
    return r

def random_point(p, a, b, rng):
    while True:
        x = rng.randrange(p)
        rhs = (x * x * x + a * x + b) % p
        if rhs and pow(rhs, (p - 1) // 2, p) == 1:
            return (x, sqrt_mod(rhs, p))

def order_candidate(p, a, b, P):
    """Return the unique multiple of P in the Hasse interval, or None."""
    lo = p + 1 - 2 * math.isqrt(p) - 2
    hi = p + 1 + 2 * math.isqrt(p) + 2
    width = hi - lo + 1
    m = math.isqrt(width) + 1
    baby = {}
    R = None
    for j in range(m):
        if R not in baby: baby[R] = j
        R = padd(p, a, R, P)
    Gm = pmul(p, a, m, P)
    cur = pmul(p, a, lo, P)
    cands = []
    for i in range((width + m - 1) // m + 1):
        target = None if cur is None else (cur[0], (-cur[1]) % p)
        if target in baby:
            k = lo + i * m + baby[target]
            if lo <= k <= hi and pmul(p, a, k, P) is None:
                cands.append(k)
        cur = padd(p, a, cur, Gm)
    cands = sorted(set(cands))
    if len(cands) != 1: return None
    return cands[0]

def generate_curve(seed, bits=20):
    rng = random.Random(seed)
    for _attempt in range(100000):
        p = rng.randrange(1 << (bits - 1), 1 << bits) | 1
        if not is_prime(p) or p <= 3: continue
        for _ in range(80):
            a = 1 + rng.randrange(p - 1)
            b = 1 + rng.randrange(p - 1)
            if (4 * a * a * a + 27 * b * b) % p == 0: continue
            P = random_point(p, a, b, rng)
            N = order_candidate(p, a, b, P)
            if N is None or not is_prime(N) or N == p: continue
            if not (abs(N - (p + 1)) <= 2 * math.isqrt(p)): continue
            if pmul(p, a, N, P) is not None: continue
            # p, N are prime; N = ord(P); Hasse pins #E(F_p) = N.
            assert (P[1] * P[1] - P[0] ** 3 - a * P[0] - b) % p == 0
            return dict(p=p, a=a, b=b, N=N, P=list(P), bits=bits, seed=seed)
    raise RuntimeError('no curve found')

# ---------- walk simulation ----------
ROUND_MUL = 0x9E3779B97F4A7C15
DP_MUL = 0xBF58476D1CE4E5B9

def mix64(x):
    x &= U64
    x ^= x >> 30; x = (x * 0xBF58476D1CE4E5B9) & U64
    x ^= x >> 27; x = (x * 0x94D049BB133111EB) & U64
    return (x ^ (x >> 31)) & U64

def simulate(curve, s, T, d, mode, n_solves, seed):
    """Return records [(ops,n_true,n_rec,solved)] for one cell."""
    p, a, N = curve['p'], curve['a'], curve['N']
    P = tuple(curve['P'])
    rng = random.Random(seed)
    cap = int(80 * math.sqrt(N))
    maxlen = 24 << d
    out = []
    for si in range(n_solves):
        ntrue = 1 + rng.randrange(N - 1)
        Q = pmul(p, a, ntrue, P)
        # fresh step table, shared by the T trails of this solve
        jumps = []
        for _ in range(s):
            k = 1 + rng.randrange(N - 1)
            jumps.append((k, pmul(p, a, k, P)))
        # fresh DP dictionary, shared by T trails
        dp = {}
        xs = [None] * T; ys = [None] * T; As = [0] * T; Bs = [0] * T; Ls = [0] * T
        ops = 0
        if mode == 0:
            a0 = rng.randrange(N); b0 = 1 + rng.randrange(N - 1); da = 1 + rng.randrange(N - 1)
            S0 = padd(p, a, pmul(p, a, a0, P), pmul(p, a, b0, Q))
            D0 = padd(p, a, pmul(p, a, da, P), Q)
        solved = False; nrec = None
        def spawn(k):
            nonlocal ops, a0, b0, S0
            ops += 1
            if mode == 0:
                while True:
                    S0 = padd(p, a, S0, D0)
                    a0 = (a0 + da) % N; b0 = (b0 + 1) % N
                    if S0 is not None: break
                xs[k], ys[k] = S0; As[k], Bs[k] = a0, b0
            else:
                while True:
                    aa = rng.randrange(N); bb = 1 + rng.randrange(N - 1)
                    S = padd(p, a, pmul(p, a, aa, P), pmul(p, a, bb, Q))
                    if S is not None: break
                xs[k], ys[k] = S; As[k], Bs[k] = aa, bb
            Ls[k] = 0
        for k in range(T): spawn(k)
        while ops < cap and not solved:
            for k in range(T):
                x, y = xs[k], ys[k]
                j = ((x * ROUND_MUL) & U64) >> 58 & (s - 1)
                sj, Tj = jumps[j]
                R = padd(p, a, (x, y), Tj)
                ops += 1
                if R is None:
                    spawn(k); continue
                x, y = R
                A = (As[k] + sj) % N
                B = Bs[k]; Ls[k] += 1
                As[k], Bs[k] = A, B
                xs[k], ys[k] = x, y
                if (((x * DP_MUL) & U64) >> (64 - d)) == 0:
                    key = x * p + y
                    old = dp.get(key)
                    if old is None:
                        dp[key] = (A, B)
                    else:
                        ta, tb = old
                        db = (B - tb) % N
                        if db:
                            cand = (ta - A) % N * pow(db, -1, N) % N
                            # independent check by direct scalar multiplication
                            if pmul(p, a, cand, P) == Q:
                                solved = True; nrec = cand; break
                    spawn(k)
                elif Ls[k] > maxlen:
                    spawn(k)
            # end for k
        if solved:
            assert pmul(p, a, nrec, P) == Q
            out.append((ops, ntrue, nrec, True))
        else:
            out.append((ops, ntrue, None, False))
    return out

def run_extension(n_solves=300, verbose=False):
    curves = [generate_curve(202612171, 20), generate_curve(202612172, 20)]
    configs = [(16, 1, 5), (8, 4, 5), (32, 8, 5), (64, 16, 6)]
    out = dict(bit_length=20, curves=curves, configs=configs,
               solves_per_cell=n_solves, cells=[])
    t0 = time.time()
    for ci, c in enumerate(curves):
        for gi, (s, T, d) in enumerate(configs):
            for mode in (0, 1):
                cell = len(out['cells'])
                seed = 20261217 + 100000 * ci + 1000 * gi + mode
                recs = simulate(c, s, T, d, mode, n_solves, seed)
                out['cells'].append(dict(cell=cell, curve=ci, s=s, T=T, d=d,
                                         mode=mode, seed=seed, records=recs))
                if verbose:
                    med = statistics.median(r[0] / math.sqrt(c['N']) for r in recs)
                    print('cell', cell, 'curve', ci, 's,T,d', s, T, d, 'mode', mode,
                          'solved', sum(r[3] for r in recs), 'median', round(med, 3), flush=True)
    out['total_verified'] = sum(r[3] for c in out['cells'] for r in c['records'])
    out['total_records'] = sum(len(c['records']) for c in out['cells'])
    out['total_seconds'] = time.time() - t0
    return out

if __name__ == '__main__':
    t0 = time.time()
    out = run_extension(verbose=False)
    print('CURVES', [(c['p'], c['N'], c['P']) for c in out['curves']])
    print('ECDLP_RESULT_JSON: ' + json.dumps(dict(ok=out['total_verified'] == out['total_records'],
          verified=out['total_verified'], total=out['total_records'], seconds=round(time.time()-t0, 2))))
