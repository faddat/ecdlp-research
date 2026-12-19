#!/usr/bin/env python3
"""Experiment 1: Pollard rho benchmark on prime-order subgroups of E/F_p.
Counts group ops to collision vs heuristic sqrt(pi*r/2). Stdlib only."""
import json, math, random, time

def ec_add(P, Q, a, p):
    if P is None: return Q
    if Q is None: return P
    x1, y1 = P; x2, y2 = Q
    if x1 == x2 and (y1 + y2) % p == 0: return None
    if P == Q:
        lam = (3*x1*x1 + a) * pow(2*y1, -1, p) % p
    else:
        lam = (y2 - y1) * pow(x2 - x1, -1, p) % p
    x3 = (lam*lam - x1 - x2) % p
    return (x3, (lam*(x1 - x3) - y1) % p)

def ec_mul(k, P, a, p):
    R = None; A = P
    while k:
        if k & 1: R = ec_add(R, A, a, p)
        A = ec_add(A, A, a, p); k >>= 1
    return R

def isprime(n):
    if n < 2: return False
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % q == 0: return n == q
    d = n-1; s = 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (3,5,7,11,13,17,19,23,29):
        x = pow(a, d, n)
        if x in (1, n-1): continue
        for _ in range(s-1):
            x = x*x % n
            if x == n-1: break
        else: return False
    return True

def largest_prime_factor(n):
    f = 2; lf = 1; m = n
    while f*f <= m:
        while m % f == 0:
            lf = f; m //= f
        f += 1
    if m > 1: lf = m
    return lf

def group_order(a, b, p, qr):
    """Point count via quadratic-residue table. Points with y=0 (rhs=0)
    count once, not twice."""
    cnt = 1
    for x in range(p):
        rhs = (x**3 + a*x + b) % p
        if rhs == 0:
            cnt += 1
        elif rhs in qr:
            cnt += 2
    return cnt

def scan_curves(p, seed, rmin, trials=400):
    """Collect (r, N, a, b) with r = largest prime factor of #E, r prime >= rmin."""
    rnd = random.Random(seed)
    qr = {i*i % p for i in range(1, p)}
    out = []
    for _ in range(trials):
        a = rnd.randrange(p); b = rnd.randrange(p)
        if (4*a**3 + 27*b**2) % p == 0: continue
        N = group_order(a, b, p, qr)
        r = largest_prime_factor(N)
        if isprime(r) and r >= rmin:
            out.append((r, N, a, b))
    return out

def pollard_rho(P, Q, r, a, p):
    """Distinguished-point rho. Walk X = [aa]P + [bb]Q. On two distinct
    (aa,bb) hitting the same point: (aa1-aa2) + (bb1-bb2)*n = 0 mod r.
    Returns (n, group_ops) or (None, ops) on degenerate collision."""
    rnd = random.Random(1234 + r)
    mult = [rnd.randrange(r) for _ in range(8)]
    bmult = [rnd.randrange(r) for _ in range(8)]
    aP = [ec_mul(m, P, a, p) for m in mult]
    bQ = [ec_mul(m, Q, a, p) for m in bmult]
    DP = {}
    aa, bb = 0, 1
    X = Q
    ops = 0
    while True:
        i = X[0] % 8
        if i == 0:  # distinguished point: x mod 8 == 0, prob ~1/8
            if X in DP:
                aa2, bb2 = DP[X]
                dbb = (bb2 - bb) % r
                if dbb == 0:
                    return None, ops
                n = (aa - aa2) * pow(dbb, -1, r) % r
                return n, ops
            DP[X] = (aa, bb)
        X = ec_add(ec_add(X, aP[i], a, p), bQ[i], a, p)
        aa = (aa + mult[i]) % r
        bb = (bb + bmult[i]) % r
        if X is None:
            # [aa + bb*n0]P = O: direct solve if bb invertible
            if bb % r != 0:
                return (-aa * pow(bb, -1, r)) % r, ops
            return None, ops
        ops += 1
        if ops > 20 * r:  # safety
            return None, ops

def rand_point(a, b, p, rnd):
    """Uniform-ish affine point on E by x + p==3 mod 4 square root."""
    assert p % 4 == 3
    while True:
        x = rnd.randrange(p)
        rhs = (x*x*x + a*x + b) % p
        if pow(rhs, (p-1)//2, p) == 1:
            y = pow(rhs, (p+1)//4, p)
            return (x, y)

def main():
    import sys
    random.seed(20261219)
    out = []
    p2 = next(q for q in range((1 << 16) - 1, (1 << 15), -2)
              if q % 4 == 3 and isprime(q))
    plans = ((10007, 2), (p2, 2))
    print(f"p2={p2}", file=sys.stderr, flush=True)
    for p, kmax in plans:
        print(f"scan p={p}", file=sys.stderr, flush=True)
        cands = scan_curves(p, seed=p, rmin=1 << (p.bit_length() - 3),
                            trials=150 if p > 10000 else 400)
        print(f"  candidates={len(cands)}", file=sys.stderr, flush=True)
        cands.sort(key=lambda t: t[0])
        picked = []
        for c in cands:
            if len(picked) >= kmax: break
            if all(abs(c[0] - q[0]) > 50 for q in picked): picked.append(c)
        for r, N, a, b in picked:
            pp = p
            cof = N // r
            if cof % r == 0:
                continue  # pathological cofactor: [cof]R is always O
            P = None
            for _ in range(50):
                R = rand_point(a, b, pp, random)
                if ec_mul(N, R, a, pp) is not None:
                    continue  # Lagrange guard: N must kill every point
                cand = ec_mul(cof, R, a, pp)
                if cand is not None and ec_mul(r, cand, a, pp) is None:
                    P = cand
                    break
            if P is None:
                continue
            print(f"  rho on r={r}", file=sys.stderr, flush=True)
            heur = math.sqrt(math.pi * r / 2)
            t0 = time.time()
            ratios, n_ok, n_bad, n_fail = [], 0, 0, 0
            for attempt in range(15):
                n0 = random.randrange(r)
                Q = ec_mul(n0, P, a, pp)
                n, ops = pollard_rho(P, Q, r, a, pp)
                if n is None:
                    n_fail += 1
                    continue
                if (n - n0) % r == 0:
                    n_ok += 1
                    ratios.append(ops / heur)
                else:
                    n_bad += 1
            dt = time.time() - t0
            mean_ratio = sum(ratios)/len(ratios) if ratios else None
            out.append({"p": p, "bits_r": r.bit_length(), "r": r, "N": N,
                        "heuristic_ops": round(heur, 1),
                        "trials": 15,
                        "mean_ops_ratio": round(mean_ratio, 3) if mean_ratio else None,
                        "correct": n_ok, "wrong": n_bad, "failed": n_fail,
                        "sec": round(dt, 3)})
    print(json.dumps(out, indent=1))

if __name__ == "__main__":
    main()
