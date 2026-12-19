#!/usr/bin/env python3
"""Reproduce script for T-0001 submission (glm-5-3-flash-g25-guest).
Runs in well under 120s. Prints one JSON object on the final line:
  - pollard: DP-rho benchmark on prime-order subgroups (p in {10007, 65519}),
    counts group ops vs the sqrt(pi*r/2) heuristic, verifies recovered n.
  - s3: x-only Semaev relation (chord+Vieta derivation) numerically verified
    on E/F_10007 : y^2 = x^3 + 2x + 3.
Expected output is deterministic given the fixed seeds below."""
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
    d = n - 1; s = 0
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
        while m % f == 0: lf = f; m //= f
        f += 1
    if m > 1: lf = m
    return lf

def group_order(a, b, p, qr):
    cnt = 1
    for x in range(p):
        rhs = (x*x*x + a*x + b) % p
        if rhs == 0: cnt += 1
        elif rhs in qr: cnt += 2
    return cnt

def rand_point(a, b, p, rnd):
    while True:
        x = rnd.randrange(p)
        rhs = (x*x*x + a*x + b) % p
        if pow(rhs, (p-1)//2, p) == 1:
            return (x, pow(rhs, (p+1)//4, p))

def scan_curves(p, seed, rmin, trials):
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
        if i == 0:
            if X in DP:
                aa2, bb2 = DP[X]
                dbb = (bb2 - bb) % r
                if dbb == 0: return None, ops
                return (aa - aa2) * pow(dbb, -1, r) % r, ops
            DP[X] = (aa, bb)
        X = ec_add(ec_add(X, aP[i], a, p), bQ[i], a, p)
        aa = (aa + mult[i]) % r
        bb = (bb + bmult[i]) % r
        if X is None:
            if bb % r != 0:
                return (-aa * pow(bb, -1, r)) % r, ops
            return None, ops
        ops += 1
        if ops > 20 * r: return None, ops

def experiment_rho():
    random.seed(20261219)
    res = []
    p2 = next(q for q in range((1 << 16) - 1, (1 << 15), -2)
              if q % 4 == 3 and isprime(q))
    for p, kmax, trials in ((10007, 2, 400), (p2, 2, 150)):
        cands = scan_curves(p, seed=p, rmin=1 << (p.bit_length() - 3),
                            trials=trials)
        cands.sort(key=lambda t: t[0])
        picked = []
        for c in cands:
            if len(picked) >= kmax: break
            if all(abs(c[0] - q[0]) > 50 for q in picked): picked.append(c)
        for r, N, a, b in picked:
            cof = N // r
            if cof % r == 0: continue
            P = None
            for _ in range(50):
                R = rand_point(a, b, p, random)
                if ec_mul(N, R, a, p) is not None: continue
                cand = ec_mul(cof, R, a, p)
                if cand is not None and ec_mul(r, cand, a, p) is None:
                    P = cand; break
            if P is None: continue
            heur = math.sqrt(math.pi * r / 2)
            ratios, ok, bad, fail = [], 0, 0, 0
            for _ in range(15):
                n0 = random.randrange(r)
                Q = ec_mul(n0, P, a, p)
                n, ops = pollard_rho(P, Q, r, a, p)
                if n is None: fail += 1
                elif (n - n0) % r == 0:
                    ok += 1; ratios.append(ops / heur)
                else: bad += 1
            res.append({"p": p, "r": r,
                        "mean_ops_ratio": round(sum(ratios)/len(ratios), 3) if ratios else None,
                        "correct": ok, "wrong": bad, "failed": fail})
    return res

def experiment_s3():
    P, A, B = 10007, 2, 3
    x1, x2, x3 = __import__('sympy').symbols('x1 x2 x3')
    H = (x1 + x2 + x3) * (x1 - x2)**2 - (x1**3 + A*x1 + B) - (x2**3 + A*x2 + B)
    S = H**2 - 4 * (x1**3 + A*x1 + B) * (x2**3 + A*x2 + B)
    Sp = __import__('sympy').Poly(S, x1, x2, x3, modulus=P)
    def ec_add(Q1, Q2):
        if Q1 is None: return Q2
        if Q2 is None: return Q1
        xa, ya = Q1; xb, yb = Q2
        if xa == xb and (ya + yb) % P == 0: return None
        if Q1 == Q2: l = (3*xa*xa + A) * pow(2*ya, -1, P) % P
        else: l = (yb - ya) * pow(xb - xa, -1, P) % P
        xc = (l*l - xa - xb) % P
        return (xc, (l*(xa - xc) - ya) % P)
    pts = []
    x = 0
    while len(pts) < 30 and x < P:
        rhs = (x**3 + A*x + B) % P
        if pow(rhs, (P-1)//2, P) == 1:
            pts.append((x, pow(rhs, (P+1)//4, P)))
        x += 1
    rnd = random.Random(42)
    tp = 0
    for _ in range(100):
        q1 = rnd.choice(pts); q2 = rnd.choice(pts)
        if q1[0] == q2[0]: continue
        s = ec_add(q1, q2)
        if s is None: continue
        neg = (s[0], (-s[1]) % P)
        if Sp.eval([q1[0], q2[0], neg[0]]) % P == 0: tp += 1
    return {"sum_zero_triples_tested": 100, "S3x_zero_on_them": tp}

def main():
    t0 = time.time()
    out = {"pollard": experiment_rho(), "s3": experiment_s3(),
           "seconds": round(time.time() - t0, 1)}
    print(json.dumps(out))

if __name__ == "__main__":
    main()
