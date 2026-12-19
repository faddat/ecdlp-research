#!/usr/bin/env python3
"""T-0104 experiment: j=0 CM curves y^2 = x^3 + b, p = 1 mod 3.

Compare standard Pollard rho vs a phi-quotient r-adding walk, where
phi(x,y) = (beta*x, y), phi = [lambda], lambda^3 = 1 mod r.
Each walk point is canonicalized to the phi-orbit representative with
minimal x, adjusting coefficients (a,b) -> (lambda^i*a, lambda^i*b).
Expected step ratio standard : quotient ~ sqrt(3).

Also: sympy computation of Semaev S_3, S_4 for y^2=x^3+b (degree growth).
"""
import json, math, random, time

exec(open('/Users/faddat/.zcode/workspace/1d78ada0-439f-4fcc-944f-f7b8c7fb305b/ecdlp_sqrt_experiment.py').read().split('def main')[0])
random.seed(4242)

def sqrt_mod(a, p):
    a %= p
    if a == 0: return 0
    if pow(a, (p-1)//2, p) != 1: return None
    if p % 4 == 3:
        y = pow(a, (p+1)//4, p)
        return y if y*y % p == a else None
    q = p - 1; s = 0
    while q % 2 == 0: q //= 2; s += 1
    z = 2
    while pow(z, (p-1)//2, p) != p - 1: z += 1
    m = s; c = pow(z, q, p); t = pow(a, q, p); r = pow(a, (q+1)//2, p)
    while t != 1:
        i = 0; t2 = t
        while t2 != 1: t2 = t2*t2 % p; i += 1
        b2 = pow(c, 1 << (m-i-1), p)
        m = i; c = b2*b2 % p; t = t*c % p; r = r*b2 % p
    return r

def find_j0_prime_subgroup(bits):
    # p = 1 mod 3, curve y^2 = x^3 + b with prime-order subgroup
    lo = 1 << (bits - 1)
    while True:
        p = random.randrange(lo, 2*lo) | 1
        if p % 3 != 1: continue
        if not all(p % d for d in (5,7,11,13)): continue
        if not is_probable_prime(p): continue
        b = random.randrange(2, p)
        n = group_order_bruteforce(0, b, p)
        m = n
        h = 1
        for d in (2,3,5,7,11,13,17,19,23,29,31,37,41,43,47):
            while m % d == 0: m //= d; h *= d
        if not is_probable_prime(m) or m < 20000: continue
        while True:
            x = random.randrange(p)
            rhs = (x*x*x + b) % p
            y = sqrt_mod(rhs, p)
            if y is None: continue
            P = ec_mul(h, (x, y), 0, p)
            if P is not None:
                return p, b, P, m

def rho_standard(P, Q, p, r, count_ref):
    W = 8
    mult = []
    for _ in range(W):
        k = random.randrange(1, r); l = random.randrange(1, r)
        mult.append((k, l, ec_add(ec_mul(k, P, 0, p), ec_mul(l, Q, 0, p), 0, p)))
    dp_thresh = max(2, int(4 * p / math.sqrt(r)))
    seen = {}
    a1, b1 = random.randrange(r), random.randrange(r)
    x = ec_add(ec_mul(a1, P, 0, p), ec_mul(b1, Q, 0, p), 0, p)
    limit = int(100 * math.sqrt(r))
    while count_ref[0] < limit:
        if x[0] < dp_thresh:
            if x in seen:
                a0, b0 = seen[x]
                if b1 != b0:
                    return (a0 - a1) * pow((b1 - b0) % r, -1, r) % r
            seen[x] = (a1, b1)
        k, l, R = mult[x[0] % W]
        x = add(x, R, 0, p); a1 = (a1 + k) % r; b1 = (b1 + l) % r
        count_ref[0] += 1
    return None

def rho_phi_quotient(P, Q, p, r, lam, beta, count_ref):
    # walk on phi-orbit classes; canonical = min x over {X, phi X, phi^2 X}
    W = 8
    mult = []
    for _ in range(W):
        k = random.randrange(1, r); l = random.randrange(1, r)
        R = ec_add(ec_mul(k, P, 0, p), ec_mul(l, Q, 0, p), 0, p)
        mult.append((k, l, R))
    dp_thresh = max(2, int(4 * p / math.sqrt(r)))
    seen = {}
    a1, b1 = random.randrange(r), random.randrange(r)
    x = ec_add(ec_mul(a1, P, 0, p), ec_mul(b1, Q, 0, p), 0, p)
    limit = int(100 * math.sqrt(r / 3))
    while count_ref[0] < limit:
        # canonicalize within phi orbit
        xs = [x[0], (beta * x[0]) % p, (beta * beta * x[0]) % p]
        best = min(range(3), key=lambda i: xs[i])
        if best:
            x = (xs[best], x[1])
            a1 = a1 * pow(lam, best, r) % r
            b1 = b1 * pow(lam, best, r) % r
        if x[0] < dp_thresh:
            if x in seen:
                a0, b0 = seen[x]
                if b1 != b0 and (b0 - b1) % r:
                    return (a0 - a1) * pow((b1 - b0) % r, -1, r) % r
            seen[x] = (a1, b1)
        k, l, R = mult[x[0] % W]
        x = add(x, R, 0, p); a1 = (a1 + k) % r; b1 = (b1 + l) % r
        count_ref[0] += 1
    return None

def main():
    results = []
    for bits in (18, 20, 22):
        p, b, P, r = find_j0_prime_subgroup(bits)
        beta = next(z for z in range(2, p) if pow(z, 3, p) == 1 and z != 1)
        # lambda: root of x^2+x+1 mod r
        t3 = sqrt_mod((r - 3) % r, r)  # sqrt(-3) mod r
        cand = [((r - 1 + t3) * pow(2, -1, r)) % r, ((r - 1 - t3) * pow(2, -1, r)) % r]
        lam = None
        phiP = ((beta * P[0]) % p, P[1])
        for c in cand:
            if (c * c + c + 1) % r == 0 and ec_mul(c, P, 0, p) == phiP:
                lam = c; break
        assert lam is not None
        # sanity: phi(P) == lam*P
        phiP = ((beta * P[0]) % p, P[1])
        assert ec_mul(lam, P, 0, p) == phiP
        n = random.randrange(1, r)
        Q = ec_mul(n, P, 0, p)
        row = {"bits": bits, "p": p, "b": b, "r": r,
               "sqrt_r": round(math.sqrt(r), 1), "sqrt_r_over_sqrt3": round(math.sqrt(r/3), 1)}
        cnt = [0]
        s1 = rho_standard(P, Q, p, r, cnt)
        row["std_ok"] = (s1 == n); row["std_steps"] = cnt[0]
        row["std_steps_over_sqrt_r"] = round(cnt[0] / math.sqrt(r), 3)
        cnt = [0]
        s2 = rho_phi_quotient(P, Q, p, r, lam, beta, cnt)
        row["phi_ok"] = (s2 == n); row["phi_steps"] = cnt[0]
        row["phi_steps_over_sqrt_r_div_3"] = round(cnt[0] / math.sqrt(r / 3), 3)
        row["ratio_std_over_phi"] = round(row["std_steps"] / max(1, row["phi_steps"]), 2)
        results.append(row)
        print(json.dumps(row), flush=True)
    print("FINAL:", json.dumps({"experiment": "j0_phi_quotient_rho_scaling", "results": results}))

main()
