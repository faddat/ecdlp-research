#!/usr/bin/env python3
"""Fast sqrt-scaling experiment using supersingular curves:
E: y^2 = x^3 + b over F_p with p = 2 (mod 3) has #E(F_p) = p + 1 exactly.
Choose p = 5 (mod 12) with (p+1)/6 prime -> prime-order subgroup of index 6.
"""
import json, math, random, time
exec(open('/Users/faddat/.zcode/workspace/1d78ada0-439f-4fcc-944f-f7b8c7fb305b/ecdlp_sqrt_experiment.py').read().split('def main')[0])
random.seed(99)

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
        b = pow(c, 1 << (m-i-1), p)
        m = i; c = b*b % p; t = t*c % p; r = r*b % p
    return r

def find_supersingular(target_bits):
    lo = 1 << (target_bits - 1)
    while True:
        p = random.randrange(lo, 2*lo) | 1
        if p % 3 != 2 or p % 4 != 1: continue
        if not is_probable_prime(p): continue
        r = (p + 1) // 6
        if not is_probable_prime(r): continue
        b = random.randrange(2, p)
        while True:
            x = random.randrange(p)
            y = sqrt_mod((x*x*x + b) % p, p)
            if y is None: continue
            P = ec_mul(6, (x, y), 0, p)
            if P is not None:
                return p, 0, b, P, r

def main():
    results = []
    for bits in (20, 22, 24):
        t0 = time.time()
        p, a, b, P, r = find_supersingular(bits)
        row = {"bits": bits, "family": "supersingular_y2=x3+b", "p": p,
               "r": r, "sqrt_r": math.isqrt(r), "search_s": round(time.time()-t0, 2)}
        n = random.randrange(1, r)
        Q = ec_mul(n, P, a, p)
        opcount[0] = 0
        s = bsgs(P, Q, a, p, r)
        row["bsgs_ok"] = (s == n)
        row["bsgs_ops"] = opcount[0]
        row["bsgs_ops_over_sqrt_r"] = round(opcount[0] / math.sqrt(r), 3)
        opcount[0] = 0
        s2 = pollard_rho(P, Q, a, p, r)
        row["rho_ok"] = (s2 == n)
        row["rho_ops"] = opcount[0]
        row["rho_ops_over_sqrt_r"] = round(opcount[0] / math.sqrt(r), 3)
        row["time_s"] = round(time.time() - t0, 2)
        results.append(row)
        print(json.dumps(row), flush=True)
    print("FINAL:", json.dumps({"experiment": "sqrt_scaling_supersingular", "results": results}))

main()
