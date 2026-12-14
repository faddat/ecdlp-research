#!/usr/bin/env python3
# Numerical cross-check of Eisenstein.lean's statements: N multiplicativity, positive
# definiteness, the exact 6 norm-1 units, invariance under them, r | N(a,b) when a+b*lam=0
# in Z/r, and the lower bounds N>=r and 3(a^2+b^2)>=2r, for primes r=1 mod 3 up to 2000.
import json, itertools

def N(a, b): return a*a - a*b + b*b

def is_prime(n):
    if n < 2: return False
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % q == 0: return n == q
    d, s = n-1, 0
    while d % 2 == 0: d//=2; s+=1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x = pow(a, d, n)
        if x in (1, n-1): continue
        for _ in range(s-1):
            x = x*x % n
            if x == n-1: break
        else: return False
    return True

def find_lam(r):
    for g in range(2, r):
        l = pow(g, (r-1)//3, r)
        if l != 1:
            assert (l*l + l + 1) % r == 0
            return l
    raise RuntimeError

UNITS = [(1,0),(-1,0),(0,1),(0,-1),(1,1),(-1,-1)]

mul_checks = 0
for a,b,c,d in itertools.product(range(-6,7), repeat=4):
    ac, ad, bc, bd = a*c, a*d, b*c, b*d
    assert N(ac-bd, ad+bc-bd) == N(a,b)*N(c,d)
    mul_checks += 1

for a,b in itertools.product(range(-6,7), repeat=2):
    assert N(a,b) >= 0
    assert (N(a,b) == 0) == (a == 0 and b == 0)

units_found = sorted({(a,b) for a,b in itertools.product(range(-3,4), repeat=2) if N(a,b) == 1})
assert units_found == sorted(UNITS), units_found

inv_checks = 0
for a,b in itertools.product(range(-5,6), repeat=2):
    for c,d in UNITS:
        lhs = N(a*c-b*d, a*d+b*c-b*d)
        assert lhs == N(a,b)
        inv_checks += 1

primes_tested = []
dvd_checks = 0
bound_checks = 0
for r in range(7, 2000):
    if not is_prime(r) or r % 3 != 1:
        continue
    lam = find_lam(r)
    primes_tested.append(r)
    for b in range(1, min(r, 40)):
        a = (-b * lam) % r
        for cand in (a, a - r):
            n = N(cand, b)
            assert n % r == 0
            dvd_checks += 1
            assert n >= r
            assert 3*(cand*cand + b*b) >= 2*r
            bound_checks += 1

result = {
    "mul_checks": mul_checks,
    "pos_def_checks": (2*13)**2,
    "units_found": units_found,
    "invariance_checks": inv_checks,
    "primes_tested": len(primes_tested),
    "r_min": primes_tested[0],
    "r_max": primes_tested[-1],
    "dvd_checks": dvd_checks,
    "bound_checks": bound_checks,
}
print(json.dumps(result, separators=(",", ":"), sort_keys=True))
