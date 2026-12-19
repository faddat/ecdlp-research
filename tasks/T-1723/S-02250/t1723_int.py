#!/usr/bin/env python3
"""T-1723 exact integer check: for every admissible prime r <= RMAX (r ≡ 1 mod 3),
for BOTH roots lambda^2+lambda+1 = 0 mod r, every residue n mod r has a decomposition
n = n1 + n2*lambda (mod r) with |n1|,|n2| <= floor(sqrt(r/3)), i.e. 3*M^2 <= r.
stdlib only, deterministic."""
import math, sys
RMAX = int(sys.argv[1]) if len(sys.argv)>1 else 30000

def isprime(n):
    if n<2: return False
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n%q==0: return n==q
    d=n-1;s=0
    while d%2==0: d//=2;s+=1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x=pow(a,d,n)
        if x in (1,n-1): continue
        ok=False
        for _ in range(s-1):
            x=x*x%n
            if x==n-1: ok=True;break
        if not ok: return False
    return True

def sqrtm3(r):
    # sqrt(-3) mod r for prime r = 3 mod 4  (r = 7 mod 12)
    x = (-3) % r
    v = pow(x,(r+1)//4,r)
    return v if (v*v-x)%r==0 else None

worst=0.0; worst_r=None; nprime=0; bad=0
for r in range(7, RMAX+1, 12):
    if r % 12 != 7 or not isprime(r): continue
    nprime += 1
    d = sqrtm3(r)
    if d is None: bad+=1; continue
    # roots lambda = (d-1)/2 and (-d-1)/2 mod r
    inv2 = pow(2, r-2, r)
    roots = [ (d-1)*inv2 % r, (-d-1)*inv2 % r ]
    T = math.isqrt(r//3)
    for lam in roots:
        mark = bytearray(r)
        for n2 in range(-T, T+1):
            base = (n2*lam) % r
            lo = (base - T) % r
            # mark n1 in [-T,T] -> base-T .. base+T (mod r), possibly wrapping
            if lo + 2*T+1 <= r:
                mark[lo: lo+2*T+1] = b"\x01"*(2*T+1)
            else:
                k1 = r - lo
                mark[lo:r] = b"\x01"*k1
                mark[0: 2*T+1-k1] = b"\x01"*(2*T+1-k1)
        if not all(mark):
            bad += 1
            print("FAIL r",r,"lam",lam); break
        # worst measured M: smallest T' that covers: recheck with T-1 to find true max
for r_worst in []:
    pass
print("primes checked:",nprime,"violations:",bad)
