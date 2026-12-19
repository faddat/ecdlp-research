#!/usr/bin/env python3
"""Generate 200 certified 44-bit instances, fixed across all J arms.
Family A: p=c*r-1, p%3==2, E: y^2=x^3+b, #E=p+1 (t=0, supersingular theorem).
Family B: p=c*r-1, p%4==3, E: y^2=x^3+a*x, #E=p+1 (t=0, supersingular theorem).
Deterministic seeds."""
import json, random, sys
sys.setrecursionlimit(10000)

def is_probable_prime(n):
    if n < 2: return False
    for p in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % p == 0: return n == p
    d, s = n-1, 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x = pow(a, d, n)
        if x in (1, n-1): continue
        for _ in range(s-1):
            x = x*x % n
            if x == n-1: break
        else: return False
    return True

def sqrt_mod(rhs, p):
    if rhs == 0: return 0
    if p % 4 == 3: return pow(rhs, (p+1)//4, p)
    if pow(rhs, (p-1)//2, p) != 1: return None
    q, s = p-1, 0
    while q % 2 == 0: q //= 2; s += 1
    z = 2
    while pow(z, (p-1)//2, p) != p-1: z += 1
    m, c, t, r = s, pow(z, q, p), pow(rhs, q, p), pow(rhs, (q+1)//2, p)
    while t != 1:
        i, t2 = 0, t
        while t2 != 1: t2 = t2*t2 % p; i += 1
        b = pow(c, 1 << (m-i-1), p)
        m = i; c = b*b % p; t = t*c % p; r = r*b % p
    return r

class EC:
    def __init__(self, p, a, b): self.p, self.a, self.b = p, a, b
    def on(self, P):
        if P is None: return True
        x, y = P
        return (y*y - (x*x*x + self.a*x + self.b)) % self.p == 0
    def add(self, P, Q):
        if P is None: return Q
        if Q is None: return P
        p = self.p
        x1,y1 = P; x2,y2 = Q
        if x1 == x2 and (y1+y2) % p == 0: return None
        if P == Q: m = (3*x1*x1 + self.a) * pow(2*y1, -1, p) % p
        else: m = (y2-y1) * pow(x2-x1, -1, p) % p
        x3 = (m*m - x1 - x2) % p
        return (x3, (m*(x1-x3) - y1) % p)
    def mul(self, k, P):
        R = None
        while k:
            if k & 1: R = self.add(R, P)
            P = self.add(P, P); k >>= 1
        return R
    def neg(self, P):
        if P is None: return None
        return (P[0], (-P[1]) % self.p)

def find_curve(rng, want):
    # find prime r ~2^42, then c with p=c*r-1 prime, 43<=bitlen<=44, p congruence
    for _ in range(60000):
        r = rng.randrange(2**41, 2**42) | 1
        if not is_probable_prime(r): continue
        for _ in range(4000):
            c = rng.randrange(2, 64)
            p = c*r - 1
            if not (2**43 <= p < 2**44): continue
            if not is_probable_prime(p): continue
            if want == 'A' and p % 3 == 2:
                a, b = 0, None
            elif want == 'B' and p % 4 == 3:
                a, b = None, 0
            else: continue
            # pick nonzero coefficient, avoid b=0 for A handled; nonsingular check below
            if want == 'A':
                b = rng.randrange(1, p)
                if (4*pow(a,3,p) + 27*b*b) % p == 0: continue
                curve = EC(p, a, b)
            else:
                a = rng.randrange(1, p)
                if (4*pow(a,3,p) + 27*b*b) % p == 0: continue
                curve = EC(p, a, b)
            cof = (p+1)//r
            assert cof*r == p+1 and cof < 64
            # random base point of order r
            for _ in range(200):
                x = rng.randrange(1, p)
                rhs = (x*x*x + a*x + b) % p
                y = sqrt_mod(rhs, p)
                if y is None or pow(y,2,p) != rhs: continue
                R = (x, y)
                if curve.mul(p+1, R) is not None: continue
                P0 = curve.mul(cof, R)
                if P0 is None: continue
                if not curve.on(P0): continue
                if curve.mul(r, P0) is not None: continue
                k = rng.randrange(1, r-1)
                Q = curve.mul(k, P0)
                if Q is None or not curve.on(Q): continue
                if curve.mul(r, Q) is not None: continue
                return {"family":want,"p":p,"a":a,"b":b,"r":r,"cof":cof,
                        "Px":P0[0],"Py":P0[1],"Qx":Q[0],"Qy":Q[1],"k":k}
    raise RuntimeError("no curve")

def main():
    rng = random.Random(510442003)
    insts = []
    fams = ['A','B']*100
    rng.shuffle(fams)
    for i, f in enumerate(fams):
        inst = find_curve(rng, f)
        inst["id"] = i
        insts.append(inst)
        if (i+1) % 20 == 0: print(f"{i+1} done", file=sys.stderr)
    json.dump(insts, open('/tmp/ecdlp04/work/r51/instances.json','w'))
    print("generated", len(insts))

if __name__ == '__main__':
    main()
