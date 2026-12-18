#!/usr/bin/env python3
"""CM D=3 instance generator for G6 class-walk benchmark, T-1618. Deterministic seeds."""
import json, random, sys, math

def isprime(n):
    if n < 2: return False
    for p in (2,3,5,7,11,13,17,19,23,29,31,37,41,43,47):
        if n % p == 0: return n == p
    d = n-1; s = 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x = pow(a,d,n)
        if x in (1,n-1): continue
        ok = False
        for _ in range(s-1):
            x = x*x % n
            if x == n-1: ok = True; break
        if not ok: return False
    return True

def iroot(n):
    if n < 0: return None
    x = int(math.isqrt(n))
    return x

class Curve:
    def __init__(self, p, b):
        self.p = p; self.b = b
    def add(self, A, B):
        p = self.p
        if A is None: return B
        if B is None: return A
        x1,y1 = A; x2,y2 = B
        if x1 == x2 and (y1 + y2) % p == 0: return None
        if A == B:
            l = (3*x1*x1) * pow(2*y1, -1, p) % p
        else:
            l = (y2-y1) * pow(x2-x1, -1, p) % p
        x3 = (l*l - x1 - x2) % p
        y3 = (l*(x1-x3) - y1) % p
        return (x3,y3)
    def mul(self, k, A):
        R = None; Q = A
        while k:
            if k & 1: R = self.add(R, Q)
            Q = self.add(Q, Q); k >>= 1
        return R

def gen_instance(bits, rng):
    # find (t,s): 4p = t^2+27s^2, p prime 1 mod 3, N=p+1-t=h*r, r prime 1 mod 6, h small
    lo = 1 << (bits//2 - 1); hi = 1 << (bits//2)
    ntry = 0
    while True:
        ntry += 1
        if ntry % 2000 == 0: print("try", bits, ntry, flush=True)
        t = rng.randrange(lo, hi) | 1
        s = rng.randrange(lo//3, hi//3) | 1
        val = t*t + 27*s*s
        if val % 4: continue
        p = val // 4
        if p.bit_length() < bits-1 or p.bit_length() > bits+1: continue
        if p % 3 != 1: continue
        if not isprime(p): continue
        N = p + 1 - t
        # strip small factors
        h = 1; m = N
        r = None
        small = list(range(2, 300))
        for q in small:
            while m % q == 0:
                m //= q; h *= q
                if h.bit_length() > 14: break
        if h.bit_length() > 14 or m.bit_length() < bits-2: continue
        if isprime(m):
            r = m
            if r % 6 != 1 or r.bit_length() < bits-2: continue
            # P probability random point order divides N: need actual order = N
            # find twist b with trace t: random b, test [N]R == O on random R
            found = False
            for _ in range(80):
                rx = rng.randrange(1, p-1); ry = rng.randrange(1, p-1)
                b = (ry*ry - rx*rx*rx) % p
                if b == 0: continue
                C = Curve(p, b)
                R = (rx, ry)
                if C.mul(N, R) is not None: continue
                # N kills R. verify cofactor: order of R is exactly r if [h]R != O... R could be in smaller group; check mul(h*?,...)
                P = C.mul(N // r, R)
                if P is None: continue           # R in smaller subgroup
                if C.mul(r, P) is not None: continue
                found = True; break
            if not found: continue
            n = rng.randrange(2, r-1)
            Q = C.mul(n, P)
            return {"p":p,"b":b,"r":r,"h":h,"t":t,"s":s,"P":list(P),"Q":list(Q),"n":n}

def main():
    rng = random.Random(161805)
    out = []
    for bits, cnt in ((44, 200), (48, 200)):
        for i in range(cnt):
            inst = gen_instance(bits, rng)
            inst["bits"] = bits; inst["id"] = f"{bits}-{i}"
            out.append(inst)
            print("made", inst["id"], "p", inst["p"], "r", inst["r"], "h", inst["h"], flush=True)
    json.dump(out, open("/tmp/g05work/t1618/instances.json","w"))

main()
