"""Re-checks every stored certificate (curve order, [n_j]P == Q_j, known relations) and prints the calibration table.
Pure stdlib. Last stdout line is a JSON object."""
import json, math, sys, time
from statistics import mean, stdev
t0 = time.time()
D = json.load(open(sys.argv[1] if len(sys.argv) > 1 else "certs.json"))

def isprime(n):
    if n < 2: return False
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % q == 0: return n == q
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

class Curve:
    def __init__(s, c):
        s.p, s.a, s.b, s.r = c["p"], c["a"], c["b"], c["r"]; s.G = (c["Px"], c["Py"])
    def on(s, P): return P is None or (P[1]*P[1] - P[0]**3 - s.a*P[0] - s.b) % s.p == 0
    def add(s, P, Q):
        p = s.p
        if P is None: return Q
        if Q is None: return P
        if P[0] == Q[0]:
            if (P[1]+Q[1]) % p == 0: return None
            l = (3*P[0]*P[0] + s.a) * pow(2*P[1], -1, p) % p
        else: l = (Q[1]-P[1]) * pow(Q[0]-P[0], -1, p) % p
        x = (l*l - P[0] - Q[0]) % p
        return (x, (l*(P[0]-x) - P[1]) % p)
    def mul(s, P, k):
        R = None
        while k:
            if k & 1: R = s.add(R, P)
            P = s.add(P, P); k >>= 1
        return R
    def lift(s, x, par):
        y = pow((x**3 + s.a*x + s.b) % s.p, (s.p+1)//4, s.p)
        assert y*y % s.p == (x**3 + s.a*x + s.b) % s.p
        return (x, y if y & 1 == par else s.p - y)

cur = {}
for c in D["curves"]:
    C = Curve(c); cur[(c["bits"], c["id"])] = C
    assert isprime(C.p) and C.p % 4 == 3 and isprime(C.r)
    assert (4*C.a**3 + 27*C.b**2) % C.p != 0 and C.on(C.G) and C.mul(C.G, C.r) is None
    assert (C.p+1-C.r)**2 < 4*C.p, "Hasse"            # trace within Hasse bound
    assert C.r > 4*math.sqrt(C.p) + 1                  # r is the only multiple in the Hasse interval -> |E| = r
ntg = 0
cells = {}
for I in D["instances"]:
    C = cur[(I["bits"], I["curve"])]; Q = []
    for t in I["t"]:
        q = C.lift(t[0], t[1]); assert C.on(q); Q.append(q)
        n = t[2]; assert 0 < n < C.r and C.mul(C.G, n) == q; ntg += 1
        if len(t) == 5: assert Q[t[3]] is not None and C.add(Q[t[3]], C.mul(C.G, t[4])) == q   # known relation Q_j = Q_s + c P
    assert len(I["t"]) == I["M"]
    cells.setdefault((I["part"], I["bits"], I["M"], I["k"]), []).append(I["ops"])
TC = {29: 2.045, 14: 2.145}
rows = []
for (part, bits, M, k), ops in sorted(cells.items()):
    r = {c["bits"]: c["r"] for c in D["curves"]}[bits]
    Me = M - k
    rat = [o / math.sqrt(Me * r) for o in ops]; m = mean(rat); h = TC[29] * stdev(rat) / math.sqrt(len(rat))
    lb = math.sqrt(1 / math.e) * (0.5 / (Me+1)) ** (1/(2*Me))      # R18.1: T >= lb*sqrt(Me*r) at success prob 1/2
    lb1 = math.sqrt(1 / math.e) * (1.0 / (Me+1)) ** (1/(2*Me))     # same at success prob 1 (every run solved all targets)
    rows.append(dict(part=part, bits=bits, M=M, k=k, Meff=Me, n=len(ops), mean=round(m, 3), ci95=round(h, 3), lb_const=round(lb, 3), lb_const_eps1=round(lb1, 3), ratio_to_lb=round(m/lb1, 2)))
print("part bits  M  k Meff  n   ops/sqrt(Meff r)  +-95%   LB(eps=1/2)  LB(eps=1)  meas/LB(eps=1)")
for x in rows: print(f"{x['part']:>4} {x['bits']:>4} {x['M']:>2} {x['k']:>2} {x['Meff']:>3} {x['n']:>3}   {x['mean']:>8}  {x['ci95']:>8}   {x['lb_const']:>8}   {x['lb_const_eps1']:>8}   {x['ratio_to_lb']:>8}")
if len(sys.argv) > 2: json.dump(rows, open(sys.argv[2], "w"))
print(json.dumps({"ok": True, "targets_verified": ntg, "instances": len(D["instances"]), "cells": len(rows), "seconds": round(time.time()-t0, 1)}))
