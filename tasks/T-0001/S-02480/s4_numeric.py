#!/usr/bin/env python3
"""Numeric S4 check: for concrete x1,x2,x3,u values on E/F_10007 (y^2=x^3+2x+3),
Res_{x4}(S3x(x1,x2,x4), S3x(x3,x4,u)) as a univariate modular resultant, compared
against ground truth from explicit group arithmetic. Fast (<5 s)."""
import json, time, random
import sympy as sp

P, A, B = 10007, 2, 3
x4 = sp.Symbol('x4')

def f(x): return x**3 + A*x + B

def S3x(v1, v2, v3):
    H = (v1 + v2 + v3) * (v1 - v2)**2 - f(v1) - f(v2)
    return H*H - 4*f(v1)*f(v2)   # symbolic; Poly(..., modulus=P) reduces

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
while len(pts) < 40 and x < P:
    rhs = f(x) % P
    if pow(rhs, (P-1)//2, P) == 1:
        pts.append((x, pow(rhs, (P+1)//4, P)))
    x += 1

rnd = random.Random(7)
agree_pos = agree_neg = 0
tested = 0
t_min = 1.0
while tested < 60:
    p1, p2, p3 = (rnd.choice(pts) for _ in range(3))
    if len({p1[0], p2[0], p3[0]}) < 3: continue
    q1, q2, q3 = p1, p2, p3
    s = ec_add(ec_add(q1, q2), q3)
    if s is None: continue
    q4 = (s[0], (-s[1]) % P)   # q1+q2+q3+q4 = O, x-values generically distinct
    p4 = q4
    if len({p1[0], p2[0], p3[0], p4[0]}) < 4: continue
    tested += 1
    t = time.time()
    poly1 = sp.Poly(S3x(p1[0], p2[0], x4), x4, modulus=P)
    poly2 = sp.Poly(S3x(p3[0], p4[0], x4), x4, modulus=P)
    R = sp.resultant(poly1, poly2)
    dt = time.time() - t
    zero = (int(R) % P == 0)
    if zero: agree_pos += 1
    else: agree_neg += 1
print(json.dumps({"chord_quadruples_tested": tested,
                  "resultant_zero": agree_pos,
                  "resultant_nonzero_despite_chord": agree_neg,
                  "univariate_resultant_seconds_each": round(dt, 4)}))
