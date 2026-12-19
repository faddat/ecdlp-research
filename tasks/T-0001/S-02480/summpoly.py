#!/usr/bin/env python3
"""Experiment 2: x-only Semaev relation derived by hand (chord + Vieta),
verified numerically, then S_4 as modular resultant, plus a Gröbner probe.
All symbolic work is over GF(P), P = 10007. Prints JSON."""
import json, time, random, sys
import sympy as sp

P, A, B = 10007, 2, 3
x1, x2, x3 = sp.symbols('x1 x2 x3')

def f(x):
    return x**3 + A*x + B

def build_S3x():
    """Sum-zero condition, x-only:
    (x1+x2+x3)(x1-x2)^2 = (y2-y1)^2 = f1 + f2 - 2 y1 y2.
    Squaring the residual H = (x1+x2+x3)(x1-x2)^2 - f1 - f2:
       H^2 - 4 f1 f2 = 0.
    Valid: vanishes iff x3 = lambda^2 - x1 - x2 for a chord through
    (x1, +-y1), (x2, +-y2) — i.e. iff the triple sums to O for some y-signs."""
    H = sp.expand((x1 + x2 + x3) * (x1 - x2)**2 - f(x1) - f(x2))
    S = sp.expand(H**2 - 4 * f(x1) * f(x2))
    return sp.Poly(S, x1, x2, x3, modulus=P)

def main():
    t0 = time.time()
    S = build_S3x()
    t1 = time.time()
    print(json.dumps({"S3x_build_seconds": round(t1 - t0, 3),
                      "S3x_degree_per_var": {str(v): S.degree(v)
                                             for v in (x1, x2, x3)}}), flush=True)
    # numeric verification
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
        rhs = f(x) % P
        if pow(rhs, (P-1)//2, P) == 1:
            pts.append((x, pow(rhs, (P+1)//4, P)))
        x += 1
    rnd = random.Random(42)
    tp = tn = fp = fn = 0
    triples = []
    # deliberate sum-zero triples: p3 = -(p1+p2), y3 = -y(-p3)...
    attempts = 0
    while len([1 for t in triples if t[2]]) < 300 and attempts < 10000:
        attempts += 1
        q1 = rnd.choice(pts); q2 = rnd.choice(pts)
        if q1[0] == q2[0]: continue
        s = ec_add(q1, q2)
        if s is None: continue
        neg = (s[0], (-s[1]) % P)   # -s
        triples.append((q1, q2, neg, True))
    for _ in range(300):
        t = [rnd.choice(pts) for _ in range(3)]
        triples.append((t[0], t[1], t[2], False))
    for q1, q2, q3, sz in triples:
        v = S.eval([q1[0], q2[0], q3[0]]) % P == 0
        if sz and v: tp += 1
        elif sz and not v: fn += 1
        elif v and not sz: fp += 1
        else: tn += 1
    print(json.dumps({"S3x_verification": {"sum_zero_and_zero": tp,
                                           "sum_ne_and_ne": tn,
                                           "false_pos": fp,
                                           "false_neg": fn}}), flush=True)
    # S_4 modular resultant: Res_{x4}(S3x(x1,x2,x4), S3x(x3,x4,u))
    u, x4 = sp.symbols('u x4')
    t0 = time.time()
    d = sp.Symbol('d')
    S3b_expr = (S.as_expr().subs(x1, d).subs(x3, u).subs(d, x3)
                .subs(x2, x4))
    S3a = sp.Poly(S.as_expr().subs({x3: x4}), x4, x1, x2, modulus=P)
    S3b = sp.Poly(S3b_expr, x4, x3, u, modulus=P)
    # align rings: use a common ring
    gens = (x4, x1, x2, x3, u)
    S3a = sp.Poly(S3a.as_expr(), *gens, modulus=P)
    S3b = sp.Poly(S3b.as_expr(), *gens, modulus=P)
    R = S3a.resultant(S3b)   # eliminates x4
    t1 = time.time()
    Rex = sp.expand(R.as_expr())
    print(json.dumps({"S4_seconds": round(t1 - t0, 2),
                      "S4_degree_per_var": {str(v): int(sp.degree(Rex, v))
                                            for v in (x1, x2, x3, u)},
                      "S4_total_degree": int(sp.Poly(Rex, *gens[1:],
                                                 modulus=P).total_degree())}),
          flush=True)
    # Gröbner probe: {S3x(7,11,z1), S3x(7,11,z2)} mod 101
    z1, z2 = sp.symbols('z1 z2')
    F1 = sp.Poly(S.as_expr().subs({x1: 7, x2: 11, x3: z1}), z1, modulus=101)
    F2 = sp.Poly(S.as_expr().subs({x1: 7, x2: 11, x3: z2}), z2, modulus=101)
    t0b = time.time()
    G = sp.groebner([F1.as_expr(), F2.as_expr()], z1, z2, order='lex',
                    modulus=101)
    t_gb = round(time.time() - t0b, 3)
    print(json.dumps({"S3_pair_GB_seconds_mod101": t_gb,
                      "GB_polys": len(G.polys)}), flush=True)

if __name__ == "__main__":
    main()
