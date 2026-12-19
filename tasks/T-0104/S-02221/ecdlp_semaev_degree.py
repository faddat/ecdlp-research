#!/usr/bin/env python3
"""T-0104: Semaev summation polynomials for y^2 = x^3 + b (a = 0).

S_3: derived from collinearity: line through P1, P2 has third intersection x3
with x3 = t^2 - x1 - x2, t = (y2-y1)/(x2-x1); eliminate y1*y2.
S_4: x(P1+P2+P3+P4 = O) condition via x-sum formula, eliminating y-pairs.
Reports total degrees and a numeric sanity check on a concrete curve.
"""
import sympy as sp

x1, x2, x3, x4, b = sp.symbols('x1 x2 x3 x4 b')

def build_S3():
    A = (x2 - x1)**2 * (x1 + x2 + x3)
    S3 = (x1**3 + x2**3 + 2*b - A)**2 - 4*(x1**3 + b)*(x2**3 + b)
    return sp.factor(S3)

def xsum(xa, xb, sab, b):
    # x-coordinate of (Pa + Pb) with ya*yb = sab, on y^2 = x^3 + b
    lam2 = (xa**3 + xb**3 + 2*b - 2*sab) / (xb - xa)**2
    return sp.simplify(lam2 - xa - xb)

def build_S4():
    s12 = sp.symbols('s12', real=True)
    s34 = sp.symbols('s34', real=True)
    x12 = xsum(x1, x2, s12, b)
    x34 = xsum(x3, x4, s34, b)
    # condition x12 == x34 with s12^2 = (x1^3+b)(x2^3+b), s34 likewise:
    # eliminate s12, s34 by multiplying out: (X12 == X34) multiply denominators,
    # then square to remove s's:
    eq = sp.together(x12 - x34)
    num = sp.factor(sp.numer(sp.together(eq)))
    # num is linear in s12 and s34? square appropriately: isolate
    poly = sp.Poly(num, s12, s34)
    # num = c1*s12 + c0(s34-dependent)... do explicit: collect
    c_s12 = sp.Poly(num, s12).coeff_monomial(s12)
    rest = sp.expand(num - c_s12*s12)
    # rest is linear in s34: c_s34*s34 + c0
    c_s34 = sp.Poly(rest, s34).coeff_monomial(s34)
    c0 = sp.expand(rest - c_s34*s34)
    # c_s12*s12 + c_s34*s34 + c0 = 0, s12^2 = N12, s34^2 = N34.
    # Square once: (c_s34*s34 + c0)^2 = c_s12^2*N12 -> expand with s34^2=N34:
    # s34 = (c_s12^2*N12 - c_s34^2*N34 - c0^2) / (2*c_s34*c0)
    # Square again and equate to N34:
    N12 = (x1**3 + b)*(x2**3 + b)
    N34 = (x3**3 + b)*(x4**3 + b)
    num_ = c_s12**2*N12 - c_s34**2*N34 - c0**2
    S4 = sp.expand(num_**2 - 4*c_s34**2*c0**2*N34)
    return sp.factor(S4)

def total_degree(f):
    return sp.Poly(f, x1, x2, x3, x4).total_degree()

if __name__ == '__main__':
    S3 = build_S3()
    print('S3 built; total degree:', total_degree(S3))
    print('S3 =', str(S3)[:400])
    S4 = build_S4()
    print('S4 built; total degree:', total_degree(S4))
    print('S4 degree per variable max:', max(sp.Poly(S4, v).degree() for v in (x1, x2, x3, x4)))
    print('S4 size terms:', len(sp.Poly(S4, x1, x2, x3, x4).terms()))
    # numeric sanity check: small curve y^2 = x^3 + b
    p = 100003
    bb = 17
    # find a quadruple P1+P2+P3+P4 = O
    pts = []
    for xx in range(2, 500):
        rhs = (xx**3 + bb) % p
        y = pow(rhs, (p+1)//4, p)
        if y*y % p == rhs:
            pts.append((xx, y))
    # search 4 points summing to identity: use x(P1+P2)=x(P3+P4)
    import random
    random.seed(1)
    def ecadd(A_, B_):
        if A_ is None: return B_
        if B_ is None: return A_
        if A_[0] == B_[0] and (A_[1] + B_[1]) % p == 0: return None
        t = ((B_[1]-A_[1]) * pow(B_[0]-A_[0], -1, p)) % p
        x = (t*t - A_[0] - B_[0]) % p
        return (x, (t*(A_[0]-x) - A_[1]) % p)
    found = None
    for _ in range(500):
        Pa, Pb, Pc = random.choice(pts), random.choice(pts), random.choice(pts)
        S12 = ecadd(Pa, Pb)
        if S12 is None or S12[0] == Pc[0] or Pa[0] == Pb[0]: continue
        Pd = ecadd(S12, (Pc[0], (-Pc[1]) % p))  # P4 = -(P3 + S12)
        if Pd is None: continue
        found = (Pa, Pb, Pc, Pd); break
    def xadd(A_, B_):
        t = ((B_[1]-A_[1]) * pow(B_[0]-A_[0], -1, p)) % p
        return (t*t - A_[0] - B_[0]) % p
    if found:
        print('check x(P1+P2)==x(P3+P4):', xadd(found[0], found[1]) == xadd(found[2], found[3]))
        # proper collinear triple: P3 = -(P1+P2)
        Pa, Pb = random.choice(pts), random.choice(pts)
        S12 = ecadd(Pa, Pb)
        if S12 is not None and Pa[0] != Pb[0]:
            Pc = (S12[0], (-S12[1]) % p)
            vals3 = {x1: Pa[0], x2: Pb[0], x3: Pc[0], b: bb}
            print('S3(P1,P2,-(P1+P2)) == 0 mod p:', int(S3.subs(vals3)) % p == 0)
    print('quadruple found:', found is not None)
    if found:
        Pa, Pb, Pc, Pd = found
        vals = {x1: Pa[0], x2: Pb[0], x3: Pc[0], x4: Pd[0], b: bb}
        print('S3(P1,P2,P3) == 0 mod p:', int(S3.subs(vals)) % p == 0)
        print('S4(P1,P2,P3,P4) == 0 mod p:', int(S4.subs(vals)) % p == 0)
    print('FINAL:', 'semaev degree measurement done')
