#!/usr/bin/env python3
"""Standalone fast verifier for T-1104 (Teichmuller-lift p-adic torsion discrepancy).

It re-certifies all curves, reconstructs the canonical lift / Teichmuller r-torsion
lifts from scratch in Z/p^2Z, re-checks every nonzero point, G_6 equivariance,
negation invariance, the exact interpolation degree of g(u) (u = x^3), and the
additive-character / discrete-log cross-correlation peaks.

Reads t1104_cert.json (same directory).  Requires only Python + numpy.
"""
import json
import math
import time
from pathlib import Path
import numpy as np

# ---------------------------------------------------------------- prime helpers
def is_prime(n):
    if n < 2: return False
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % q == 0: return n == q
    d = n-1; s = 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2,325,9375,28178,450775,9780504,1795265022):
        if a % n == 0: continue
        x = pow(a,d,n)
        if x in (1,n-1): continue
        for _ in range(s-1):
            x = x*x % n
            if x == n-1: break
        else: return False
    return True

def sqrt_mod(a,p):
    a %= p
    if a == 0: return 0
    if pow(a,(p-1)//2,p) != 1: return None
    if p % 4 == 3: return pow(a,(p+1)//4,p)
    q = p-1; s = 0
    while q % 2 == 0: q //= 2; s += 1
    z = 2
    while pow(z,(p-1)//2,p) != p-1: z += 1
    m = s; c = pow(z,q,p); t = pow(a,q,p); x = pow(a,(q+1)//2,p)
    while t != 1:
        i = 1; tt = t*t % p
        while tt != 1: tt = tt*tt % p; i += 1
        bb = pow(c, 1 << (m-i-1), p)
        x = x*bb % p; t = t*bb % p*bb % p; c = bb*bb % p; m = i
    return x

def curve_order(p,b):
    """#E(F_p) for y^2=x^3+b by the quadratic-character sum."""
    qr = set(x*x % p for x in range(p))
    cnt = 1
    for x in range(p):
        v = (x*x % p*x + b) % p
        if v == 0: cnt += 1
        elif v in qr: cnt += 2
    return cnt

def find_point(p,b):
    for x in range(p):
        v = (x*x % p*x + b) % p
        y = sqrt_mod(v,p)
        if v != 0 and y is not None:
            return (x,y)
    raise ValueError("no affine point")

def cube_root_unity(p):
    for g in range(2,p):
        beta = pow(g,(p-1)//3,p)
        if beta != 1:
            return beta
    raise ValueError

def aff_add(P,Q,a,p):
    if P is None: return Q
    if Q is None: return P
    x1,y1 = P; x2,y2 = Q
    if x1 == x2:
        if (y1+y2) % p == 0: return None
        lam = (3*x1*x1 + a)*pow(2*y1,-1,p) % p
    else:
        lam = (y2-y1)*pow(x2-x1,-1,p) % p
    x3 = (lam*lam-x1-x2) % p
    return (x3,(lam*(x1-x3)-y1) % p)

def aff_mul(k,P,a,p):
    R = None; Q = P
    while k:
        if k & 1: R = aff_add(R,Q,a,p)
        Q = aff_add(Q,Q,a,p); k >>= 1
    return R

# ---------------------------------------------------- Jacobian arithmetic mod p^2
class JacOps:
    """Jacobian point arithmetic on Y^2 = X^3 + B over Z/p^2 (a=0)."""
    def __init__(self, p2, B):
        self.p2 = p2; self.B = B % p2
    def dbl(self, P):
        if P is None: return None
        p2 = self.p2
        X,Y,Z = P
        if Z == 0: return None
        YY = Y*Y % p2
        if YY == 0: return None
        S = 4*X*YY % p2
        M = 3*X*X % p2
        X3 = (M*M - 2*S) % p2
        Y3 = (M*(S-X3) - 8*YY*YY) % p2
        Z3 = 2*Y*Z % p2
        if Z3 == 0: return None
        return (X3,Y3,Z3)
    def add(self, P, Q):
        if P is None: return Q
        if Q is None: return P
        p2 = self.p2
        X1,Y1,Z1 = P; X2,Y2,Z2 = Q
        Z1Z1 = Z1*Z1 % p2; Z2Z2 = Z2*Z2 % p2
        U1 = X1*Z2Z2 % p2; U2 = X2*Z1Z1 % p2
        S1 = Y1*Z2 % p2*Z2Z2 % p2
        S2 = Y2*Z1 % p2*Z1Z1 % p2
        H = (U2-U1) % p2; R = (S2-S1) % p2
        if H == 0:
            if R == 0: return self.dbl(P)
            return None
        HH = H*H % p2; HHH = HH*H % p2
        V = U1*HH % p2
        X3 = (R*R - HHH - 2*V) % p2
        Y3 = (R*(V-X3) - S1*HHH) % p2
        Z3 = H*Z1 % p2*Z2 % p2
        if Z3 == 0: return None
        return (X3,Y3,Z3)
    def mul(self, k, P):
        R = None; Q = P
        while k:
            if k & 1: R = self.add(R,Q)
            Q = self.dbl(Q); k >>= 1
        return R
    def oncurve(self, P):
        if P is None: return True
        X,Y,Z = P; p2 = self.p2
        return (Y*Y - X**3 - self.B*pow(Z,6,p2)) % p2 == 0
    def s_param(self, P):
        X,Y,Z = P; p2 = self.p2
        return (-X*Z % p2) * pow(Y,-1,p2) % p2

def teich_generator(p,b,r,P):
    """P_teich (affine mod p^2) for the generator P.
    Lift P to E_can, compute T=[r]R_tilde in E_1, turn its local parameter into
    -[r^{-1}]T, and translate back: x(P+Q)=x(P)+2*y(P)*s(Q) (mod p^2)."""
    p2 = p*p; B = pow(b,p,p2)
    J = JacOps(p2,B)
    x,y = P
    k0 = (y*y - x**3 - b)//p
    t = (((B-b)//p - k0) * pow(2*y,-1,p)) % p
    Rlift = (x,(y+p*t) % p2,1)
    assert J.oncurve(Rlift)
    T = J.mul(r,Rlift)
    assert T is not None and T[2] % p == 0 and J.oncurve(T)
    sT = J.s_param(T)
    assert sT % p == 0
    alpha = pow(r % p, -1, p)
    sc = alpha*sT % p2
    Xte = (x - 2*y*sc) % p2
    rhs = (Xte**3 + B) % p2
    assert (rhs - y*y) % p == 0
    tY = ((rhs-y*y)//p)*pow(2*y,-1,p) % p
    Yte = (y + p*tY) % p2
    assert (Yte*Yte - rhs) % p2 == 0
    assert J.mul(r,(Xte,Yte,1)) is None
    return (Xte,Yte)

def interp_monomial(points,p):
    n = len(points)
    us = [a for a,b in points]; vals = [b for a,b in points]
    dd = vals[:]
    for j in range(1,n):
        for i in range(n-1,j-1,-1):
            dd[i] = (dd[i]-dd[i-1])*pow((us[i]-us[i-j]) % p,-1,p) % p
    poly = [dd[n-1]]
    for i in range(n-2,-1,-1):
        new = [0]*(len(poly)+1)
        for k,c in enumerate(poly):
            new[k+1] = (new[k+1] + c) % p
            new[k] = (new[k] - c*us[i]) % p
        new[0] = (new[0] + dd[i]) % p
        poly = new
    while len(poly) > 1 and poly[-1] % p == 0: poly.pop()
    return poly

def horner(cs,x,p):
    r = 0
    for c in reversed(cs): r = (r*x+c) % p
    return r

def direct_corr(darr,r,p,c,t):
    """Direct (non-FFT) value of |sum_{n=1}^{r-1} exp(2*pi*i*(c*delta_n/p + t*n/r))|/(r-1)."""
    z = np.exp(2j*np.pi*(((c*darr) % p)/p + (t*np.arange(1,r))/r))
    return float(abs(z.sum())/(r-1))

def main():
    t0 = time.time()
    here = Path(__file__).resolve().parent
    data = json.loads((here / 't1104_cert.json').read_text())
    curves = data['curves']; corr = data['corr']
    assert len(curves) == len(corr) == data['n_curves'] == 20
    points_verified = 0
    all_torsion = True; all_equi = True; all_neg = True
    full_degree = 0; max_gap = 0
    c1_above = 0; allc_above = 0; allc_checks = 0
    best_allc_ratio = 0.0; best_c1_ratio = 0.0
    for rec, cr in zip(curves, corr):
        p,b,r,beta,N,deg = rec['p'],rec['b'],rec['r'],rec['beta'],rec['N'],rec['deg']
        assert cr['p'] == p
        assert is_prime(p) and is_prime(r) and p % 3 == 1 and p > 3 and r > 3 and r != p
        assert b % p != 0 and pow(b,(p-1)//2,p) in (1,p-1)
        assert curve_order(p,b) == r
        assert (r-1) % 6 == 0 and N == (r-1)//6
        assert pow(beta,3,p) == 1 and beta != 1
        P = find_point(p,b)
        assert aff_mul(r,P,0,p) is None
        # canonical-lift r-torsion generator and all its multiples
        Pte = teich_generator(p,b,r,P)
        p2 = p*p; J = JacOps(p2,pow(b,p,p2))
        Xs = []; Ds = []
        Q = P; Rt = (Pte[0],Pte[1],1)
        x_by = {}
        for n in range(1,r):
            X,Y,Z = Rt
            zi = pow(Z,-1,p2); Xa = X*zi % p2*zi % p2; Ya = Y*zi % p2*zi % p2*zi % p2
            xm = Xa % p
            assert (xm, Ya % p) == Q
            if n < r-1: assert J.oncurve(Rt)
            if J.mul(r,(Xa,Ya,1)) is not None: all_torsion = False
            d = ((Xa - pow(xm,p,p2)) % p2)//p
            Ds.append(d); c1 = d
            if xm in x_by: assert x_by[xm] == d
            else: x_by[xm] = d
            points_verified += 1
            if n < r-1:
                Rt = J.add(Rt,(Pte[0],Pte[1],1)); Q = aff_add(Q,P,0,p); assert Q is not None
        # full walk closes at O
        assert J.add(Rt,(Pte[0],Pte[1],1)) is None
        assert Ds == rec['delta']
        for n in range(1,r):
            if Ds[n-1] != Ds[r-n-1]: all_neg = False
        for xm,d in x_by.items():
            xp = beta*xm % p
            assert xp in x_by
            if x_by[xp] != beta*d % p: all_equi = False
        uq = {}
        for xm,d in x_by.items():
            u = pow(xm,3,p); q = d*pow(xm,-1,p) % p
            if u in uq: assert uq[u] == q
            else: uq[u] = q
        assert len(uq) == N
        pts = list(uq.items())
        coeff = interp_monomial(pts,p)
        for (u,q) in pts: assert horner(coeff,u,p) == q
        assert len(coeff)-1 == deg
        gap = (N-1) - deg
        max_gap = max(max_gap,gap)
        if deg == N-1: full_degree += 1
        # ---- exact additive-character / dlog cross-correlation (all c in F_p*, all t) ----
        darr = np.array(Ds,dtype=np.int64)
        thr = 3.0*math.sqrt(math.log(r)/r)
        assert abs(thr - cr['threshold']) < 1e-12
        seq = np.empty(r,dtype=np.complex128); seq[0] = 0.0+0j
        # c=1
        seq[1:] = np.exp(2j*np.pi*darr/p)
        F = np.fft.fft(seq)
        mags = np.abs(F[1:])
        i1 = int(mags.argmax())+1
        m1 = float(mags.max()/(r-1))
        assert abs(m1 - cr['c1_max']) < 1e-9 and i1 == cr['c1_t']
        assert abs(direct_corr(darr,r,p,1,i1) - m1) < 1e-9
        if m1 > thr: c1_above += 1
        best_c1_ratio = max(best_c1_ratio, m1/thr)
        bestm = 0.0; bc = 0; bt = 0
        for c in range(1,p):
            seq[1:] = np.exp(2j*np.pi*((c*darr) % p)/p)
            F = np.fft.fft(seq)
            mags = np.abs(F[1:])
            mm = float(mags.max()/(r-1)); ii = int(mags.argmax())+1
            if mm > bestm: bestm = mm; bc = c; bt = ii
            if mm > thr: allc_above += 1
            allc_checks += 1
        assert abs(bestm - cr['allc_max']) < 1e-9 and bc == cr['allc_c'] and bt == cr['allc_t']
        assert abs(direct_corr(darr,r,p,bc,bt) - bestm) < 1e-9
        best_allc_ratio = max(best_allc_ratio, bestm/thr)
    result = {
        "ok": True,
        "curves_verified": 20,
        "points_verified": points_verified,
        "all_r_torsion": bool(all_torsion),
        "all_equivariant": bool(all_equi),
        "all_negation_invariant": bool(all_neg),
        "full_degree_count": full_degree,
        "max_degree_gap": max_gap,
        "c1_above_threshold": c1_above,
        "allc_checks": allc_checks,
        "allc_above_threshold": allc_above,
        "max_c1_ratio_rounded": round(best_c1_ratio,3),
        "max_allc_ratio_rounded": round(best_allc_ratio,3),
        "all_checks_passed": bool(all_torsion and all_equi and all_neg and full_degree==20 and allc_above==0 and c1_above==0),
        "runtime_s": round(time.time()-t0,2),
    }
    print("ECDLP_RESULT_JSON: " + json.dumps(result))
    assert result["all_checks_passed"]

if __name__ == '__main__':
    main()
