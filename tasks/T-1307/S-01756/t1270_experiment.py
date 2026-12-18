#!/usr/bin/env python3
"""T-1270 formal-group lift-defect experiment (stdlib only)."""
import math, random, json, sys

def is_prime(n):
    if n<2: return False
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n%q==0: return n==q
    d=n-1;s=0
    while d%2==0: d//=2;s+=1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        if a%n==0: continue
        x=pow(a,d,n)
        if x in (1,n-1): continue
        for _ in range(s-1):
            x=x*x%n
            if x==n-1: break
        else: return False
    return True

def sqrt_mod(a,p):
    a%=p
    if a==0: return 0
    if pow(a,(p-1)//2,p)!=1: return None
    if p%4==3: return pow(a,(p+1)//4,p)
    q,s=p-1,0
    while q%2==0:q//=2;s+=1
    z=2
    while pow(z,(p-1)//2,p)!=p-1:z+=1
    m,c,t,r=s,pow(z,q,p),pow(a,q,p),pow(a,(q+1)//2,p)
    while t!=1:
        i,t2=0,t
        while t2!=1:t2=t2*t2%p;i+=1
        b=pow(c,1<<(m-i-1),p);m,c,t,r=i,b*b%p,t*b*b%p,r*b%p
    return r

def count_curve(p,a,b):
    # Legendre via square table
    sq=bytearray(p); sq[0]=0
    for y in range(1,p): sq[(y*y)%p]=1
    c=1
    for x in range(p):
        v=(x*x%p*x+a*x+b)%p
        c+= 1 if v==0 else (2 if sq[v] else 0)
    return c

def affine_add(P,Q,a,p):
    if P is None:return Q
    if Q is None:return P
    x1,y1=P;x2,y2=Q
    if x1==x2:
        if (y1+y2)%p==0:return None
        if y1==0:return None
        l=(3*x1*x1+a)*pow(2*y1,-1,p)%p
    else:l=(y2-y1)*pow(x2-x1,-1,p)%p
    x3=(l*l-x1-x2)%p
    return x3,(l*(x1-x3)-y1)%p

def affine_mul(k,P,a,p):
    R=None
    while k:
        if k&1:R=affine_add(R,P,a,p)
        P=affine_add(P,P,a,p);k>>=1
    return R

def find_point(a,b,p,want_order):
    # pick x until y exists and point order want_order (prime)
    for x in range(1,p):
        v=(x*x%p*x+a*x+b)%p
        y=sqrt_mod(v,p)
        if y is None or y==0: continue
        P=(x,y)
        if affine_mul(want_order,P,a,p) is None:
            return P
    return None

# ---- Jacobian arithmetic modulo p^2 ----
def jdbl(P,a,n):
    if P is None:return None
    X,Y,Z=P
    if (2*Y)%n==0:return None
    XX=X*X%n; YY=Y*Y%n; YYYY=YY*YY%n; ZZ=Z*Z%n
    S=4*X*YY%n
    M=(3*XX+a*ZZ*ZZ)%n
    X3=(M*M-2*S)%n
    Y3=(M*(S-X3)-8*YYYY)%n
    Z3=(2*Y*Z)%n
    return (X3,Y3,Z3)

def jadd(P,Q,a,n):
    if P is None:return Q
    if Q is None:return P
    X1,Y1,Z1=P; X2,Y2,Z2=Q
    Z1s=Z1*Z1%n; Z2s=Z2*Z2%n
    U1=X1*Z2s%n; U2=X2*Z1s%n
    S1=Y1*Z2s%n*Z2%n; S2=Y2*Z1s%n*Z1%n
    H=(U2-U1)%n; R=(S2-S1)%n
    if H==0:
        if R==0:return jdbl(P,a,n)
        return None
    H2=H*H%n; H3=H2*H%n
    X3=(R*R-H3-2*U1*H2)%n
    Y3=(R*(U1*H2-X3)-S1*H3)%n
    Z3=Z1*Z2%n*H%n
    return (X3,Y3,Z3)

def jmul(k,P,a,n):
    R=None
    Q=P
    while k:
        if k&1:R=jadd(R,Q,a,n)
        k>>=1
        if k: Q=jdbl(Q,a,n)
    return R

def hensel_lift(x,y,p,a,b):
    """Lift (x,y) mod p to E(Z/p^2) fixing integer representative x in [0,p)."""
    n=p*p
    # y = y0 + p*t, solve 2*y0*t = (x^3+a*x+b-y0^2)/p
    d=(x*x%n*x + a*x + b - y*y)%n
    assert d%p==0
    t=(d//p)*pow(2*y,-1,p)%p
    return (x,(y+p*t)%n)

def kappa(p,a,b,x,y):
    """Return kappa([r]L) for point (x,y) in E(Fp), where r=#E."""
    r=count_curve(p,a,b) if False else None
    # r passed in by caller? use closure not.

def kappa_given(p,a,b,r,x,y):
    n=p*p
    Pt=hensel_lift(x,y,p,a,b)
    R=jmul(r,Pt,a,n)
    if R is None:
        return None
    X,Y,Z=R
    if Y%p==0:
        raise ValueError('Y not unit for kernel parameter')
    t=(-X*Z%n)*pow(Y,-1,n)%n
    if t%p!=0:
        raise ValueError('t not divisible by p')
    return t//p%p

if __name__=='__main__':
    # find an anomalous curve at small p
    found=None
    for p in [1009,1013,1021,1031,1033,1039,1049,1051,1061,1063]:
        if not is_prime(p): continue
        rng=random.Random(p)
        for att in range(1000):
            a=rng.randrange(p); b=rng.randrange(p-2)+1
            if (4*a*a*a+27*b*b)%p==0: continue
            N=count_curve(p,a,b)
            if N==p:
                found=(p,a,b,att); break
        if found: break
    print('anomalous',found)
    p,a,b,att=found
    P=find_point(a,b,p,p); print('P',P,affine_mul(p,P,a,p))
    n=p*p
    Pt=hensel_lift(P[0],P[1],p,a,b)
    R=jmul(p,(Pt[0],Pt[1],1),a,n); print('jmul p len',None if R is None else (R[0]%p,R[1]%p,R[2]%p))
    # verify projective eq: Y^2 Z == X^3 + a X Z^2 + b Z^3
    print('eq', (R[1]*R[1]*R[2]-R[0]**3-a*R[0]*R[2]**2-b*R[2]**3)%n==0)
    # kappa
    if R is None: print('O exact')
    else:
      X,Y,Z=R; t=(-X*Z%n)*pow(Y,-1,n)%n
      print('t%p',t%p,'kappa',t//p%p if t%p==0 else None)
    # check linear rho for several n
    kp=kappa_given(p,a,b,p,P[0],P[1]); print('kappaP',kp)
    for nn in [1,2,3,5,7,11,100,200]:
        Q=affine_mul(nn,P,a,p); qx,qy=Q
        kq=kappa_given(p,a,b,p,qx,qy)
        print(nn,kq, 'ratio', (kq*pow(kp,-1,p)%p if kp else None))

# ---------------------------------------------------------------------------
# p^2 p-adic kernel parameter end-to-end (handles the final non-unit H step)
# ---------------------------------------------------------------------------
from fractions import Fraction

class Nonunit(Exception): pass

def aff_jac(T,p,a,b=None):
    n=p*p
    X,Y,Z=T
    zi=pow(Z,-1,n)
    return X*zi*zi%n, Y*zi*zi*zi%n

def singular_kappa(R,Q,p,a):
    """R+Q points over Z/p^2 whose reductions are negatives (H divisible by p).
    Compute the formal parameter t of the E_1 sum by exact rational affine addition."""
    n=p*p
    x1,y1=aff_jac(R,p,a); x2,y2=aff_jac(Q,p,a)
    # rational affine addition with integer representatives (valid to p^2)
    lam=Fraction(y2-y1,x2-x1)
    x3=lam*lam-x1-x2
    y3=lam*(x1-x3)-y1
    t=-x3/y3
    num,den=t.numerator,t.denominator
    if den%p==0: raise ValueError('singular t denominator p')
    tm=(num%n)*pow(den,-1,n)%n
    if tm%p!=0: raise ValueError(('t not divisible by p',tm))
    return tm//p%p

def jmul_kappa(k,P,a,n,p):
    """Return kappa([k]Ptilde) for P affine over Z/p^2 (when k=order mod p -> E1)."""
    R=None; Q=(P[0],P[1],1)
    while k:
        if k&1:
            if R is not None:
                X1,Y1,Z1=R; X2,Y2,Z2=Q
                Z1s=Z1*Z1%n; Z2s=Z2*Z2%n
                U1=X1*Z2s%n; U2=X2*Z1s%n
                H=(U2-U1)%n
                if H%p==0 and H!=0:
                    if k!=1: raise ValueError('nonunit before final step')
                    return singular_kappa(R,Q,p,a)
            R=jadd(R,Q,a,n)
        k>>=1
        if k: Q=jdbl(Q,a,n)
    return None

def kappa_given2(p,a,b,r,x,y):
    n=p*p
    x,yt=hensel_lift(x,y,p,a,b)
    return jmul_kappa(r,(x,yt),a,n,p)
