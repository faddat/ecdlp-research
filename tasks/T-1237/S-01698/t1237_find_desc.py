#!/usr/bin/env python3
"""Search j=0 prime-order curves where Frobenius is scalar mod 7, enabling a
rational descending 7-isogeny to j != 0.  Uses sympy only to factor psi_7."""
import sys,json,random,time
import os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
from t1237_velu_lib import velu_from_factor, factor_coeff_low
from t1237_curves import make_curve, Curve
x=sp.symbols('x')

def psi7_poly(b):
    psi3=3*x**4+12*b*x;F4=x**6+20*b*x**3-8*b**2
    psi5=32*(x**3+b)**2*F4-psi3**3
    return psi5*psi3**3-128*(x**3+b)**2*F4**3

def try_desc(E,P,r,l=7):
    p=E.p;b=E.b;t=p+1-r
    if (t*t-4*p)%l!=0: return None
    fac=sp.factor_list(psi7_poly(b),modulus=p)[1]
    for expr,e in fac:
        if sp.degree(expr,x)!=(l-1)//2: continue
        f=factor_coeff_low(expr,p)
        v=velu_from_factor(f,p,b,P[0],P[1])
        Ap=(-5*v['t_total'])%p; Bp=v['Bp']
        if Ap==0 or Bp==0: continue
        E2=Curve(p,Ap,Bp);P2=(v['xP'],v['yP'])
        if (P2[1]**2-P2[0]**3-Ap*P2[0]-Bp)%p: continue
        # rP2==O; if r prime, P2 != O suffices
        if E2.mul(r,P2) is not None: continue
        return {'Ap':Ap,'Bp':Bp,'kernel':f,'Pprime':list(P2)}
    return None

def main():
    out={}
    for bits in (24,28,32):
        rng=random.Random(0x1237D000+bits);t0=time.time();tries=0
        while True:
            tries+=1
            E,P,r=make_curve(bits,rng);tries_local=tries
            d=try_desc(E,P,r,7)
            if d is not None:break
            if tries>200:raise RuntimeError('no curve')
        # beta/lambda
        g=2
        while True:
            beta=pow(g,(E.p-1)//3,E.p)
            if beta!=1:break
            g+=1
        h=2
        while True:
            lam=pow(h,(r-1)//3,r)
            if lam!=1:break
            h+=1
        val=None
        for bt in (beta,beta*beta%E.p):
            for ll in (lam,lam*lam%r):
                if E.mul(ll,P)==(bt*P[0]%E.p,P[1]):val=(bt,ll)
        assert val
        beta,lam=val
        out[str(bits)]={'bits':bits,'p':E.p,'a':E.a,'b':E.b,'r':r,'P':list(P),
                        'beta':beta,'lam':lam,'desc':d}
        print(bits,'tries',tries,'p',E.p,'r',r,'Ap',d['Ap'],'Bp',d['Bp'],'sec',round(time.time()-t0,2),flush=True)
        json.dump(out,open('t1237_curves_new.json','w'),indent=2)
if __name__=='__main__':main()
