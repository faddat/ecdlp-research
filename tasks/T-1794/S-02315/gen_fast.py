#!/usr/bin/env python3
"""Faster j=0 curve search: one BSGS per prime p gives the trace t0 of one sextic twist;
4p = t0^2 + 3*v^2 then gives the six candidate traces, and a prime candidate order is
realised by searching b.  Every curve is still certified by [n]P = O with n prime > 4*sqrt(p)."""
import importlib.util, json, random, sys
import os
spec=importlib.util.spec_from_file_location("gc",
    os.path.join(os.path.dirname(os.path.abspath(__file__)), "gen_curves.py"))
gc=importlib.util.module_from_spec(spec); spec.loader.exec_module(gc)
isqrt=gc.isqrt

def rand_point(p,b,rng):
    for _ in range(80):
        x=rng.randrange(0,p); w=(x*x%p*x+b)%p
        if pow(w,(p-1)//2,p)!=1: continue
        y=gc.tonelli(w,p)
        if y is None: continue
        return (x,y)
    return None

def find(bits,count,seed):
    rng=random.Random(seed); out=[]; tried=0; bsgs=0
    while len(out)<count:
        tried+=1
        p=rng.randrange(1<<(bits-1),1<<bits)|1
        if p%3!=1 or not gc.is_prime(p): continue
        g=2
        while pow(g,(p-1)//2,p)==1 or pow(g,(p-1)//3,p)==1: g+=1
        beta=pow(g,(p-1)//3,p)
        b0=rng.randrange(1,p); P0=rand_point(p,b0,rng)
        if P0 is None: continue
        n0=gc.point_order_bsgs(P0,p,b0); bsgs+=1
        if n0 is None: continue
        t0=p+1-n0
        rem=4*p-t0*t0
        if rem<0 or rem%3: continue
        v=isqrt(rem//3)
        if 3*v*v!=rem: continue
        cands=set()
        for t in (t0,-t0):
            cands.add(t)
            for s in (t+3*v, t-3*v):
                if s%2==0: cands.add(s//2); cands.add(-(s//2))
        got=None
        for t in sorted(cands):
            n=p+1-t
            if n<=4*isqrt(p) or n.bit_length()!=bits: continue
            if not gc.is_prime(n): continue
            for _ in range(40):
                b=rng.randrange(1,p); P=rand_point(p,b,rng)
                if P is None: continue
                if gc.ec_mul(n,P,p,b) is None:
                    got=(b,P,n); break
            if got: break
        if not got: continue
        b,P,n=got
        out.append({'p':p,'b':b,'r':n,'beta':beta,'Px':P[0],'Py':P[1]})
    return out,tried,bsgs

if __name__=='__main__':
    bits=int(sys.argv[1]); ncurves=int(sys.argv[2]); ntgt=int(sys.argv[3]); seed=int(sys.argv[4])
    cs,tried,bsgs=find(bits,ncurves,seed)
    rng=random.Random(seed*7919+bits); inst=[]
    for ci,c in enumerate(cs):
        p,b,r,beta,Px,Py=c['p'],c['b'],c['r'],c['beta'],c['Px'],c['Py']
        P=(Px,Py)
        assert gc.is_prime(p) and gc.is_prime(r) and p%3==1
        assert (Py*Py-Px*Px*Px-b)%p==0 and (27*b*b)%p!=0
        assert gc.ec_mul(r,P,p,b) is None and r>4*isqrt(p)
        assert pow(beta,3,p)==1 and beta!=1
        s=gc.tonelli((-3)%r,r); inv2=pow(2,-1,r); lam=None
        for L in ((-1+s)*inv2%r,(-1-s)*inv2%r):
            if gc.ec_mul(L,P,p,b)==(beta*Px%p,Py): lam=L
        assert lam is not None and (lam*lam+lam+1)%r==0
        for t in range(ntgt):
            nn=rng.randrange(1,r); Q=gc.ec_mul(nn,P,p,b)
            inst.append({'curve':ci,'p':p,'b':b,'beta':beta,'r':r,'lam':lam,
                         'Px':Px,'Py':Py,'Qx':Q[0],'Qy':Q[1],'n':nn})
    print(json.dumps({'bits':bits,'ncurves':len(cs),'ntargets':ntgt,'tried_primes':tried,'bsgs_calls':bsgs,'instances':inst}))
