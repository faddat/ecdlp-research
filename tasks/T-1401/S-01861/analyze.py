import json, subprocess, math, random, sys, os, time
import numpy as np
from lib import *
curves=json.load(open("curves.json"))
HALF=int(os.environ.get("HALF","1"))
OUT="data.json" if HALF else "data_full.json"
rng_master=np.random.default_rng(20261218)

def tabulate(c):
    pre=f"tab_{c['bits']}_{c['seed']}"
    if not os.path.exists(pre+".x.u32"):
        subprocess.check_call(["./tab"]+[str(c[k]) for k in ("p","a","b","x0","y0","r")]+[pre])
    X=np.fromfile(pre+".x.u32",dtype=np.uint32).astype(np.int64)
    Y=np.fromfile(pre+".y.u32",dtype=np.uint32).astype(np.int64)
    return X,Y,pre

def legendre_table(p):
    qr=np.zeros(p,dtype=np.int8); ys=np.arange(1,(p-1)//2+1,dtype=np.int64); qr[ys*ys%p]=1
    v=qr[1:]; v[v==0]=-1
    return qr

def check_tab(c,X,Y,rng,k=1000):
    p,a,b,r=c['p'],c['a'],c['b'],c['r']
    # (1) every entry on the curve (vectorised), (2) 1000 random entries verified by independent double-and-add [n]P == Q
    on=((Y*Y-(X*X%p*X+a*X+b))%p==0).all()
    def add(P,Q):
        if P is None: return Q
        if Q is None: return P
        x1,y1=P;x2,y2=Q
        if x1==x2:
            if (y1+y2)%p==0: return None
            l=(3*x1*x1+a)*pow(2*y1,-1,p)%p
        else: l=(y2-y1)*pow(x2-x1,-1,p)%p
        x3=(l*l-x1-x2)%p; return (x3,(l*(x1-x3)-y1)%p)
    def mul(n,P):
        R=None
        while n:
            if n&1: R=add(R,P)
            P=add(P,P); n>>=1
        return R
    P=(c['x0'],c['y0']); ok=mul(r,P) is None
    idx=rng.choice(r-1,size=k,replace=False)
    good=all(mul(int(i)+1,P)==(int(X[i]),int(Y[i])) for i in idx)
    return bool(on),bool(ok),bool(good)

def features(c,X,Y):
    p=c['p']; bits=c['bits']; leg=legendre_table(p)
    F={}
    for m in range(2,17): F[f"x mod {m}"]=X%m
    F["y parity"]=Y&1
    F["leg(x)"]=leg[X].astype(np.int64)+1
    F["leg(y)"]=leg[Y].astype(np.int64)+1
    pb=int(p).bit_length()
    F["x top4"]=X>>(pb-4)
    F["x bot4"]=X&15
    return F
def targets(c,L):
    r=c['r']; n=np.arange(1,L+1,dtype=np.int64); rb=int(r).bit_length()
    T={f"n mod {m}":n%m for m in range(2,17)}
    T["n top4"]=n>>(rb-4); T["n bot4"]=n&15
    return n,T

def ctab(f,t):
    fv=f-f.min(); tv=t-t.min()
    nf=int(fv.max())+1; nt=int(tv.max())+1
    return np.bincount(fv*nt+tv,minlength=nf*nt).reshape(nf,nt)

def run_curve(c,rng):
    X,Y,pre=tabulate(c)
    chk=check_tab(c,X,Y,rng)
    if HALF:
        h=(c['r']-1)//2; X=X[:h]; Y=Y[:h]
    F=features(c,X,Y); n,T=targets(c,len(X))
    rows=[]
    for fn,f in F.items():
        for tn,t in T.items():
            s,df,lp=chi2_table(ctab(f,t))
            rows.append((fn,tn,s,df,lp))
    return chk,rows,len(n)

def binary_ctrl_pvals(N,delta,reps,rng,thr_log):
    """planted control: binary feature F equals (n mod 2) with prob 1/2+delta, independent coin otherwise (unbiased);
       returns detection rate at Bonferroni threshold."""
    det=0; lps=[]
    n=np.arange(1,N+1)
    t=n&1
    for _ in range(reps):
        match=rng.random(N)<(0.5+delta)
        f=np.where(match,t,1-t)
        s,df,lp=chi2_table(ctab(f,t)); lps.append(lp)
        det+= lp<thr_log
    return det/reps, float(np.median(lps))

def mix_ctrl(N,eps,reps,rng,thr_log,m=7):
    """planted mixture: F=n mod m with prob eps, uniform on 0..m-1 otherwise. (eps=0.05 = '5% bias')"""
    det=0; n=np.arange(1,N+1); t=n%m
    for _ in range(reps):
        mix=rng.random(N)<eps
        f=np.where(mix,t,rng.integers(0,m,N))
        s,df,lp=chi2_table(ctab(f,t)); det+= lp<thr_log
    return det/reps

if __name__=="__main__":
    out=[]; rng=np.random.default_rng(1)
    for c in curves:
        t0=time.time()
        chk,rows,N=run_curve(c,rng)
        K=len(rows); thr=math.log(0.05/K)
        lps=np.array([r[4] for r in rows])
        minp=float(np.exp(lps.min())); bonf=min(1.0,minp*K)
        best=rows[int(lps.argmin())]
        # KS of p-values vs uniform (descriptive; tests are dependent)
        ps=np.sort(np.exp(lps)); ks=float(np.max(np.maximum(np.arange(1,K+1)/K-ps, ps-np.arange(0,K)/K)))
        # power analysis
        pw={}
        for d in (0.002,0.004,0.006,0.008,0.010,0.015,0.02,0.05):
            pw[d]=binary_ctrl_pvals(N,d,100,rng,thr)[0]
        dmin=next((d for d in sorted(pw) if pw[d]>=0.8),None)
        mixpw={e:mix_ctrl(N,e,100,rng,thr) for e in (0.005,0.01,0.02,0.05)}
        # analytic min detectable delta for 1-df chi2, alpha'=0.05/K, power .8: lambda = N*(2d)^2 ; solved numerically
        def power(d,reps=1):  # noncentral chi2 1df power via normal shift
            lam=N*(2*d)**2
            # P(|Z+sqrt(lam)|>z) with z from tail at thr
            lo,hi=0,40
            for _ in range(80):
                mid=(lo+hi)/2
                if logsf_chi2(mid*mid,1)>thr: lo=mid
                else: hi=mid
            z=hi; s=math.sqrt(lam)
            return 0.5*(math.erfc((z-s)/math.sqrt(2))+math.erfc((z+s)/math.sqrt(2)))
        lo,hi=0,0.5
        for _ in range(60):
            mid=(lo+hi)/2
            if power(mid)>=0.8: hi=mid
            else: lo=mid
        res=dict(curve=c,N=N,K=K,checks=dict(all_on_curve=chk[0],r_times_P_is_O=chk[1],random1000_match=chk[2]),
                 min_p=minp,bonf_p=bonf,best=[best[0],best[1],float(best[2]),int(best[3]),float(np.exp(best[4]))],
                 n_below_0p05_uncorrected=int((np.exp(lps)<0.05).sum()),ks_stat=ks,
                 planted_binary_detect=pw,planted_mix_detect=mixpw,dmin_empirical=dmin,dmin_analytic=hi,
                 pvals={f"{r[0]}|{r[1]}":float(np.exp(r[4])) for r in rows})
        out.append(res)
        print(c['bits'],c['p'],c['r'],chk,"K",K,"minp %.3g bonf %.3g"%(minp,bonf),best[:2],"KS %.3f"%ks,"dmin emp",dmin,"an %.4f"%hi,"mix",mixpw,"%.0fs"%(time.time()-t0),flush=True)
    json.dump(out,open(OUT,"w"))
