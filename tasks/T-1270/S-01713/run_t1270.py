#!/usr/bin/env python3
"""T-1270: enumerate rho(n)=kappa([r]Q_n-tilde)/kappa([r]P-tilde) for all n."""
import json, math, random, time
from t1270_experiment import affine_add, affine_mul, kappa_given2

def pearson(xs, ys):
    n=len(xs); mx=sum(xs)/n; my=sum(ys)/n
    sx=sum((x-mx)**2 for x in xs); sy=sum((y-my)**2 for y in ys)
    if sx==0 or sy==0: return 0.0
    return sum((x-mx)*(y-my) for x,y in zip(xs,ys))/math.sqrt(sx*sy)

def upper_gamma_q(a,x):
    """Regularized upper incomplete gamma Q(a,x), stdlib only (series+CF)."""
    if x<=0: return 1.0
    if x<a+1:
        ap=a; s=1.0/a; d=s
        for _ in range(100000):
            ap+=1; d*=x/ap; s+=d
            if abs(d)<abs(s)*1e-15: break
        return max(0.0,1.0-s*math.exp(-x+a*math.log(x)-math.lgamma(a)))
    tiny=1e-300; b=x+1-a; c=1/tiny; d=1/b; h=d
    for i in range(1,100000):
        an=-i*(i-a); b+=2; d=an*d+b
        if abs(d)<tiny:d=tiny
        c=b+an/c
        if abs(c)<tiny:c=tiny
        d=1/d; de=d*c; h*=de
        if abs(de-1)<1e-15: break
    return math.exp(-x+a*math.log(x)-math.lgamma(a))*h

def chi2_uniform(counts,N):
    # Pearson chi-square against uniform over all p rho values.
    p=len(counts); e=N/p
    return sum((c-e)**2/e for c in counts), p-1

def binned(counts,B=32):
    p=len(counts); out=[0]*B
    for z,c in enumerate(counts):
        out[min(B-1,z*B//p)]+=c
    return out

def main():
    C=json.load(open('t1270_curves.json'))
    out=[]; t0=time.time()
    for c in C:
        p,a,b,r=c['p'],c['a'],c['b'],c['r']; P=tuple(c['P'])
        kp=kappa_given2(p,a,b,r,*P)
        assert kp is not None and kp%p!=0, (c['id'],kp)
        rhos=[]; Q=P
        # all nonzero n: for n=1, Q=P; advance Q by +P
        for n in range(1,r):
            if n==1: Q=P
            else: Q=affine_add(Q,P,a,p)
            kq=kappa_given2(p,a,b,r,*Q)
            if kq is None: kq=0
            rhos.append(kq*pow(kp,-1,p)%p)
        counts=[0]*p
        for v in rhos: counts[v]+=1
        N=len(rhos)
        tv=0.5*sum(abs(x/N-1/p) for x in counts)
        chi2,df=chi2_uniform(counts,N); pchi=upper_gamma_q(df/2,chi2/2)
        bn=binned(counts,32); eb=N/32; chi2b=sum((x-eb)**2/eb for x in bn); pb=upper_gamma_q(31/2,chi2b/2)
        corr={}
        for m in (2,3,5):
            corr[str(m)]=round(pearson(rhos,[n%m for n in range(1,r)]),5)
        corr_n=round(pearson(rhos,list(range(1,r))),5)
        eqns=[n for n,v in enumerate(rhos,1) if v==n%p]
        equal_n=len(eqns)
        zero_defect=equal_n
        rhozero=sum(1 for v in rhos if v==0)
        rec={'id':c['id'],'kind':c['kind'],'bits':c['bits'],'p':p,'a':a,'b':b,'r':r,'P':list(P),'kappaP':kp,
             'N':N,'TV':round(tv,6),'chi2':round(chi2,3),'df':df,'chi2_p':pchi,
             'chi2_binned32':round(chi2b,3),'chi2_binned32_p':pb,
             'corr_n':corr_n,'corr_nmod':corr,
             'equal_n_count':equal_n,'zero_defect_count':zero_defect,'equal_ns':eqns,'rho_zero_count':rhozero}
        if c['kind']=='anomalous':
            rec['anomalous_exact_recovery']=bool(all(v==n%p for n,v in enumerate(rhos,1)))
            rec['anomalous_all_count']=N
        out.append(rec)
        print(c['id'],c['kind'],'N',N,'tv',round(tv,4),'p',('%.2g'%pchi),'corr',corr,'eqn',equal_n,'zd',zero_defect,'sec',round(time.time()-t0,1),flush=True)
    json.dump({'curves':out,'seconds':round(time.time()-t0,1)},open('t1270_results.json','w'))
    print('saved',len(out),'sec',round(time.time()-t0,1))
if __name__=='__main__': main()
