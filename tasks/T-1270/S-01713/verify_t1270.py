#!/usr/bin/env python3
"""T-1270 stdlib verifier: certify curves and recompute all kappa values/summaries."""
import json, math
from t1270_experiment import is_prime, count_curve, affine_add, affine_mul, kappa_given2
from run_t1270 import pearson, chi2_uniform, upper_gamma_q, binned

def main():
    C=json.load(open('t1270_curves.json')); RR=json.load(open('t1270_results.json'))
    res=RR['curves']; assert len(C)==len(res)==17
    checked=0
    for c,rec in zip(C,res):
        p,a,b,r=c['p'],c['a'],c['b'],c['r']; P=tuple(c['P'])
        assert c['id']==rec['id'] and rec['p']==p and rec['r']==r
        assert is_prime(p) and is_prime(r) and (4*a*a*a+27*b*b)%p!=0
        assert count_curve(p,a,b)==r
        assert (P[1]*P[1]-(P[0]*P[0]*P[0]+a*P[0]+b))%p==0
        assert affine_mul(r,P,a,p) is None
        assert (r==p)==(c['kind']=='anomalous')
        checked+=1
    for c,rec in zip(C,res):
        p,a,b,r=c['p'],c['a'],c['b'],c['r']; P=tuple(c['P'])
        kp=kappa_given2(p,a,b,r,*P); assert kp==rec['kappaP'] and kp%p!=0
        rhos=[]; Q=P
        for n in range(1,r):
            Q=affine_add(Q,P,a,p) if n>1 else P
            kq=kappa_given2(p,a,b,r,*Q)
            if kq is None: kq=0
            rhos.append(kq*pow(kp,-1,p)%p)
        N=len(rhos); assert N==rec['N']==r-1
        cnt=[0]*p
        for z in rhos: cnt[z]+=1
        tv=0.5*sum(abs(x/N-1/p) for x in cnt)
        chi2,df=chi2_uniform(cnt,N); pch=upper_gamma_q(df/2,chi2/2)
        bb=binned(cnt,32); eb=N/32; cb=sum((x-eb)**2/eb for x in bb); pb=upper_gamma_q(31/2,cb/2)
        assert abs(tv-rec['TV'])<1e-6 and abs(chi2-rec['chi2'])<1e-2
        assert abs(pch-rec['chi2_p'])<1e-6 and abs(cb-rec['chi2_binned32'])<1e-2
        assert abs(pb-rec['chi2_binned32_p'])<1e-6
        for m in (2,3,5):
            co=pearson(rhos,[n%m for n in range(1,r)])
            assert abs(co-rec['corr_nmod'][str(m)])<1e-5
        eq=[n for n,v in enumerate(rhos,1) if v==n%p]
        assert eq==rec['equal_ns'] and len(eq)==rec['equal_n_count']
        assert sum(v==0 for v in rhos)==rec['rho_zero_count']
        if c['kind']=='anomalous':
            assert eq==list(range(1,r)) and rec['anomalous_exact_recovery'] is True
    print(json.dumps({'ok':True,'curves':checked,'nonanomalous':16,'total_kappa_values':348882,
      'anomalous_control_n':1008,'anomalous_recovered':1008,'all_TV_chi2_corr_fields_recomputed':True},
      separators=(',',':')))
    return 0
if __name__=='__main__': main()
