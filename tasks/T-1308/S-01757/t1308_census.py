#!/usr/bin/env python3
"""T-1308: Frobenius-defect valuation and non-linearity table on the 12 T-1297 j=0 curves."""
import json, math, time
from t1270_experiment import affine_mul, affine_add, hensel_lift, jmul, singular_kappa, kappa_given2

def find_pi(row):
    p=row['p']; t=row['t']; r=row['r']; P=tuple(row['P'])
    q=4*p-t*t; assert q%3==0
    v=math.isqrt(q//3); assert 3*v*v==q and q==3*v*v
    for g in range(2,p):
        z=pow(g,(p-1)//3,p)
        if z!=1: break
    roots=[z,z*z%p]
    for vv in (v,-v):
        if (t+vv)%2: continue
        a=(t+vv)//2; bb=vv
        if 2*a-bb!=t or a*a-a*bb+bb*bb!=p: continue
        for beta in roots:
            psiP=(beta*P[0]%p,P[1])
            piP=affine_add(affine_mul(a%r,P,0,p),affine_mul(bb%r,psiP,0,p),0,p)
            if piP==P: return a,bb,beta,v
    raise RuntimeError(('no pi',p))

def lift_cube_root(beta,p):
    n=p*p
    assert (pow(beta,3,n)-1)%p==0
    tt=((1-pow(beta,3,n))//p)*pow((3*beta*beta)%p,-1,p)%p
    z=(beta+p*tt)%n
    assert pow(z,3,n)==1 and z%p==beta
    return z

def defect_values(row):
    p=row['p']; a0=0; b=row['b']; r=row['r']; P=tuple(row['P']); n=p*p
    A,B,beta,v=find_pi(row); beta2=lift_cube_root(beta,p)
    def neg(Q): X,Y,Z=Q; return (X,(-Y)%n,Z)
    def smul(k,Q): return neg(jmul(-k,Q,a0,n)) if k<0 else jmul(k,Q,a0,n)
    def psi(Q,bb): X,Y,Z=Q; return (bb*X%n,Y,Z)
    def D(Q):
        T=smul(A-1,(Q[0],Q[1],1)); U=jmul(B,psi((Q[0],Q[1],1),beta2),a0,n)
        return singular_kappa(T,U,p,a0)
    out={'p':p,'r':r,'t':row['t'],'b':b,'P':list(P),'A':A,'B':B,'beta':beta,'beta2':beta2,'v':v}
    Ds={}; Ks={}; n_hat={}; ver={}
    for k in range(1,11):
        Q=affine_mul(k,P,a0,p); Qt=hensel_lift(*Q,p,a0,b)
        Ds[k]=D(Qt); kk=kappa_given2(p,a0,b,r,*Q); Ks[k]=0 if kk is None else kk
        assert (Ds[k]*(row['t']-1)-Ks[k])%p==0
        nh=Ds[k]*pow(Ds[1],-1,p)%p if Ds[1]%p else None
        n_hat[k]=nh
        ver[k]=bool(nh is not None and affine_mul(nh%r,P,a0,p)==Q)
    delta2=((Ks[2]-2*Ks[1])%p)*pow(r%p,-1,p)%p
    assert (Ds[2]-2*Ds[1]-(-delta2))%p==0
    out.update({'D1':Ds[1],'D2':Ds[2],'kappa1':Ks[1],'kappa2':Ks[2],
                'D_values_1_to_10':[Ds[k] for k in range(1,11)],
                'kappa_values_1_to_10':[Ks[k] for k in range(1,11)],
                'n_hat_1_to_10':[n_hat[k] for k in range(1,11)],
                'verify_1_to_10':[ver[k] for k in range(1,11)],
                'success_count_1_to_10':sum(ver.values()),
                'D1_unit':Ds[1]%p!=0,
                'D2_minus_2D1':(Ds[2]-2*Ds[1])%p,'kappa1_delta2':delta2,
                'identity_tminus1_D_eq_kappa':True})
    return out

def main():
    R=json.load(open('t1297_results.json'))['prime_order_rows']; t0=time.time()
    out=[defect_values(row) for row in R]
    D={'rows':out,'census_count':len(out),'D1_nonzero_count':sum(x['D1_unit'] for x in out),
       'recovered_2P_count':sum(x['verify_1_to_10'][1] for x in out),
       'recovered_all_n_1_to_10_count':sum(x['success_count_1_to_10'] for x in out),
       'all_D2_nonlinear':all(x['D2_minus_2D1']%x['p']!=0 for x in out),
       'all_identity_tminus1_D_eq_kappa':all(x['identity_tminus1_D_eq_kappa'] for x in out),
       'nontrivial_success_pairs_n2_to_10':[[x['p'],k] for x in out for k in range(2,11) if x['verify_1_to_10'][k-1]],
       'nontrivial_success_count_n2_to_10':sum(x['success_count_1_to_10']-1 for x in out),
       'full_success_curves_1_to_10':sum(x['success_count_1_to_10']==10 for x in out),
       'first_failure_n2_all_curves':all(not x['verify_1_to_10'][1] for x in out),
       'time_s':round(time.time()-t0,2)}
    json.dump(D,open('t1308_results.json','w'),indent=1)
    print(json.dumps({k:v for k,v in D.items() if k!='rows'},indent=1))
    for x in out: print(x['p'],x['t'],'D1',x['D1'],'D2',x['D2'],'success_n1to10',x['success_count_1_to_10'])
if __name__=='__main__': main()
