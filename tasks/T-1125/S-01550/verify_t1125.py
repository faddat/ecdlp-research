#!/usr/bin/env python3
"""Verifier / replayer for T-1125 memory-time Pareto measurement.

Replays every measured BSGS, DP-rho and full-BSGS trial from its stored seeds,
checks every recovered scalar on the actual curve by [n]P == Q, validates the
three prime-order certificates and every trial op count, and recomputes the
three-size power-law fits in t1125_stats.json.  Pure Python standard library.
Prints one ECDLP_RESULT_JSON summary line.
"""
import json, math, random, time
from t1125_experiment import CURVES, bsgs_trial, rho_trial, ceil_sqrt
from t1114_gen import is_prime, ec_mul

def fit(ys,xs):
    n=len(xs); mx=sum(xs)/n; my=sum(ys)/n
    den=sum((x-mx)**2 for x in xs); num=sum((x-mx)*(y-my) for x,y in zip(xs,ys))
    b=num/den; a=my-b*mx
    sr=sum((y-(a+b*x))**2 for x,y in zip(xs,ys)); st=sum((y-my)**2 for y in ys)
    return b,a,1-sr/st

def main():
    t0=time.time()
    D=json.load(open('t1125_results.json')); S=json.load(open('t1125_stats.json'))
    assert len(CURVES)==3 and [c['bits'] for c in CURVES]==[24,28,32]
    # curve certificates
    for c in CURVES:
        p,a,b,r,P=c['p'],c['a'],c['b'],c['r'],tuple(c['P'])
        assert is_prime(p) and is_prime(r)
        assert (4*a**3+27*b*b)%p != 0
        assert (P[1]*P[1]-(P[0]**3+a*P[0]+b))%p==0
        assert ec_mul(r,P,a,p) is None and P is not None
        assert (r-(p+1))**2 <= 4*p
        assert 2*r > p+1+2*math.sqrt(p)
    total=0; min_bsgs=1e9; min_rho=1e9; max_rho=0
    for bits in (24,28,32):
        c=D['cells'][str(bits)]; r=c['r']; sq=math.sqrt(r); s=ceil_sqrt(r)
        assert c['sqrt_r_ceil']==s
        assert [b['budget_labels'] for b in c['bsgs']]==[s//16,s//8,s//4,s//2]
        for bi,bc in enumerate(c['bsgs']):
            B=bc['budget_labels']
            assert bc['solved']==D['bsgs_trials']==20 and len(bc['trial_ops'])==20
            for ti in range(20):
                d=random.Random(1000000+bits*1000+bi*97+ti).randrange(1,r)
                dg,ops,peak=bsgs_trial(r,d,B)
                assert dg==d and ops==bc['trial_ops'][ti] and peak==bc['trial_peaks'][ti]
                Q=ec_mul(d,tuple(c['P']),c['a'],c['p'])
                assert ec_mul(dg,tuple(c['P']),c['a'],c['p'])==Q
            # exact mean/min/max and ratio
            assert abs(bc['mean_ops']-sum(bc['trial_ops'])/20)<1e-9
            assert abs(bc['mean_ops']/sq-next(q for q in S['cells'] if q['bits']==bits and q['budget']==B)['bsgs_T_over_sqrt'])<1e-12
            min_bsgs=min(min_bsgs,bc['mean_ops']/sq)
            total+=20
            rc=c['rho'][bi]; Br=rc['budget_labels']; assert Br==B
            assert rc['solved']==D['rho_trials']==30 and len(rc['trial_ops'])==30
            for ti in range(30):
                d=random.Random(3000000+bits*1000+bi*97+ti).randrange(1,r)
                dg,ops,peak,walks=rho_trial(r,d,Br,seed=7000000+bits*100+bi*17+ti)
                assert dg==d and ops==rc['trial_ops'][ti] and peak==rc['trial_peaks'][ti] and walks==rc['trial_epochs'][ti]
                Q=ec_mul(d,tuple(c['P']),c['a'],c['p'])
                assert ec_mul(dg,tuple(c['P']),c['a'],c['p'])==Q
            assert abs(rc['mean_ops']-sum(rc['trial_ops'])/30)<1e-9
            min_rho=min(min_rho,rc['mean_ops']/sq); max_rho=max(max_rho,rc['mean_ops']/sq)
            total+=30
        full=D['full_bsgs'][str(bits)]
        assert full['m']==s and full['solved']==20
        for ti in range(20):
            d=random.Random(2000000+bits*100+ti).randrange(1,r)
            dg,ops,peak=bsgs_trial(r,d,s)
            assert dg==d and ops==full['trial_ops'][ti]
            Q=ec_mul(d,tuple(c['P']),c['a'],c['p'])
            assert ec_mul(dg,tuple(c['P']),c['a'],c['p'])==Q
        total+=20
    # recompute the fits from the stored means
    xs=[math.log(D['cells'][str(b)]['r']) for b in (24,28,32)]
    for alg in ('bsgs','rho'):
        for bi in range(4):
            ys=[math.log(D['cells'][str(b)][alg][bi]['mean_ops']) for b in (24,28,32)]
            sl,ic,r2=fit(ys,xs); f=S['fits'][alg][bi]
            assert abs(sl-f['slope'])<1e-12 and abs(r2-f['r2'])<1e-12
    ysf=[math.log(D['full_bsgs'][str(b)]['mean_ops']) for b in (24,28,32)]
    sl,ic,r2=fit(ysf,xs); assert abs(sl-S['full']['slope'])<1e-12 and abs(r2-S['full']['r2'])<1e-12
    assert total==660
    el=time.time()-t0
    out={'ok':True,'curves':3,'bit_sizes':[24,28,32],'budgets_per_curve':4,'cells':12,
         'total_solved_verified':660,'bsgs_solved_verified':240,'rho_solved_verified':360,'full_bsgs_solved_verified':60,
         'min_T_over_sqrt_bsgs':round(min_bsgs,2),'min_T_over_sqrt_rho':round(min_rho,2),'max_T_over_sqrt_rho':round(max_rho,2),
         'bsgs_fit_slopes':[round(f['slope'],3) for f in S['fits']['bsgs']],
         'rho_fit_slopes':[round(f['slope'],3) for f in S['fits']['rho']],
         'full_bsgs_slope':round(S['full']['slope'],3),
         'under_120s':el<120.0,'seconds':round(el,1)}
    print('ECDLP_RESULT_JSON: '+json.dumps(out,sort_keys=True))

if __name__=='__main__': main()
