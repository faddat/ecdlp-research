#!/usr/bin/env python3
"""T-1299 stdlib verifier for the negative R24.3 outcome and its exact bounds."""
import json, math
import t1297_census as C

def main():
    D=json.load(open('t1297_results.json'))
    rows=D['prime_order_rows']
    assert len(rows)==12 and D['t_eq_1_anomalous_count']==0
    assert all(x['t']!=1 for x in rows)
    assert D['kappa_below_20']==0 and D['kappa_below_30']==0
    assert all(x['kappa']>=30 for x in rows)
    # Recompute the extended exception scan k45..64 (same c grid, p<2^64).
    ext=json.load(open('t1299_extended.json'))
    prime_p=elig=primeord=0; anomalies=0; small=0; rows2=[]; cond=[]
    for k in range(45,65):
        for c in range(1,64,2):
            p=(1<<k)-c
            if not C.is_prime(p): continue
            prime_p+=1
            if p%3!=1: continue
            elig+=1
            t0,v0,tr,orders=C.six_candidate_orders(p)
            for t,N in zip(tr,orders):
                if C.is_prime(N):
                    primeord+=1
                    is_anom=(t==1); anomalies+=int(is_anom)
                    kappa30=False
                    for d in range(1,30):
                        if pow(p%N,d,N)==1: kappa30=True
                    small+=int(kappa30)
                    rows2.append({'k':k,'c':c,'p':p,'t':t,'r':N,
                        'kappa_lt_30': (next((d for d in range(1,30) if pow(p%N,d,N)==1), None))})
    e=ext['extended_scan_k45_64']
    assert (prime_p,elig,primeord)==(e.get('prime_p'),e.get('eligible_p'),e.get('prime_order'))==(30,22,3)
    assert anomalies==e.get('anomalous',0)==0 and small==e.get('kappa_below_30',0)==0
    assert ext['extended_prime_order_rows']==rows2
    # Trace-1 integer equation check through k=120, no primality needed.
    for k in range(45,121):
        for c in range(1,64,2):
            q=4*((1<<k)-c)-1
            if q%3==0:
                v=math.isqrt(q//3)
                assert v*v!=q//3
    assert ext['trace1_integer_condition_k45_120_hits']==[]
    print(json.dumps({'ok':True,'no_positive_instance':True,'r241_range':{'k_min':20,'k_max':44,'c_odd_max':63},
      'r241_candidates':800,'r241_eligible_p':36,'r241_prime_order_classes':12,
      'r241_anomalous':0,'r241_kappa_below_20':0,'r241_kappa_below_30':0,
      'extended_k_min':45,'extended_k_max':64,'extended_prime_order':3,'extended_anomalous':0,'extended_kappa_below_30':0,
      'trace1_no_integer_solution_through_k':120,'first_not_excluded_anomaly_k':121,
      'first_not_excluded_kappa_lt_30_k':65,'seeded_rng':False},separators=(',',':')))

if __name__=='__main__': main()
