#!/usr/bin/env python3
"""T-1297 stdlib verifier: rebuild the finite census, check all 12 curve certificates."""
import json, math
import t1297_census as C

def main():
    D=json.load(open('t1297_results.json'))
    # Recompute finite range and counts.
    allp=0; elig=0; twistprime=0
    for k in range(C.KMIN,C.KMAX+1):
        for c in range(1,C.CMAX+1,2):
            p=(1<<k)-c
            if C.is_prime(p): allp+=1
            if p%3==1 and C.is_prime(p):
                elig+=1
                t0,v0,tr,orders=C.six_candidate_orders(p)
                twistprime += sum(1 for N in orders if C.is_prime(N))
    assert D['candidate_p_count']==800 and allp==69 and elig==36
    assert D['all_prime_p_count']==69 and D['eligible_prime_p_count']==36
    assert D['twist_orders_checked']==216 and twistprime==12
    rows=D['prime_order_rows']; assert len(rows)==12
    assert len({r['p'] for r in rows})==12
    seen=[]
    for w in rows:
        k,c,p=w['k'],w['c'],w['p']; t,r=w['t'],w['r']; b=w['b']; P=tuple(w['P'])
        assert p==(1<<k)-c and C.is_prime(p) and p%3==1
        assert C.is_prime(r) and p+1-r==t
        t0,v0=w['t0'],w['v0']; assert t0*t0+3*v0*v0==4*p
        assert (t0==abs(t0)) and v0>0
        _,_,tr,orders=C.six_candidate_orders(p)
        assert t in tr and r in orders and r==p+1-t
        assert b!=0 and (P[1]*P[1]-(P[0]**3+b))%p==0
        assert P[1]!=0 and C.ec_mul(r,P,p) is None
        # r prime divides #E, and #E <= p+1+2sqrt(p) < 2r; hence #E=r exactly
        assert r*2 > p+1+2*math.isqrt(p)+2
        # embedding degree kappa = ord_r(p)
        assert math.gcd(p,r)==1
        assert C.order_of(p%r,r)==w['kappa']
        assert pow(p,w['kappa'],r)==1
        fac=w['r_minus_1_factors']; prod=1
        for q,e in fac.items():
            assert C.is_prime(int(q)); prod*=int(q)**e
            if w['kappa']%int(q)==0:
                assert pow(p,w['kappa']//int(q),r)!=1
        assert prod==r-1
        seen.append(w)
    # aggregate consistency
    assert D['t_eq_1_anomalous_count']==sum(1 for x in seen if x['t']==1)==0
    assert D['min_abs_t']==min(abs(x['t']) for x in seen)==373
    assert D['abs_t_le_500']==sum(1 for x in seen if abs(x['t'])<=500)==2
    assert D['abs_t_le_1000']==sum(1 for x in seen if abs(x['t'])<=1000)==2
    assert D['abs_t_le_5000']==sum(1 for x in seen if abs(x['t'])<=5000)==7
    assert D['kappa_below_20']==0 and D['kappa_below_30']==0
    assert D['min_kappa']==min(x['kappa'] for x in seen)==149595
    print(json.dumps({'ok':True,'candidate_p':800,'prime_p':69,'eligible_p':36,
      'twist_orders':216,'prime_order_classes':12,'distinct_p_with_prime_order':12,
      't_eq_1':0,'min_abs_t':373,'kappa_below_20':0,'kappa_below_30':0,
      'min_kappa':149595,'all_curves_rP_equals_O':True,'all_kappa_recomputed':True},separators=(',',':')))

if __name__=='__main__': main()
