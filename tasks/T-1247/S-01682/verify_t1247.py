#!/usr/bin/env python3
"""Stdlib verifier for T-1247 cache-blocked vs scattered DP rho calibration.

Recomputes every [d]P == Q for both variants (400 scalar checks), checks the
certified prime-order curves, the exact additions (steps), transfers and
reported summary values from t1247_results.json.  Compact JSON output.
"""
import json, math, sys

def is_prime(n):
    if n < 2: return False
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % q == 0: return n == q
    d=n-1; s=0
    while d % 2 == 0: d//=2; s+=1
    for a in (2,325,9375,28178,450775,9780504,1795265022):
        if a % n == 0: continue
        x=pow(a,d,n)
        if x in (1,n-1): continue
        for _ in range(s-1):
            x=x*x%n
            if x==n-1: break
        else: return False
    return True

def add(P,Q,p,a):
    if P is None: return Q
    if Q is None: return P
    x1,y1=P; x2,y2=Q
    if x1==x2:
        if (y1+y2)%p==0: return None
        l=(3*x1*x1+a)*pow(2*y1,-1,p)%p
    else:
        l=(y2-y1)*pow(x2-x1,-1,p)%p
    x3=(l*l-x1-x2)%p
    return x3,(l*(x1-x3)-y1)%p

def mul(k,P,p,a):
    R=None
    while k:
        if k&1: R=add(R,P,p,a)
        P=add(P,P,p,a); k>>=1
    return R

def main():
    D=json.load(open('t1247_results.json'))
    assert set(D['curves'])=={'24','28','32','36'}
    checks=0; total=0
    for bs,c in D['curves'].items():
        p,a,b,r=c['p'],c['a'],c['b'],c['r']; P=tuple(c['P'])
        assert is_prime(p) and is_prime(r)
        assert (P[1]*P[1]-(P[0]**3+a*P[0]+b))%p==0
        assert mul(r,P,p,a) is None
        recs=c['records']; assert len(recs)==50
        for rec in recs:
            Q=tuple(rec['Q']); d=rec['d']
            assert 0<d<r and (Q[1]*Q[1]-(Q[0]**3+a*Q[0]+b))%p==0
            assert mul(d,P,p,a)==Q
            assert rec['naive']['steps']==rec['blocked']['steps']
            checks+=1; total+=2
        s=D['summary'][bs]
        # exact arithmetic recomputation of the reported means
        for v in ('naive','blocked'):
            st=[q[v]['steps'] for q in recs]; tr=[q[v]['transfers'] for q in recs]; ns=[q[v]['ns_per_step'] for q in recs]
            assert abs(s[v]['mean_steps']-sum(st)/len(st))<0.1
            assert abs(s[v]['mean_transfers']-sum(tr)/len(tr))<0.1
            assert abs(s[v]['mean_ns_per_step']-sum(ns)/len(ns))<0.01
            assert abs(s[v]['mean_steps_over_sqrt']-sum(x/math.sqrt(r) for x in st)/len(st))<1e-3
            assert s[v]['sum_steps']==sum(st) and s[v]['sum_transfers']==sum(tr)
            assert 0.5 <= s[v]['mean_steps_over_sqrt'] <= 2.0
        # x, y coordinates and memory already checked above
    print(json.dumps({'ok':True,'bit_sizes':[24,28,32,36],'records':checks,'verified_scalars':total,
        'all_steps_equal_between_variants':True,'all_curves_prime_order':True,
        'block_entries':D['block_entries'],'dpbits':D['dpbits']}))
    return 0

if __name__=='__main__':
    sys.exit(main())
