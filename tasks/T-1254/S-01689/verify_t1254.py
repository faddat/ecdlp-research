#!/usr/bin/env python3
"""Stdlib verifier for T-1254: 150 j=0 curves, 50/size, 20 verified class-walk solves each.
Compact records are [d,steps,escapes,seconds,ns_per_step,Qx,Qy]."""
import json, math, statistics as st, sys
def isp(n):
    if n<2:return False
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n%q==0:return n==q
    d=n-1;s=0
    while d%2==0:d//=2;s+=1
    for a in (2,325,9375,28178,450775,9780504,1795265022):
        if a%n==0:continue
        x=pow(a,d,n)
        if x in (1,n-1):continue
        for _ in range(s-1):
            x=x*x%n
            if x==n-1:break
        else:return False
    return True
def add(P,Q,p):
    if P is None:return Q
    if Q is None:return P
    x1,y1=P;x2,y2=Q
    if x1==x2:
        if (y1+y2)%p==0:return None
        l=3*x1*x1*pow(2*y1,-1,p)%p
    else:l=(y2-y1)*pow(x2-x1,-1,p)%p
    x3=(l*l-x1-x2)%p;return x3,(l*(x1-x3)-y1)%p
def mul(k,P,p):
    R=None
    while k:
        if k&1:R=add(R,P,p)
        P=add(P,P,p);k>>=1
    return R
def main():
    D=json.load(open('t1254_results_compact.json'))
    for k in ('24','28','32'):
        cs=D['curves'][k]; assert len(cs)==50
        for c in cs:
            p=c['p'];r=c['r'];P=tuple(c['P']);b=c['b']
            assert isp(p) and isp(r) and p%3==1 and b%p!=0
            assert (P[1]*P[1]-(P[0]**3+b))%p==0 and mul(r,P,p) is None
            assert pow(c['beta'],3,p)==1 and c['beta']!=1
            assert (c['lam']*c['lam']+c['lam']+1)%r==0
            assert mul(c['lam'],P,p)==(c['beta']*P[0]%p,P[1])
            assert len(c['records'])==20
            for rec in c['records']:
                d0,st0,es,sec0,ns0,qx,qy=rec
                assert 0<d0<r and st0>0 and es>=0
                Q=(qx,qy); assert mul(d0,P,p)==Q
                assert (Q[1]*Q[1]-(Q[0]**3+b))%p==0
            stp=[x[1] for x in c['records']]; ns=[x[4] for x in c['records']]; sec=[x[3] for x in c['records']]
            assert abs(c['mean_steps_over_sqrt']-sum(stp)/20/math.sqrt(r))<0.0001
            assert abs(c['mean_ns_per_step']-sum(ns)/20)<0.01
            assert abs(c['mean_seconds']-sum(sec)/20)<1e-6
        s=D['summary'][k]; assert s['n_curves']==50 and s['n_solves']==1000
        per=[c['mean_steps_over_sqrt'] for c in cs]
        assert abs(s['mean_adds_over_sqrt']-st.mean(per))<1e-4
        assert abs(s['min_adds_over_sqrt']-min(per))<1e-4 and abs(s['max_adds_over_sqrt']-max(per))<1e-4
        assert s['ci95_mean_adds_over_sqrt'][0] <= s['mean_adds_over_sqrt'] <= s['ci95_mean_adds_over_sqrt'][1]
    print(json.dumps({'ok':True,'curves':150,'solves':3000,'verified_curves':150,'verified_solves':3000,
      'sizes':[24,28,32],'per_curve':20,'per_size':50,'all_primality_order_checks':True},separators=(',',':')))
    return 0
if __name__=='__main__': sys.exit(main())
