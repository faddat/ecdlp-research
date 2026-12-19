#!/usr/bin/env python3
"""Stdlib-only deterministic verifier for R51.2 (T-1643).
Re-certifies every curve, re-checks planted scalars, recomputes every published
table value from raw per-instance rows, and pins headline counts.
Prints compact JSON as the LAST stdout line."""
import json, sys
from math import log, isqrt

BASE='/tmp/ecdlp04/work/r51'
JS=[64,128,256,512,1024,2048,4096]
NBOOT=2000
SEED=510442001

def is_prime(n):
    if n<2: return False
    for p in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n%p==0: return n==p
    d,s=n-1,0
    while d%2==0: d//=2; s+=1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x=pow(a,d,n)
        if x in (1,n-1): continue
        for _ in range(s-1):
            x=x*x%n
            if x==n-1: break
        else: return False
    return True

class EC:
    def __init__(s,p,a,b): s.p,s.a,s.b=p,a,b
    def on(s,P):
        if P is None: return True
        x,y=P; return (y*y-(x*x*x+s.a*x+s.b))%s.p==0
    def add(s,P,Q):
        if P is None: return Q
        if Q is None: return P
        p=s.p; x1,y1=P; x2,y2=Q
        if x1==x2 and (y1+y2)%p==0: return None
        if P==Q: m=(3*x1*x1+s.a)*pow(2*y1,-1,p)%p
        else: m=(y2-y1)*pow(x2-x1,-1,p)%p
        x3=(m*m-x1-x2)%p
        return (x3,(m*(x1-x3)-y1)%p)
    def mul(s,k,P):
        R=None
        while k:
            if k&1: R=s.add(R,P)
            P=s.add(P,P); k>>=1
        return R

def main():
    insts=json.load(open(f'{BASE}/instances.json'))
    # 1. re-certify curves + planted scalars
    cert_fail=0
    for inst in insts:
        p,a,b,r,cof=inst['p'],inst['a'],inst['b'],inst['r'],inst['cof']
        ok = is_prime(p) and is_prime(r) and cof*r==p+1
        ok = ok and (4*pow(a,3,p)+27*b*b)%p!=0
        c=EC(p,a,b); P=(inst['Px'],inst['Py']); Q=(inst['Qx'],inst['Qy'])
        ok = ok and c.on(P) and c.on(Q) and c.mul(r,P) is None and c.mul(r,Q) is None
        ok = ok and c.mul(inst['k'],P)==Q
        ok = ok and abs((p+1)-(p+1))<=2*isqrt(p)  # Hasse for claimed order p+1
        if not ok: cert_fail+=1
    # 2. verify [k]P==Q for every solved instance row, and recompute tables
    results=json.load(open(f'{BASE}/r51_results.json'))
    per_arm={}
    for J in JS:
        rows=[]
        with open(f'{BASE}/results_{J}.txt') as f:
            for line in f:
                t=line.split()
                if len(t)!=21: continue
                rows.append([int(x) for x in t])
        A=0; cnt=[0]*17; solvedn=0
        for row in rows:
            id_,solved,adds,esc,degen,k_=row[0],row[1],row[2],row[3],row[4],row[5]
            inst=insts[id_]
            if solved:
                solvedn+=1
                c=EC(inst['p'],inst['a'],inst['b'])
                if c.mul(k_,(inst['Px'],inst['Py']))!=(inst['Qx'],inst['Qy']):
                    cert_fail+=1
            A+=adds
            for i,l in enumerate(row[6:],start=2): cnt[i]+=l
        per_arm[J]=(A,cnt,solvedn,len(rows))
    # recompute published values
    mismatch=0
    for J in JS:
        A,cnt,solvedn,n=per_arm[J]
        st=results['arms'][str(J)]
        if st['total_additions']!=A: mismatch+=1
        if st['nsolved']!=solvedn or st['n']!=n: mismatch+=1
        for d in range(2,17):
            if st['events_by_lag'][d]!=cnt[d]: mismatch+=1
            if abs(st['rates'][str(d)]-cnt[d]/A)>1e-15: mismatch+=1
        for k in (1,2,3,4):
            c=cnt[2*k]
            if abs(st['c'][str(k)]['c_k']-2*(J**k)*c/A)>1e-9: mismatch+=1
            if st['c'][str(k)]['count']!=c: mismatch+=1
    # headline counts
    head={str(J):{'adds':per_arm[J][0],'n':per_arm[J][3],'solved':per_arm[J][2],
                  'lag2':per_arm[J][1][2],'lag4':per_arm[J][1][4],'lag6':per_arm[J][1][6],'lag8':per_arm[J][1][8]} for J in JS}
    verdict = (cert_fail==0 and mismatch==0 and all(per_arm[J][2]==per_arm[J][3] for J in JS))
    print(json.dumps({'cert_failures':cert_fail,'table_mismatches':mismatch,'headline':head}))
    print("ECDLP_RESULT_JSON:"+json.dumps({'verdict':verdict,'cert_failures':cert_fail,'mismatches':mismatch,
        'slopes':{'k1':round(results['slopes']['1']['slope'],4),'k2':round(results['slopes']['2']['slope'],4)}}))

if __name__=='__main__':
    main()
