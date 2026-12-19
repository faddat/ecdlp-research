#!/usr/bin/env python3
"""Stdlib verifier for T-1730. Certifies the five 32-bit curves, checks
[k]P=Q for every solved record, and recomputes per-cell cost ratios,
cap-event counts, escapes per trail and cluster-bootstrap CIs (over curves)
from shipped records. Censored cells (global cap 300 sqrt(r)) are reported
with found counts; their means are lower bounds."""
import json, math, random, statistics
def is_prime(n):
    if n<2: return False
    small=[2,3,5,7,11,13,17,19,23,29,31,37,41,43,47]
    for q in small:
        if n%q==0: return n==q
    d=n-1;s=0
    while d%2==0: d//=2;s+=1
    for a in small:
        x=pow(a,d,n)
        if x in (1,n-1): continue
        for _ in range(s-1):
            x=x*x%n
            if x==n-1: break
        else: return False
    return True
def jac_double(A,p):
    X,Y,Z=A
    if Z==0 or Y==0: return (0,1,0)
    YY=Y*Y%p; S=4*X*YY%p; M=3*X*X%p
    return ((M*M-2*S)%p,(M*(S-(M*M-2*S)%p)-8*YY*YY)%p,2*Y*Z%p)
def jac_add_aff(A,x2,y2,p):
    X,Y,Z=A
    if Z==0: return (x2,y2,1)
    Z1Z1=Z*Z%p; U2=x2*Z1Z1%p; S2=y2*Z%p*Z1Z1%p
    H=(U2-X)%p; R=(S2-Y)%p
    if H==0: return jac_double(A,p) if R==0 else (0,1,0)
    HH=H*H%p; HHH=H*HH%p; X1HH=X*HH%p
    X3=(R*R-HHH-2*X1HH)%p
    return (X3,(R*(X1HH-X3)-Y*HHH)%p,Z*H%p)
def mul(k,P,p):
    R=(0,1,0)
    for i in range(k.bit_length()-1,-1,-1):
        R=jac_double(R,p)
        if (k>>i)&1: R=jac_add_aff(R,P[0],P[1],p)
    if R[2]==0: return None
    iz=pow(R[2],-1,p); iz2=iz*iz%p
    return (R[0]*iz2%p,R[1]*iz2%p*iz%p)
curves=json.load(open('curves1736.json'))['32']
_d=json.load(open('data1730_ship.json'))
data=[dict(zip(_d['header'],row)) for row in _d['rows']]
insts={(ci,ti):Q for ci,ti,Q,seed in json.load(open('instances1730_ship.json'))}
for cv in curves:
    p,r,P=cv['p'],cv['r'],tuple(cv['P'])
    assert is_prime(p) and is_prime(r) and p==6*r-1
    assert (P[1]*P[1]-P[0]**3-1)%p==0 and mul(r,P,p) is None
assert len(data)==3200 and len(insts)==200
solved=0
for row in data:
    if row['found']:
        cv=curves[row['ci']]
        assert mul(row['k'],tuple(cv['P']),cv['p'])==tuple(insts[(row['ci'],row['ti'])])
        solved+=1
rng=random.Random(1730)
def cluster_boot(rs,iters=2000):
    by={}
    for r in rs: by.setdefault(r['ci'],[]).append(r)
    cis=list(by); ms=[]
    for _ in range(iters):
        vals=[]
        for _ in cis:
            ci=cis[rng.randrange(len(cis))]
            vals+=[r['additions']/math.sqrt(curves[ci]['r']) for r in by[ci]]
        ms.append(statistics.mean(vals))
    ms.sort(); return [round(ms[int(.025*iters)],3),round(ms[int(.975*iters)],3)]
out={'records':len(data),'solved_verified':solved,'cells':{}}
for J in (4,8,16,32,64,128,256):
    for cap in (0.25,2.0):
        rs=[r for r in data if r['J']==J and r['W']==16 and r['cap']==cap]
        assert len(rs)==200
        ratios=[r['additions']/math.sqrt(curves[r['ci']]['r']) for r in rs]
        trails=sum(r['restarts']+16 for r in rs)
        out['cells'][f'J{J}_cap{cap}']={
            'found':sum(r['found'] for r in rs),
            'mean_ratio':round(statistics.mean(ratios),3),'ci':cluster_boot(rs),
            'median_ratio':round(statistics.median(ratios),3),
            'cap_events_total':sum(r['capped'] for r in rs),
            'escapes_per_trail':round(sum(r['escapes'] for r in rs)/trails,1)}
for W in (4,64):
    rs=[r for r in data if r['J']==8 and r['W']==W and r['cap']==2.0]
    assert len(rs)==200
    ratios=[r['additions']/math.sqrt(curves[r['ci']]['r']) for r in rs]
    trails=sum(r['restarts']+W for r in rs)
    out['cells'][f'J8_W{W}_cap2.0']={
        'found':sum(r['found'] for r in rs),
        'mean_ratio':round(statistics.mean(ratios),3),'ci':cluster_boot(rs),
        'median_ratio':round(statistics.median(ratios),3),
        'cap_events_total':sum(r['capped'] for r in rs),
        'escapes_per_trail':round(sum(r['escapes'] for r in rs)/trails,1)}
print(json.dumps(out,indent=1,sort_keys=True))
