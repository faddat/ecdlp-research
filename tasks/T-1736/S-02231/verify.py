#!/usr/bin/env python3
"""Stdlib verifier for T-1736. Certifies curves, checks [k]P=Q for all 5400
solves, recomputes per-cell additions ratios, false-collision rates,
negation-collision fractions and paired bootstrap CIs from shipped records."""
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
    X3=(M*M-2*S)%p; Y3=(M*(S-X3)-8*YY*YY)%p; Z3=2*Y*Z%p
    return (X3,Y3,Z3)
def jac_add_aff(A,x2,y2,p):
    X,Y,Z=A
    if Z==0: return (x2,y2,1)
    Z1Z1=Z*Z%p; U2=x2*Z1Z1%p; S2=y2*Z%p*Z1Z1%p
    H=(U2-X)%p; R=(S2-Y)%p
    if H==0:
        return jac_double(A,p) if R==0 else (0,1,0)
    HH=H*H%p; HHH=H*HH%p; X1HH=X*HH%p
    X3=(R*R-HHH-2*X1HH)%p; Y3=(R*(X1HH-X3)-Y*HHH)%p; Z3=Z*H%p
    return (X3,Y3,Z3)
def mul(k,P,p):
    R=(0,1,0)
    for i in range(k.bit_length()-1,-1,-1):
        R=jac_double(R,p)
        if (k>>i)&1: R=jac_add_aff(R,P[0],P[1],p)
    if R[2]==0: return None
    iz=pow(R[2],-1,p); iz2=iz*iz%p
    return (R[0]*iz2%p, R[1]*iz2%p*iz%p)
curves=json.load(open('curves1736.json'))
_d=json.load(open('data1736_ship.json'))
data=[dict(zip(_d['header'],row)) for row in _d['rows']]
insts={(b,ci,ti):Q for b,ci,ti,Q,seed in json.load(open('instances1736_ship.json'))}
ncert=0
for bits in ('24','28','32'):
    assert len(curves[bits])==5
    for cv in curves[bits]:
        p,r,P=cv['p'],cv['r'],tuple(cv['P'])
        assert is_prime(p) and is_prime(r) and p==6*r-1
        assert (P[1]*P[1]-P[0]**3-1)%p==0
        assert mul(r,P,p) is None
        ncert+=1
assert len(data)==5400 and len(insts)==600
for row in data:
    pass  # found/verified implied by [k]P=Q check below
    cv=curves[str(row['bits'])][row['ci']]
    Q=tuple(insts[(row['bits'],row['ci'],row['ti'])])
    assert mul(row['k'],tuple(cv['P']),cv['p'])==Q
rng=random.Random(1736)
def boot(vals,iters=2000):
    n=len(vals); ms=[]
    for _ in range(iters):
        ms.append(sum(vals[rng.randrange(n)] for _ in range(n))/n)
    ms.sort(); return [round(ms[int(.025*iters)],4),round(ms[int(.975*iters)],4)]
out={'curves_certified':ncert,'solves':len(data),'cells':{}}
for bits in (24,28,32):
    for db in (4,6,8):
        cell={}
        for arm in range(3):
            rs=[r for r in data if r['bits']==bits and r['db']==db and r['arm']==arm]
            assert len(rs)==200
            ratios=[r['additions']/math.sqrt(math.pi*curves[str(bits)][r['ci']]['r']/2) for r in rs]
            cell[str(arm)]={'mean_ratio':round(statistics.mean(ratios),4),
                'mean_false':round(statistics.mean([r['false_coll'] for r in rs]),3),
                'total_false':sum(r['false_coll'] for r in rs),
                'neg_frac':round(statistics.mean([r['neg_coll'] for r in rs]),3),
                'mean_dp_stored':round(statistics.mean([r['dp_stored'] for r in rs]),1)}
        A={(r['ci'],r['ti']):r['additions'] for r in data if r['bits']==bits and r['db']==db and r['arm']==0}
        for arm in (1,2):
            pairs=[r['additions']/A[(r['ci'],r['ti'])] for r in data if r['bits']==bits and r['db']==db and r['arm']==arm]
            cell[f'paired_{arm}_vs_0']={'mean':round(statistics.mean(pairs),4),'ci':boot(pairs)}
        out['cells'][f'{bits}b_db{db}']=cell
print(json.dumps(out,indent=1,sort_keys=True))
