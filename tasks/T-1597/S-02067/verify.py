#!/usr/bin/env python3
"""Stdlib verifier for T-1597. Certifies curves, checks [k]P=Q for all 400
instances, recomputes paired stats + cluster-bootstrap CIs (additions ratios
versus baseline DB and cycle rates) from shipped per-instance records, and
replays an independent Python negation walk on a 24-bit curve."""
import json, math, random, statistics, sys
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
def add(P,Q,p):
    if P is None: return Q
    if Q is None: return P
    x1,y1=P;x2,y2=Q
    if x1==x2 and (y1+y2)%p==0: return None
    lam=((3*x1*x1)*pow(2*y1,-1,p) if P==Q else (y2-y1)*pow(x2-x1,-1,p))%p
    x3=(lam*lam-x1-x2)%p; return (x3,(lam*(x1-x3)-y1)%p)
def mul(k,P,p):
    R=None
    while k:
        if k&1: R=add(R,P,p)
        P=add(P,P,p);k>>=1
    return R
def certify(cv):
    p,b,r,P,beta,lam=cv['p'],cv['b'],cv['r'],tuple(cv['P']),cv['beta'],cv['lam']
    assert is_prime(p) and is_prime(r)
    assert (P[1]*P[1]-P[0]**3-b)%p==0
    assert mul(r,P,p) is None
    assert beta!=1 and pow(beta,3,p)==1
    assert (lam*lam+lam+1)%r==0
    assert mul(lam,P,p)==(beta*P[0]%p,P[1])
curves=json.load(open('curves1566.json'))
_d=json.load(open('data1597_ship.json'))
data=[dict(zip(_d['header'],row)) for row in _d['rows']]
insts=[dict(zip(('bits','ci','ti','Q','seed'),row)) for row in json.load(open('instances1597_ship.json'))]
ncert=0
for bits in ('44','48'):
    assert len(curves[bits])==10
    for cv in curves[bits]: certify(cv); ncert+=1
kmap={}
for row in data: kmap[(row['bits'],row['ci'],row['ti'])]=row['k']
assert len(kmap)==400 and len(data)==2000
assert all(row['verified']==1 for row in data)
for inst in insts:
    cv=curves[str(inst['bits'])][inst['ci']]
    k=kmap[(inst['bits'],inst['ci'],inst['ti'])]
    assert mul(k,tuple(cv['P']),cv['p'])==tuple(inst['Q'])
DBS={44:[6,8,10,12,14],48:[8,10,12,14,16]}
BASE={44:10,48:12}
rng=random.Random(1597); out={'ok':True,'curves_certified':ncert,'solves':len(data),'instances':400}
for bits in (44,48):
    paired={}
    for row in data:
        if row['bits']==bits: paired.setdefault((row['ci'],row['ti']),{})[row['rule']]=row
    assert len(paired)==200 and all(len(v)==5 for v in paired.values())
    keys=list(paired); by_curve={ci:[k for k in keys if k[0]==ci] for ci in range(10)}
    for db in DBS[bits]:
        vals=[v[db]['additions']/math.sqrt(curves[str(bits)][ci]['r']) for (ci,ti),v in paired.items()]
        out[f'b{bits}_db{db}_adds']=round(statistics.mean(vals),4)
        out[f'b{bits}_db{db}_cycles1e5']=round(statistics.mean([v[db]['cycles']/v[db]['additions']*1e5 for v in paired.values()]),2)
        out[f'b{bits}_db{db}_cyc2']=round(statistics.mean([v[db]['cyc2']/v[db]['additions']*1e5 for v in paired.values()]),2)
        out[f'b{bits}_db{db}_dp']=round(statistics.mean([v[db]['dp_count'] for v in paired.values()]),1)
        out[f'b{bits}_db{db}_useless']=round(statistics.mean([v[db]['useless'] for v in paired.values()]),2)
        out[f'b{bits}_db{db}_capped']=sum(v[db]['capped'] for v in paired.values())
        if db!=BASE[bits]:
            point=sum(paired[k][db]['additions'] for k in keys)/sum(paired[k][BASE[bits]]['additions'] for k in keys)
            boots=[]
            for _ in range(3000):
                samp=[]
                for _ in range(10):
                    ci=rng.randrange(10); samp+=[rng.choice(by_curve[ci]) for _ in range(20)]
                boots.append(sum(paired[k][db]['additions'] for k in samp)/sum(paired[k][BASE[bits]]['additions'] for k in samp))
            boots.sort()
            out[f'b{bits}_db{db}_ratio_base']=round(point,4)
            out[f'b{bits}_db{db}_ratio_lo']=round(boots[75],4)
            out[f'b{bits}_db{db}_ratio_hi']=round(boots[2924],4)
        cyc={k:paired[k][db]['cycles']/paired[k][db]['additions']*1e5 for k in keys}
        boots=[]
        for _ in range(3000):
            samp=[]
            for _ in range(10):
                ci=rng.randrange(10); samp+=[rng.choice(by_curve[ci]) for _ in range(20)]
            boots.append(statistics.mean([cyc[k] for k in samp]))
        boots.sort()
        out[f'b{bits}_db{db}_cycles_lo']=round(boots[75],2)
        out[f'b{bits}_db{db}_cycles_hi']=round(boots[2924],2)
# independent Python class-walk replay, 24-bit curve, all rules
cv=json.load(open('curve24_1566.json')); certify(cv)
p,b,r,P,beta,lam=cv['p'],cv['b'],cv['r'],tuple(cv['P']),cv['beta'],cv['lam']
def splitmix(x):
    x=(x+0x9e3779b97f4a7c15)&((1<<64)-1)
    x=((x^(x>>30))*0xbf58476d1ce4e5b9)&((1<<64)-1)
    x=((x^(x>>27))*0x94d049bb133111eb)&((1<<64)-1)
    return x^(x>>31)
def replay(rule,seed,n):
    Q=mul(n,P,p)
    jumps=[]
    for j in range(256):
        s=splitmix(seed^(0x4a554d50+j*0x100000001b3))
        a=1+splitmix(s)%(r-2); bb=1+splitmix(s^0xabcdef)%(r-2)
        jumps.append((a,bb,add(mul(a,P,p),mul(bb,Q,p),p)))
    rngw=splitmix(seed^0x57414c4b); hist=[]; dp={}
    a=1+splitmix(rngw)%(r-2); bb=1+splitmix(rngw^0x1234)%(r-2)
    W=add(mul(a,P,p),mul(bb,Q,p),p); adds=0; since=0
    while adds<400000:
        x,y=W; xc=x
        neg=(y>p-y); yc=p-y if neg else y
        ac,bc=a,bb
        if neg: ac,bc=(-ac)%r,(-bc)%r
        cyc=xc in hist[-4:-1] if len(hist)>=2 else False
        hist.append(xc)
        if xc&15==0:
            if xc in dp and dp[xc]!=(ac,bc):
                a1,b1=dp[xc]
                if (bc-b1)%r:
                    k=(a1-ac)*pow((bc-b1)%r,-1,r)%r
                    assert mul(k,P,p)==Q
                    return k,adds
            dp.setdefault(xc,(ac,bc))
        idx=(xc&255) if rule==1 else ((xc>>((p.bit_length()-1)-7))&255) if rule==2 else ((xc*0x9E3779B97F4A7C15)&((1<<64)-1))>>56
        if cyc: idx=(idx+1)&255
        ja,jb,jp=jumps[idx]
        W=add((xc,yc),jp,p); a=(ac+ja)%r; bb=(bc+jb)%r; adds+=1; since+=1
        if since>30000:
            rngw=splitmix(rngw+adds); a=1+splitmix(rngw)%(r-2); bb=1+splitmix(rngw^0x77)%(r-2)
            W=add(mul(a,P,p),mul(bb,Q,p),p); since=0; hist=[]
        if W is None:
            rngw=splitmix(rngw); a=1+splitmix(rngw)%(r-2); bb=1+splitmix(rngw^0x99)%(r-2)
            W=add(mul(a,P,p),mul(bb,Q,p),p)
    raise AssertionError('replay did not solve')
for seed,n in [(987654321,1234567),(192837465,7654321)]:
    k,adds=replay(0,seed,n)
    assert k==n
out['py24_all_ok']=True
print(json.dumps(out,indent=1,sort_keys=True))
