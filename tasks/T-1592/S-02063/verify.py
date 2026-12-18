#!/usr/bin/env python3
"""Stdlib verifier for T-1592. Certifies curves, checks [k]P=Q for all 600
instances, recomputes paired stats + cluster-bootstrap CIs (additions ratios
and cycle rates) from shipped per-instance records, and replays an
independent Python G6 class walk under both table types on a 24-bit curve."""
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
_d=json.load(open('data1592_ship.json'))
data=[dict(zip(_d['header'],row)) for row in _d['rows']]
insts=[dict(zip(('bits','ci','ti','Q','seed'),row)) for row in json.load(open('instances1592_ship.json'))]
ncert=0
for bits in ('40','44','48'):
    assert len(curves[bits])==10
    for cv in curves[bits]: certify(cv); ncert+=1
# check every k
kmap={}
for row in data: kmap[(row['bits'],row['ci'],row['ti'])]=row['k']
assert len(kmap)==600 and len(data)==1200
assert all(row['verified']==1 for row in data)
for inst in insts:
    cv=curves[str(inst['bits'])][inst['ci']]
    k=kmap[(inst['bits'],inst['ci'],inst['ti'])]
    assert mul(k,tuple(cv['P']),cv['p'])==tuple(inst['Q'])
names=['independent','closed']; rng=random.Random(1566); out={'ok':True,'curves_certified':ncert,'solves':len(data),'instances':600}
for bits in (40,44,48):
    paired={}
    for row in data:
        if row['bits']==bits: paired.setdefault((row['ci'],row['ti']),{})[row['rule']]=row
    assert len(paired)==200
    for rule in range(2):
        vals=[v[rule]['additions']/math.sqrt(curves[str(bits)][ci]['r']) for (ci,ti),v in paired.items()]
        cyc=[v[rule]['cycles']/v[rule]['additions']*1e5 for v in paired.values()]
        forced=[v[rule]['forced']/v[rule]['post_dp'] for v in paired.values()]
        out[f'b{bits}_{names[rule]}_adds']=round(statistics.mean(vals),4)
        out[f'b{bits}_{names[rule]}_cycles1e5']=round(statistics.mean(cyc),2)
        out[f'b{bits}_{names[rule]}_cyc2']=round(statistics.mean([v[rule]['cyc2']/v[rule]['additions']*1e5 for v in paired.values()]),2)
    keys=list(paired)
    by_curve={ci:[k for k in keys if k[0]==ci] for ci in range(10)}
    for rule in (1,):
        point=sum(paired[k][rule]['additions'] for k in keys)/sum(paired[k][0]['additions'] for k in keys)
        boots=[]
        for _ in range(3000):
            samp=[]
            for _ in range(10):
                ci=rng.randrange(10); samp+=[rng.choice(by_curve[ci]) for _ in range(20)]
            boots.append(sum(paired[k][rule]['additions'] for k in samp)/sum(paired[k][0]['additions'] for k in samp))
        boots.sort()
        out[f'b{bits}_{names[rule]}_ratio_independent']=round(point,4)
        out[f'b{bits}_{names[rule]}_ratio_lo']=round(boots[75],4)
        out[f'b{bits}_{names[rule]}_ratio_hi']=round(boots[2924],4)
    # cluster-bootstrap CIs for cycle rates (mean per-instance rate), all rules
    for rule in range(2):
        cyc={k:paired[k][rule]['cycles']/paired[k][rule]['additions']*1e5 for k in keys}
        boots=[]
        for _ in range(3000):
            samp=[]
            for _ in range(10):
                ci=rng.randrange(10); samp+=[rng.choice(by_curve[ci]) for _ in range(20)]
            boots.append(statistics.mean([cyc[k] for k in samp]))
        boots.sort()
        out[f'b{bits}_{names[rule]}_cycles_lo']=round(boots[75],2)
        out[f'b{bits}_{names[rule]}_cycles_hi']=round(boots[2924],2)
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
    nbase=64 if rule==1 else 192
    for j in range(nbase):
        s=splitmix(seed^(0x4a554d50+j*0x100000001b3))
        a=1+splitmix(s)%(r-2); bb=1+splitmix(s^0xabcdef)%(r-2)
        jumps.append((a,bb,add(mul(a,P,p),mul(bb,Q,p),p)))
    if rule==1:
        base=list(jumps)
        for a,bb,jp in base: jumps.append((lam*a%r,lam*bb%r,(beta*jp[0]%p,jp[1])))
        for a,bb,jp in base: jumps.append((lam*lam%r*a%r,lam*lam%r*bb%r,(beta*beta%p*jp[0]%p,jp[1])))
    assert len(jumps)==192
    rngw=splitmix(seed^0x57414c4b); hist=[]; dp={}
    a=1+splitmix(rngw)%(r-2); bb=1+splitmix(rngw^0x1234)%(r-2)
    W=add(mul(a,P,p),mul(bb,Q,p),p); adds=0; since=0
    while adds<400000:
        x,y=W
        bx=beta*x%p; b2x=beta*bx%p; xc=x; v=1
        if bx<xc: xc=bx; v=lam
        if b2x<xc: xc=b2x; v=lam*lam%r
        neg=(y>p-y); yc=p-y if neg else y
        ac,bc=v*a%r,v*bb%r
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
        idx=(((xc*0x9E3779B97F4A7C15)&((1<<64)-1))*192)>>64
        if cyc: idx=(idx+1)%192
        ja,jb,jp=jumps[idx]
        W=add((xc,yc),jp,p); a=(ac+ja)%r; bb=(bc+jb)%r; adds+=1; since+=1
        if since>30000:
            rngw=splitmix(rngw+adds); a=1+splitmix(rngw)%(r-2); bb=1+splitmix(rngw^0x77)%(r-2)
            W=add(mul(a,P,p),mul(bb,Q,p),p); since=0; hist=[]
        if W is None:
            rngw=splitmix(rngw); a=1+splitmix(rngw)%(r-2); bb=1+splitmix(rngw^0x99)%(r-2)
            W=add(mul(a,P,p),mul(bb,Q,p),p)
    raise AssertionError('replay did not solve')
for rule in range(2):
    k,adds=replay(rule,987654321,1234567)
    assert k==1234567
out['py24_all_ok']=True
print(json.dumps(out,indent=1,sort_keys=True))
