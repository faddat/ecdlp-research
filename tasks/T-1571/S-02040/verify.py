#!/usr/bin/env python3
"""Stdlib verifier T-1571: certify curves, check all k, recompute stats/CIs,
independent Python tame/wild class-walk replay on 24-bit curve."""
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
    assert is_prime(p) and is_prime(r) and (P[1]*P[1]-P[0]**3-b)%p==0
    assert mul(r,P,p) is None and beta!=1 and pow(beta,3,p)==1
    assert (lam*lam+lam+1)%r==0 and mul(lam,P,p)==(beta*P[0]%p,P[1])
curves=json.load(open('curves1566.json'))
_d=json.load(open('data1571_ship.json'))
data=[dict(zip(_d['header'],row)) for row in _d['rows']]
batches=[dict(zip(('bits','ci','bi','Qs','seed'),row)) for row in json.load(open('batches1571_ship.json'))]
ncert=0
for bits in ('40','44'):
    for cv in curves[bits][:5]: certify(cv); ncert+=1
assert len(data)==600 and len(batches)==100
bmap={(b['bits'],b['ci'],b['bi']):b for b in batches}
nsolved_total=0
for row in data:
    assert row['verified']==1 and row['nsolved']==row['m']
    b=bmap[(row['bits'],row['ci'],row['bi'])]
    cv=curves[str(row['bits'])][row['ci']]
    for i,k in enumerate(row['ks']):
        assert mul(k,tuple(cv['P']),cv['p'])==tuple(b['Qs'][i])
        nsolved_total+=1
rng=random.Random(1571)
out={'ok':True,'curves_certified':ncert,'batch_runs':len(data),'targets_solved':nsolved_total}
for bits in (40,44):
    paired={}
    for row in data:
        if row['bits']==bits: paired.setdefault((row['ci'],row['bi']),{})[row['m']]=row
    assert len(paired)==50
    keys=list(paired); by_curve={ci:[k for k in keys if k[0]==ci] for ci in range(5)}
    for m in (1,2,4,8,16,32):
        tot=[v[m]['additions']/math.sqrt(curves[str(bits)][ci]['r']) for (ci,bi),v in paired.items()]
        out[f'b{bits}_m{m}_total']=round(statistics.mean(tot),4)
        out[f'b{bits}_m{m}_per']=round(statistics.mean(tot)/m,4)
        def ratio(samp,m=m):
            return (sum(paired[k][m]['additions'] for k in samp)/m)/sum(paired[k][1]['additions'] for k in samp)
        boots=[]
        for _ in range(3000):
            samp=[]
            for _ in range(5):
                ci=rng.randrange(5); samp+=[rng.choice(by_curve[ci]) for _ in range(10)]
            boots.append(ratio(samp))
        boots.sort()
        out[f'b{bits}_m{m}_ratio']=round(ratio(keys),4)
        out[f'b{bits}_m{m}_ratio_lo']=round(boots[75],4)
        out[f'b{bits}_m{m}_ratio_hi']=round(boots[2924],4)
        out[f'b{bits}_m{m}_dp']=round(statistics.mean([v[m]['dp_stored'] for v in paired.values()]))
# Python replay: tame/wild, m=4, 24-bit curve
cv=json.load(open('curve24_1566.json')); certify(cv)
p,b,r,P,beta,lam=cv['p'],cv['b'],cv['r'],tuple(cv['P']),cv['beta'],cv['lam']
def splitmix(x):
    x=(x+0x9e3779b97f4a7c15)&((1<<64)-1)
    x=((x^(x>>30))*0xbf58476d1ce4e5b9)&((1<<64)-1)
    x=((x^(x>>27))*0x94d049bb133111eb)&((1<<64)-1)
    return x^(x>>31)
ns=[111111,222222,333333,444444]; Qs=[mul(n,P,p) for n in ns]; m=4
jumps=[]
for j in range(256):
    s=splitmix(424242^(0x4a554d50+j*0x100000001b3))
    a=1+splitmix(s)%(r-2); jumps.append((a,mul(a,P,p)))
walkers=[]  # [W,a,v,target,rng]
for i in range(16):
    rngw=splitmix(999+i); a=1+splitmix(rngw)%(r-2)
    if i<8: walkers.append([mul(a,P,p),a,0,-1,rngw])
    else:
        t=(i-8)%m; walkers.append([add(mul(a,P,p),Qs[t],p),a,1,t,rngw])
dp={}; sol={}; adds=0
while len(sol)<m and adds<2000000:
    for w in walkers:
        if len(sol)>=m: break
        if w[3]>=0 and w[3] in sol:
            t=[i for i in range(m) if i not in sol][0]; w[3]=t
            w[4]=splitmix(w[4]+adds); a=1+splitmix(w[4])%(r-2)
            w[0]=add(mul(a,P,p),Qs[t],p); w[1]=a; w[2]=1
        x,y=w[0]; bx=beta*x%p; b2x=beta*bx%p
        e,xc=min([(0,x),(1,bx),(2,b2x)],key=lambda t:t[1])
        neg=y>p-y; yc=p-y if neg else y
        u=[1,lam,lam*lam%r][e]; ac=u*w[1]%r; vc=u*w[2]%r
        if neg: ac,vc=(-ac)%r,(-vc)%r
        if xc&15==0:
            if xc in dp:
                a1,v1,t1=dp[xc]; a2,v2,t2=ac,vc,w[3]
                if t1<0 and t2>=0 and v2: sol[t2]=(a1-a2)*pow(v2,-1,r)%r
                elif t2<0 and t1>=0 and v1: sol[t1]=(a2-a1)*pow(v1,-1,r)%r
                elif t1>=0 and t1==t2 and v1!=v2: sol[t1]=(a1-a2)*pow((v2-v1)%r,-1,r)%r
            else: dp[xc]=(ac,vc,w[3])
        idx=((xc*0x9E3779B97F4A7C15)&((1<<64)-1))>>56
        ja,jp=jumps[idx]
        w[0]=add((xc,yc),jp,p); w[1]=(ac+ja)%r; w[2]=vc; adds+=1
        if w[0] is None:
            w[4]=splitmix(w[4]+adds); a=1+splitmix(w[4])%(r-2)
            w[0]=mul(a,P,p) if w[3]<0 else add(mul(a,P,p),Qs[w[3]],p); w[1]=a; w[2]=0 if w[3]<0 else 1
assert [sol[i] for i in range(m)]==ns
out['py24_all_ok']=True
print(json.dumps(out,indent=1,sort_keys=True))
