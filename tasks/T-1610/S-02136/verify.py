#!/usr/bin/env python3
"""Stdlib verifier for T-1610 (trail-outcome accounting, J=256).
Certifies the 30 j=0 curves, checks [k]P=Q for all 600 instances, checks the
trail-class partition sums to additions on every one of 1200 records, and
recomputes pooled class fractions / additions-per-DP / additions ratios with
cluster-bootstrap (by curve) 95% CIs from shipped per-instance records."""
import json, math, random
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
curves=json.load(open('curves1566.json'))
_d=json.load(open('data1610_ship.json'))
data=[dict(zip(_d['header'],row)) for row in _d['rows']]
insts=[dict(zip(('bits','ci','ti','Q','seed'),row)) for row in json.load(open('instances1610_ship.json'))]
ncert=0
for bits in ('40','44','48'):
    assert len(curves[bits])==10
    for cv in curves[bits]:
        p,b,r,P,beta,lam=cv['p'],cv['b'],cv['r'],tuple(cv['P']),cv['beta'],cv['lam']
        assert is_prime(p) and is_prime(r)
        assert (P[1]*P[1]-P[0]**3-b)%p==0 and mul(r,P,p) is None
        assert beta!=1 and pow(beta,3,p)==1 and (lam*lam+lam+1)%r==0
        assert mul(lam,P,p)==(beta*P[0]%p,P[1])
        ncert+=1
assert len(data)==1200 and len(insts)==600
kmap={}
for row in data:
    assert row['verified']==1 and row['found']==1
    assert row['cls0']+row['cls1']+row['cls2']+row['cls3']==row['additions'], row
    assert row['dp0']+row['dp1']==row['dp_count']
    kmap[(row['bits'],row['ci'],row['ti'])]=row['k']
assert len(kmap)==600
for inst in insts:
    cv=curves[str(inst['bits'])][inst['ci']]
    assert mul(kmap[(inst['bits'],inst['ci'],inst['ti'])],tuple(cv['P']),cv['p'])==tuple(inst['Q'])
# per (bits,rule,curve) aggregates for cluster bootstrap
FIELDS=('additions','cls0','cls1','cls2','cls3','dp0','dp1','dp_count','post_coll','useless','cycles','escapes')
agg={}
for row in data:
    key=(row['bits'],row['rule'],row['ci'])
    a=agg.setdefault(key,{f:0 for f in FIELDS}); a['n']=a.get('n',0)+1
    for f in FIELDS: a[f]+=row[f]
def stats(bits,rule,cis):
    a={f:sum(agg[(bits,rule,ci)][f] for ci in cis) for f in FIELDS}
    n=sum(agg[(bits,rule,ci)]['n'] for ci in cis)
    rbar=sum(curves[str(bits)][ci]['r'] for ci in cis)/len(cis)
    return dict(
        adds_sqrt_r=(a['additions']/n)/math.sqrt(rbar),
        frac=[a['cls%d'%i]/a['additions'] for i in range(4)],
        per_dp_clean=a['cls0']/a['dp0'] if a['dp0'] else 0.0,
        per_dp_escape=a['cls1']/a['dp1'] if a['dp1'] else 0.0,
        per_dp_all=a['additions']/a['dp_count'],
        post_coll_frac=a['post_coll']/a['additions'],
        useless_per_run=a['useless']/n,
        cycles_per_1e5=1e5*a['cycles']/a['additions'])
rng=random.Random(1610); out={'ok':True,'curves_certified':ncert,'solves':len(data),'instances':600}
for bits in (40,44,48):
    cis=list(range(10))
    base={rule:stats(bits,rule,cis) for rule in (0,1)}
    boots={rule:[] for rule in (0,1)}; ratio=[]
    for _ in range(2000):
        samp=[rng.choice(cis) for _ in cis]
        s0,s1=stats(bits,0,samp),stats(bits,1,samp)
        boots[0].append(s0);boots[1].append(s1)
        ratio.append(s1['adds_sqrt_r']/s0['adds_sqrt_r'])
    def ci(vals):
        vals=sorted(vals);return [round(vals[int(0.025*len(vals))],4),round(vals[int(0.975*len(vals))],4)]
    for rule,name in ((0,'plain'),(1,'neg')):
        b=base[rule];pre='b%d_%s_'%(bits,name)
        out[pre+'adds_sqrt_r']=round(b['adds_sqrt_r'],4)
        out[pre+'adds_sqrt_r_ci']=ci([x['adds_sqrt_r'] for x in boots[rule]])
        for i in range(4):
            out[pre+'frac%d'%i]=round(b['frac'][i],4)
            out[pre+'frac%d_ci'%i]=ci([x['frac'][i] for x in boots[rule]])
        out[pre+'per_dp_clean']=round(b['per_dp_clean'],1)
        out[pre+'per_dp_escape']=round(b['per_dp_escape'],1)
        out[pre+'per_dp_escape_ci']=ci([x['per_dp_escape'] for x in boots[rule]])
        out[pre+'per_dp_all']=round(b['per_dp_all'],1)
        out[pre+'post_coll_frac']=round(b['post_coll_frac'],4)
        out[pre+'useless_per_run']=round(b['useless_per_run'],2)
        out[pre+'cycles_per_1e5']=round(b['cycles_per_1e5'],1)
    out['b%d_ratio_neg_plain'%bits]=round(base[1]['adds_sqrt_r']/base[0]['adds_sqrt_r'],4)
    out['b%d_ratio_ci'%bits]=ci(ratio)
print(json.dumps(out,indent=1,sort_keys=True))
