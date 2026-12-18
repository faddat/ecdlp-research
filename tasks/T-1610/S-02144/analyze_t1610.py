#!/usr/bin/env python3
"""Stdlib verifier/analyzer for T-1610 (trail-outcome accounting, J=256, lag 2-4 window).
Reads data.b64 (zlib+base64 JSON: curves, instances, per-run records). Certifies all curves, checks [k]P==Q for every
run, checks the class partition, and recomputes class fractions / additions per DP / cycle rates with
cluster-bootstrap (by curve, ratio of sums) 95% CIs for plain vs negation under two escape rules."""
import json, zlib, base64, math, random
D=json.loads(zlib.decompress(base64.b64decode(open('data.b64','rb').read())))
H={h:i for i,h in enumerate(D['header'])}
curves=D['curves']; insts=D['instances']; runs=D['runs']
def is_prime(n):
    if n<2: return False
    sm=[2,3,5,7,11,13,17,19,23,29,31,37,41,43,47]
    for q in sm:
        if n%q==0: return n==q
    d=n-1;s=0
    while d%2==0: d//=2;s+=1
    for a in sm:
        x=pow(a,d,n)
        if x in (1,n-1): continue
        for _ in range(s-1):
            x=x*x%n
            if x==n-1: break
        else: return False
    return True
def add(P,Q,a,p):
    if P is None: return Q
    if Q is None: return P
    if P[0]==Q[0]:
        if (P[1]+Q[1])%p==0: return None
        l=(3*P[0]*P[0]+a)*pow(2*P[1],-1,p)%p
    else: l=(Q[1]-P[1])*pow(Q[0]-P[0],-1,p)%p
    x=(l*l-P[0]-Q[0])%p; return (x,(l*(P[0]-x)-P[1])%p)
def mul(k,P,a,p):
    R=None
    while k:
        if k&1: R=add(R,P,a,p)
        P=add(P,P,a,p); k>>=1
    return R
for c in curves:
    p,a,b,r,P=c['p'],c['a'],c['b'],c['r'],tuple(c['P'])
    assert is_prime(p) and is_prime(r) and p.bit_length()==c['bits'] and (P[1]**2-P[0]**3-a*P[0]-b)%p==0
    assert (4*a**3+27*b*b)%p!=0 and mul(r,P,a,p) is None
    assert abs(p+1-r)<=2*math.isqrt(p)+2
IQ={i:(ci,(qx,qy)) for i,ci,qx,qy in insts}
assert len(insts)==600 and len(runs)==2400
seen=set()
for R in runs:
    e,rule,idx,k=R[0],R[1],R[2],R[3]
    assert (e,rule,idx) not in seen; seen.add((e,rule,idx))
    ci,Q=IQ[idx]; c=curves[ci]
    assert k>0 and mul(k,tuple(c['P']),c['a'],c['p'])==tuple(Q)
    assert R[H['cls0']]+R[H['cls1']]+R[H['cls2']]+R[H['cls3']]==R[H['adds']]
    assert R[H['dp0']]+R[H['dp1']]==R[H['dp']]
FIELDS=('adds','cls0','cls1','cls2','cls3','dp0','dp1','dp','useless','post_useless','escapes','lag2','lag3','lag4','capped_events')
agg={}
for R in runs:
    ci=IQ[R[2]][0]; key=(R[0],curves[ci]['bits'],R[1],ci)
    a=agg.setdefault(key,{f:0 for f in FIELDS}); a['n']=a.get('n',0)+1; a['sqr']=a.get('sqr',0.0)+math.sqrt(curves[ci]['r'])
    for f in FIELDS: a[f]+=R[H[f]]
def stats(e,bits,rule,cis):
    a={f:sum(agg[(e,bits,rule,c)][f] for c in cis) for f in FIELDS}
    n=sum(agg[(e,bits,rule,c)]['n'] for c in cis); sq=sum(agg[(e,bits,rule,c)]['sqr'] for c in cis)
    A=a['adds']
    return dict(adds_sqrt_r=A/sq, frac=[a['cls%d'%i]/A for i in range(4)],
        post_useless=a['post_useless']/A, per_dp_clean=a['cls0']/a['dp0'] if a['dp0'] else 0.0,
        per_dp_escape=a['cls1']/a['dp1'] if a['dp1'] else 0.0, per_dp_all=A/a['dp'],
        cyc_1e5=1e5*a['escapes']/A, lag2_1e5=1e5*a['lag2']/A, useless_run=a['useless']/n,
        dp_escape_frac=a['dp1']/a['dp'], dp_run=a['dp']/n, capped_events=a['capped_events']/n)
rng=random.Random(1610); out={'ok':True,'curves_certified':len(curves),'runs':len(runs),'instances':len(insts)}
def ci(v):
    v=sorted(v); return [round(v[int(0.025*len(v))],4),round(v[int(0.975*len(v))],4)]
for e in (0,1):
  for bits in (40,44,48):
    cis=sorted({c for (ee,b,r_,c) in agg if ee==e and b==bits})
    assert len(cis)==10
    base={rule:stats(e,bits,rule,cis) for rule in (0,1)}
    boots={0:[],1:[]}; ratio=[]
    for _ in range(2000):
        s=[rng.choice(cis) for _ in cis]
        b0,b1=stats(e,bits,0,s),stats(e,bits,1,s); boots[0].append(b0); boots[1].append(b1)
        ratio.append(b1['adds_sqrt_r']/b0['adds_sqrt_r'])
    for rule,name in ((0,'plain'),(1,'neg')):
        pre='e%d_b%d_%s_'%(e,bits,name); st=base[rule]
        for key in ('adds_sqrt_r','post_useless','per_dp_clean','per_dp_escape','per_dp_all','cyc_1e5','lag2_1e5','useless_run','dp_escape_frac','capped_events','dp_run'):
            out[pre+key]=round(st[key],4)
            out[pre+key+'_ci']=ci([x[key] for x in boots[rule]])
        for i in range(4):
            out[pre+'frac%d'%i]=round(st['frac'][i],4); out[pre+'frac%d_ci'%i]=ci([x['frac'][i] for x in boots[rule]])
    out['e%d_b%d_ratio_neg_plain'%(e,bits)]=round(base[1]['adds_sqrt_r']/base[0]['adds_sqrt_r'],4)
    out['e%d_b%d_ratio_ci'%(e,bits)]=ci(ratio)
print(json.dumps(out,sort_keys=True,separators=(',',':')))
