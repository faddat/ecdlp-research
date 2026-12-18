#!/usr/bin/env python3
"""Stdlib verifier for T-1627: order-6 class (G6) walk on prime-order j=0 curves, J in {1024, 4096, 16384}, 44/48/52 bits, two escape rules
(1 = random different jump, 2 = index+1). Certifies the 60 curves, checks every recovered k against the planted scalar and [k]P==Q, and recomputes
additions/sqrt(r) per cell and the ratios between J values with cluster-bootstrap (by curve, ratio of sums, paired by instance) 95% CIs."""
import json, zlib, base64, math, random
D=json.loads(zlib.decompress(base64.b64decode(open('data.b64','rb').read())))
H={h:i for i,h in enumerate(D['header'])}; curves=D['curves']; runs=D['runs']; IQ={i[0]:i for i in D['instances']}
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
def add(P,Q,p):
    if P is None: return Q
    if Q is None: return P
    if P[0]==Q[0]:
        if (P[1]+Q[1])%p==0: return None
        m=3*P[0]*P[0]*pow(2*P[1],-1,p)%p
    else: m=(Q[1]-P[1])*pow(Q[0]-P[0],-1,p)%p
    x=(m*m-P[0]-Q[0])%p; return (x,(m*(P[0]-x)-P[1])%p)
def mul(k,P,p):
    R=None
    while k:
        if k&1: R=add(R,P,p)
        P=add(P,P,p); k>>=1
    return R
for c in curves:
    p,b,r,P,be,la=c['p'],c['b'],c['r'],tuple(c['P']),c['beta'],c['lam']
    assert is_prime(p) and is_prime(r) and p%12==7 and p.bit_length()==c['bits'] and (P[1]**2-P[0]**3-b)%p==0 and mul(r,P,p) is None
    assert pow(be,3,p)==1 and be!=1 and (la*la+la+1)%r==0 and mul(la,P,p)==(be*P[0]%p,P[1]) and abs(p+1-r)<=2*math.isqrt(p)+2
assert len(curves)==60 and len(IQ)==600 and len(runs)==3600
seen=set()
for R in runs:
    assert (R[0],R[1],R[2]) not in seen; seen.add((R[0],R[1],R[2]))
    _,ci,qx,qy,kp=IQ[R[2]]; c=curves[ci]
    assert R[H['k']]==kp and mul(kp,tuple(c['P']),c['p'])==(qx,qy)
FIELDS=('adds','escapes','reseeds','dp','lag2')
agg={}
for R in runs:
    ci=IQ[R[2]][1]; bits=curves[ci]['bits']; a=agg.setdefault((R[0],bits,R[1],ci),{'n':0,'sqr':0.0,**{f:0 for f in FIELDS}})
    a['n']+=1; a['sqr']+=math.sqrt(curves[ci]['r'])
    for f in FIELDS: a[f]+=R[H[f]]
def S(e,bits,j,cis,f='adds'):
    return sum(agg[(e,bits,j,c)][f] for c in cis)
def val(e,bits,j,cis): return S(e,bits,j,cis)/sum(agg[(e,bits,j,c)]['sqr'] for c in cis)
rng=random.Random(1627); out={'ok':True,'curves_certified':len(curves),'runs':len(runs),'instances':600}
def ci(v):
    v=sorted(v); return [round(v[int(0.025*len(v))],4),round(v[int(0.975*len(v))],4)]
for e in (1,2):
  for bits in (44,48,52):
    cis=sorted({c for (ee,b,j,c) in agg if ee==e and b==bits}); assert len(cis)==20
    boot=[[rng.choice(cis) for _ in cis] for _ in range(2000)]
    for j in (10,12,14):
        pre='e%d_b%d_J%d_'%(e,bits,2**j)
        out[pre+'n']=sum(agg[(e,bits,j,c)]['n'] for c in cis)
        out[pre+'adds_sqrt_r']=round(val(e,bits,j,cis),4); out[pre+'adds_sqrt_r_ci']=ci([val(e,bits,j,b) for b in boot])
        out[pre+'lag2_1e5']=round(1e5*S(e,bits,j,cis,'lag2')/S(e,bits,j,cis),2)
        out[pre+'dp_per_run']=round(S(e,bits,j,cis,'dp')/out[pre+'n'],1)
        out[pre+'reseeds_per_run']=round(S(e,bits,j,cis,'reseeds')/out[pre+'n'],3)
    for (ja,jb) in ((12,10),(14,10),(14,12)):
        pre='e%d_b%d_ratio_J%d_over_J%d'%(e,bits,2**ja,2**jb)
        out[pre]=round(val(e,bits,ja,cis)/val(e,bits,jb,cis),4); out[pre+'_ci']=ci([val(e,bits,ja,b)/val(e,bits,jb,b) for b in boot])
print(json.dumps(out,sort_keys=True,separators=(',',':')))
