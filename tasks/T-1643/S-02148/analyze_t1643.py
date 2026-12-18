#!/usr/bin/env python3
"""Stdlib verifier for T-1643: per-lag cycle rate of the negation-map DP walk vs jump-table size J = 2^6..2^12, 44 bits, DB=10, L=16.
Certifies the 10 curves, checks every recovered k against the planted scalar and [k]P==Q, prints raw integer event counts per lag,
total additions, rates, c_k = 2 J^k rate(lag 2k) with cluster-bootstrap (by curve, ratio of sums) 95% CIs, and log-log slopes."""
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
    assert is_prime(p) and is_prime(r) and p.bit_length()==44 and (P[1]**2-P[0]**3-a*P[0]-b)%p==0
    assert (4*a**3+27*b*b)%p!=0 and abs(p+1-r)<=2*math.isqrt(p)+2 and mul(r,P,a,p) is None
assert len(curves)==10 and len(D['instances'])==200
Js=sorted({R[H['njl']] for R in runs}); assert Js==[6,7,8,9,10,11,12]
seen=set()
for R in runs:
    i=R[0]; assert (R[1],i) not in seen; seen.add((R[1],i))
    _,ci,qx,qy,kp=IQ[i]; c=curves[ci]
    assert R[H['k']]==kp and mul(kp,tuple(c['P']),c['a'],c['p'])==(qx,qy)
    assert R[H['db']]==10
assert len(runs)==1400
LAGS=list(range(2,17)); agg={}
for R in runs:
    ci=IQ[R[0]][1]; a=agg.setdefault((R[1],ci),{'n':0,'adds':0,'sqr':0.0,**{g:0 for g in LAGS}})
    a['n']+=1; a['adds']+=R[H['adds']]
    for g in LAGS: a[g]+=R[H['lag%d'%g]]
def cell(j,cis):
    A=sum(agg[(j,c)]['adds'] for c in cis); n=sum(agg[(j,c)]['n'] for c in cis)
    return A,n,{g:sum(agg[(j,c)][g] for c in cis) for g in LAGS}
def ck(j,cis,k):
    A,n,ev=cell(j,cis); return 2*(2**j)**k*ev[2*k]/A
def fit(cis,k):
    xs=[];ys=[]
    for j in Js:
        A,n,ev=cell(j,cis)
        if ev[2*k]>=30: xs.append(j*math.log(2)); ys.append(math.log(ev[2*k]/A))
    if len(xs)<3: return None
    mx=sum(xs)/len(xs); my=sum(ys)/len(ys); return sum((x-mx)*(y-my) for x,y in zip(xs,ys))/sum((x-mx)**2 for x in xs)
rng=random.Random(1643); cis=list(range(10)); out={'ok':True,'curves_certified':10,'runs':len(runs)}
def ci(v):
    v=sorted(v); return [round(v[int(0.025*len(v))],4),round(v[int(0.975*len(v))],4)]
boot=[[rng.choice(cis) for _ in cis] for _ in range(2000)]
for j in Js:
    A,n,ev=cell(j,cis); pre='J%d_'%(2**j)
    out[pre+'additions']=A; out[pre+'runs']=n
    for g in LAGS: out[pre+'ev%d'%g]=ev[g]
    out[pre+'rate_lag2']=round(ev[2]/A,8)
    for k in range(1,9):
        if ev[2*k]>0 or k<=2:
            out[pre+'c%d'%k]=round(ck(j,cis,k),4)
            if ev[2*k]>=30 or k<=2:
                out[pre+'c%d_ci'%k]=ci([ck(j,b,k) for b in boot])
    out[pre+'expected_lag6_if_c3_1']=round(A/(2*(2**j)**3),2)
    out[pre+'adds_over_sqrt_r']=round(A/sum(math.sqrt(curves[c]['r'])*agg[(j,c)]['n'] for c in cis),4)
for k in (1,2,3,4):
    s=fit(cis,k)
    if s is not None:
        out['slope_k%d'%k]=round(s,4); out['slope_k%d_ci'%k]=ci([fit(b,k) for b in boot if fit(b,k) is not None])
print(json.dumps(out,sort_keys=True,separators=(',',':')))
