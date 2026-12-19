#!/usr/bin/env python3
"""Stdlib verifier for T-1643: per-lag cycle rate of the negation-map DP walk vs jump-table size J = 2^6..2^12, 44 bits, DB=10, L=16, random different-jump escape,
two arms: history KEPT after an escape (clr=0) and history CLEARED after an escape (clr=1), same 200 instances and seeds.
Certifies the 10 curves, checks every recovered k against the planted scalar and [k]P==Q, prints raw integer event counts per lag and arm, total additions, rates,
c_k = 2 J^k rate(lag 2k) with cluster-bootstrap (by curve, ratio of sums) 95% CIs, log-log slopes (curve-cluster refit per resample), and the kept/cleared echo ratio."""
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
    i=R[0]; key=(R[H['clr']],R[1],i); assert key not in seen; seen.add(key)
    _,ci,qx,qy,kp=IQ[i]; c=curves[ci]
    assert R[H['k']]==kp and mul(kp,tuple(c['P']),c['a'],c['p'])==(qx,qy)
    assert R[H['db']]==10
assert len(runs)==2800
LAGS=list(range(2,17)); agg={}
for R in runs:
    ci=IQ[R[0]][1]; a=agg.setdefault((R[H['clr']],R[1],ci),{'n':0,'adds':0,'esc':0,'cap':0,'sqr':0.0,**{g:0 for g in LAGS}})
    a['n']+=1; a['adds']+=R[H['adds']]; a['esc']+=R[H['escapes']]; a['cap']+=R[H['capped']]; a['sqr']+=math.sqrt(curves[ci]['r'])
    for g in LAGS: a[g]+=R[H['lag%d'%g]]
def cell(m,j,cis):
    A=sum(agg[(m,j,c)]['adds'] for c in cis); n=sum(agg[(m,j,c)]['n'] for c in cis)
    return A,n,{g:sum(agg[(m,j,c)][g] for c in cis) for g in LAGS}
def ck(m,j,cis,k):
    A,n,ev=cell(m,j,cis); return 2*(2**j)**k*ev[2*k]/A
def fit(m,cis,k):
    xs=[];ys=[]
    for j in Js:
        A,n,ev=cell(m,j,cis)
        if ev[2*k]>=30: xs.append(j*math.log(2)); ys.append(math.log(ev[2*k]/A))
    if len(xs)<3: return None
    mx=sum(xs)/len(xs); my=sum(ys)/len(ys); return sum((x-mx)*(y-my) for x,y in zip(xs,ys))/sum((x-mx)**2 for x in xs)
rng=random.Random(1643); cis=list(range(10)); out={'ok':None,'curves_certified':10,'runs':len(runs)}
def ci(v):
    v=sorted(v); return [round(v[int(0.025*len(v))],4),round(v[int(0.975*len(v))],4)]
boot=[[rng.choice(cis) for _ in cis] for _ in range(2000)]
NAME={0:'kept',1:'cleared'}
for m in (0,1):
    for j in Js:
        A,n,ev=cell(m,j,cis); pre='%s_J%d_'%(NAME[m],2**j)
        out[pre+'additions']=A; out[pre+'runs']=n; out[pre+'escapes']=sum(agg[(m,j,c)]['esc'] for c in cis); out[pre+'capped_trails']=sum(agg[(m,j,c)]['cap'] for c in cis)
        for g in LAGS: out[pre+'ev%d'%g]=ev[g]
        out[pre+'odd_lag_events']=sum(ev[g] for g in LAGS if g%2)
        out[pre+'rate_lag2']=round(ev[2]/A,8)
        for k in range(1,9):
            if ev[2*k]>0 or k<=2:
                out[pre+'c%d'%k]=round(ck(m,j,cis,k),4)
                if ev[2*k]>=30 or k<=2: out[pre+'c%d_ci'%k]=ci([ck(m,j,b,k) for b in boot])
        out[pre+'expected_lag6_if_c3_1']=round(A/(2*(2**j)**3),2); out[pre+'expected_lag8_if_c4_1']=round(A/(2*(2**j)**4),3)
        out[pre+'adds_over_sqrt_r']=round(A/sum(agg[(m,j,c)]['sqr'] for c in cis),4)
    for k in (1,2,3,4):
        s=fit(m,cis,k)
        if s is not None:
            bs=[fit(m,b,k) for b in boot]; bs=[x for x in bs if x is not None]
            out['%s_slope_k%d'%(NAME[m],k)]=round(s,4); out['%s_slope_k%d_ci'%(NAME[m],k)]=ci(bs)
# echo ratio: cleared / kept rate per lag 2k at each J (bootstrap by curve)
for j in Js:
    for k in (1,2,3,4):
        def rr(b):
            Ak,_,ek=cell(0,j,b); Ac,_,ec=cell(1,j,b)
            return None if ek[2*k]==0 or ec[2*k]==0 else (ec[2*k]/Ac)/(ek[2*k]/Ak)
        v=rr(cis)
        if v is None: continue
        bs=[x for x in (rr(b) for b in boot) if x is not None]
        Ak,_,ek=cell(0,j,cis); Ac,_,ec=cell(1,j,cis)
        if ek[2*k]>=30 and ec[2*k]>=30:
            out['echo_J%d_lag%d_cleared_over_kept'%(2**j,2*k)]=round(v,4); out['echo_J%d_lag%d_ci'%(2**j,2*k)]=ci(bs)
out['ok']=bool(len(runs)==2800 and len(seen)==2800 and len(curves)==10)
print(json.dumps(out,sort_keys=True,separators=(',',':')))
