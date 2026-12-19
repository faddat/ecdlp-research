#!/usr/bin/env python3
"""Stdlib verifier for T-1721: intrinsic lag-4 constant of the negation walk with three detector arms on the SAME 240 instances and seeds, 44 bits, DB = 10, L = 16, W = 16, J = 64..512:
 arm 0 kept history, arm 1 history cleared at every escape, arm 2 detection suspended for g steps after an escape (a lag-g match is ignored when the g steps between the two points include the escape-modified step).
Recertifies the 30 curves, re-checks every recovered scalar ([k]P == Q and against the planted scalar), recomputes counts, c_k = 2 J^k rate(lag 2k), the suspend/cleared lag-4 ratio (curve-cluster bootstrap),
and the verdict between c_2 = 1/2 and c_2 = (J-1)/(2J) on the suspend arm."""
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
assert len(curves)==30 and len(IQ)==240
Js=[64,128,256,512]; ARMS=[0,1,2]; NAME={0:'kept',1:'cleared',2:'suspend'}
seen=set()
for R in runs:
    key=(R[H['arm']],R[H['J']],R[H['idx']]); assert key not in seen; seen.add(key)
    _,ci,qx,qy,kp=IQ[R[H['idx']]]; c=curves[ci]
    assert R[H['k']]==kp and mul(kp,tuple(c['P']),c['a'],c['p'])==(qx,qy) and R[H['db']]==10
assert len(runs)==2880
LAGS=list(range(2,17)); agg={}
for R in runs:
    ci=IQ[R[H['idx']]][1]; a=agg.setdefault((R[H['arm']],R[H['J']],ci),{'n':0,'adds':0,'esc':0,'cap':0,'sqr':0.0,**{('l',g):0 for g in LAGS},**{('s',g):0 for g in LAGS}})
    a['n']+=1; a['adds']+=R[H['adds']]; a['esc']+=R[H['escapes']]; a['cap']+=R[H['capped']]; a['sqr']+=math.sqrt(curves[ci]['r'])
    for g in LAGS: a[('l',g)]+=R[H['lag%d'%g]]; a[('s',g)]+=R[H['sup%d'%g]]
def S(arm,J,w,f): return sum(m*agg[(arm,J,c)][f] for c,m in enumerate(w))
FULL=[1]*30
rng=random.Random(1721); BW=[]
for _ in range(2000):
    m=[0]*30
    for _ in range(30): m[rng.randrange(30)]+=1
    BW.append(m)
def qi(v,f=4): v=sorted(v); return [round(v[int(0.025*len(v))],f),round(v[int(0.975*len(v))],f)]
def sd(v): m=sum(v)/len(v); return (sum((x-m)**2 for x in v)/(len(v)-1))**0.5
def ck(arm,J,w,k): return 2*J**k*S(arm,J,w,('l',2*k))/S(arm,J,w,'adds')
out={'ok':None,'curves_certified':30,'runs':len(runs)}
for arm in ARMS:
    for J in Js:
        pre='%s_J%d_'%(NAME[arm],J); adds=S(arm,J,FULL,'adds')
        out[pre+'solves']=sum(agg[(arm,J,c)]['n'] for c in range(30)); out[pre+'additions']=adds; out[pre+'escapes']=S(arm,J,FULL,'esc'); out[pre+'capped_trails']=S(arm,J,FULL,'cap')
        for g in LAGS: out[pre+'ev%d'%g]=S(arm,J,FULL,('l',g))
        out[pre+'odd_lag_events']=sum(S(arm,J,FULL,('l',g)) for g in LAGS if g%2)
        if arm==2:
            for g in (2,4,6): out[pre+'suppressed_matches_lag%d'%g]=S(arm,J,FULL,('s',g))
        for k in (1,2,3):
            if S(arm,J,FULL,('l',2*k))>=30:
                out[pre+'c%d'%k]=round(ck(arm,J,FULL,k),4); out[pre+'c%d_ci'%k]=qi([ck(arm,J,w,k) for w in BW])
# straddling suppression: suspend / cleared lag-4 rate ratio vs 1 + 2/J ; also kept / suspend (echo share)
for J in Js:
    def rr(a,b,lag):
        def f(w): return (S(a,J,w,('l',lag))/S(a,J,w,'adds'))/(S(b,J,w,('l',lag))/S(b,J,w,'adds'))
        return f
    for lag in (2,4,6):
        if S(2,J,FULL,('l',lag))<30 or S(1,J,FULL,('l',lag))<30: continue
        f=rr(2,1,lag); out['susp_over_cleared_J%d_lag%d'%(J,lag)]=round(f(FULL),4); out['susp_over_cleared_J%d_lag%d_ci'%(J,lag)]=qi([f(w) for w in BW])
    out['susp_over_cleared_J%d_pred_1_plus_2_over_J'%J]=round(1+2/J,4)
    f=rr(0,2,4); out['kept_over_susp_J%d_lag4'%J]=round(f(FULL),4); out['kept_over_susp_J%d_lag4_ci'%J]=qi([f(w) for w in BW])
# verdict on the suspend arm
chi_h=chi_e=0.0; df=0
for J in Js:
    pre='suspend_J%d_'%J
    if pre+'c2' not in out: continue
    bs=[ck(2,J,w,2) for w in BW]; s=sd(bs); c=out[pre+'c2']
    p_half=0.5; p_exact=(J-1)/(2*J)
    out[pre+'c2_sd']=round(s,5); out[pre+'z_vs_1/2']=round((c-p_half)/s,2); out[pre+'z_vs_(J-1)/(2J)']=round((c-p_exact)/s,2); out[pre+'pred_exact']=round(p_exact,4)
    chi_h+=((c-p_half)/s)**2; chi_e+=((c-p_exact)/s)**2; df+=1
out['suspend_chi2_c2_eq_1/2']=round(chi_h,2); out['suspend_chi2_c2_eq_(J-1)/(2J)']=round(chi_e,2); out['suspend_chi2_df']=df
out['ok']=bool(len(runs)==2880 and len(seen)==2880)
print(json.dumps(out,sort_keys=True,separators=(',',':')))
