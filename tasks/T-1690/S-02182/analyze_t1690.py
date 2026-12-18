#!/usr/bin/env python3
"""Stdlib verifier for T-1690: plain (A=1), negation (A=2) and order-6 class (A=6) DP walks on the SAME 30 certified 44-bit j=0 curves and the SAME 240 planted
targets at matched x = 2^DB/(A*J), DB = 10, two escape rules (random different jump = esc 1, index+1 = esc 2). Certifies the curves, checks every recovered scalar
against the planted scalar and [k]P == Q, and recomputes additions/sqrt(r), cost/sqrt(1+x), the pass/fail verdicts against sqrt(pi/(2A)) and the ratios
negation/plain and order-6/plain with cluster-bootstrap (by curve, ratio of sums) 95% CIs."""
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
cof=set()
for c in curves:
    p,b,r,P,be,la=c['p'],c['b'],c['r'],tuple(c['P']),c['beta'],c['lam']
    assert is_prime(p) and is_prime(r) and p%12==7 and p.bit_length()==44 and (27*b*b)%p!=0 and (P[1]**2-P[0]**3-b)%p==0 and mul(r,P,p) is None
    assert abs(p+1-r)<=2*math.isqrt(p)+2 and pow(be,3,p)==1 and be!=1 and (la*la+la+1)%r==0 and la!=1 and mul(la,P,p)==(be*P[0]%p,P[1])
    assert r > 4*math.isqrt(p)+4        # with Hasse: #E(F_p) = r, cofactor 1
assert len(curves)==30 and len(IQ)==240
CELLS=sorted({(R[0],R[1],R[2]) for R in runs}); assert len(CELLS)==15 and len(runs)==3600
seen=set(); DBV=10
for R in runs:
    key=(R[0],R[1],R[2],R[3]); assert key not in seen; seen.add(key)
    _,ci,qx,qy,kp=IQ[R[3]]; c=curves[ci]
    assert R[H['k']]==kp and mul(kp,tuple(c['P']),c['p'])==(qx,qy) and R[H['db']]==DBV
A={0:1,2:2,1:6}; NAME={0:'plain',2:'negation',1:'order-6'}
FIELDS=('adds','reseeds','escapes','lag2')
agg={}
for R in runs:
    ci=IQ[R[3]][1]; a=agg.setdefault((R[0],R[1],R[2],ci),{'n':0,'sqr':0.0,**{f:0 for f in FIELDS}})
    a['n']+=1; a['sqr']+=math.sqrt(curves[ci]['r'])
    for f in FIELDS: a[f]+=R[H[f]]
def val(cell,cis): return sum(agg[cell+(c,)]['adds'] for c in cis)/sum(agg[cell+(c,)]['sqr'] for c in cis)
def S(cell,cis,f): return sum(agg[cell+(c,)][f] for c in cis)
def ci(v):
    v=sorted(v); return [round(v[int(0.025*len(v))],4),round(v[int(0.975*len(v))],4)]
rng=random.Random(1690); cis=list(range(30)); boot=[[rng.choice(cis) for _ in cis] for _ in range(2000)]
out={'ok':True,'curves_certified':30,'runs':len(runs),'cofactor':1}
xs={}
for cell in CELLS:
    var,J,esc=cell; x=2**DBV/(A[var]*J); pre='%s_e%d_J%d_'%(NAME[var],esc,J)
    n=S(cell,cis,'adds')*0+sum(agg[cell+(c,)]['n'] for c in cis); assert n==240
    v=val(cell,cis); pred=math.sqrt(math.pi/(2*A[var]))
    out[pre+'x']=round(x,4); out[pre+'solves']=n; out[pre+'additions_total']=S(cell,cis,'adds')
    out[pre+'adds_sqrt_r']=round(v,4); out[pre+'adds_sqrt_r_ci']=ci([val(cell,b) for b in boot])
    lo,hi=ci([val(cell,b)/math.sqrt(1+x) for b in boot]); out[pre+'cost_over_sqrt1px']=round(v/math.sqrt(1+x),4); out[pre+'cost_over_sqrt1px_ci']=[lo,hi]
    out[pre+'pred']=round(pred,4); out[pre+'verdict_law']='pass' if lo<=pred<=hi else 'fail'
    capfrac=S(cell,cis,'reseeds')*40*2**DBV/S(cell,cis,'adds')   # additions spent in capped trails (cap = 40 * 2^DB = 40960 additions each)
    out[pre+'cap_restarts_per_solve']=round(S(cell,cis,'reseeds')/n,4); out[pre+'cap_additions_fraction']=round(capfrac,4); out[pre+'cap_bound']=bool(capfrac>0.05)
    lo2,hi2=out[pre+'adds_sqrt_r_ci']; out[pre+'verdict_cost_vs_pred_flat']='pass' if lo2<=pred<=hi2 else 'fail'
    out[pre+'lag2_per_1e5']=round(1e5*S(cell,cis,'lag2')/S(cell,cis,'adds'),2)
    xs[cell]=x
# matched-x ratios (random escape cells)
for x_idx,(J1,J2,J6) in enumerate(((1536,768,256),(384,192,64),(192,96,32))):
    c0,c2,c1=(0,J1,1),(2,J2,1),(1,J6,1); x=xs[c0]; assert abs(xs[c2]-x)<1e-12 and abs(xs[c1]-x)<1e-12
    pre='ratio_x%.3f_'%x
    r2=[val(c2,b)/val(c0,b) for b in boot]; r6=[val(c1,b)/val(c0,b) for b in boot]
    out[pre+'neg_over_plain']=round(val(c2,cis)/val(c0,cis),4); out[pre+'neg_over_plain_ci']=ci(r2); out[pre+'neg_ok_vs_0.7071']=ci(r2)[0]<=0.7071<=ci(r2)[1]
    out[pre+'o6_over_plain']=round(val(c1,cis)/val(c0,cis),4); out[pre+'o6_over_plain_ci']=ci(r6); out[pre+'o6_ok_vs_0.4082']=ci(r6)[0]<=0.4082<=ci(r6)[1]
# deterministic-escape cells against plain at matched x, and the cycle-avoidance tax = random-escape cost / deterministic-escape cost at the same A and x
for (J2,J6,J1) in ((768,256,1536),(192,64,384),(96,32,192)):
    c0=(0,J1,1); x=xs[c0]
    for var,J,nm,tgt in ((2,J2,'neg',0.7071),(1,J6,'o6',0.4082)):
        cd=(var,J,2); cr=(var,J,1)
        rr=[val(cd,b)/val(c0,b) for b in boot]; pre='detratio_x%.3f_%s_over_plain'%(x,nm)
        out[pre]=round(val(cd,cis)/val(c0,cis),4); out[pre+'_ci']=ci(rr); out[pre+'_ok']=ci(rr)[0]<=tgt<=ci(rr)[1]
        tr=[val(cr,b)/val(cd,b) for b in boot]; pre='tax_x%.3f_%s'%(x,nm)
        out[pre]=round(val(cr,cis)/val(cd,cis),4); out[pre+'_ci']=ci(tr); out[pre+'_sqrt1px']=round(math.sqrt(1+x),4); out[pre+'_ok']=ci(tr)[0]<=math.sqrt(1+x)<=ci(tr)[1]
# deterministic-escape order-6 flatness
d6=[(1,256,2),(1,64,2),(1,32,2)]
for a,b_ in ((0,1),(0,2),(1,2)):
    rr=[val(d6[b_],b)/val(d6[a],b) for b in boot]; out['o6_idx1_ratio_x%.3f_over_x%.3f'%(xs[d6[b_]],xs[d6[a]])]=round(val(d6[b_],cis)/val(d6[a],cis),4); out['o6_idx1_ratio_x%.3f_over_x%.3f_ci'%(xs[d6[b_]],xs[d6[a]])]=ci(rr)
print(json.dumps(out,sort_keys=True,separators=(',',':')))
