#!/usr/bin/env python3
"""Stdlib verifier for T-1672: large-x test of cost = sqrt(pi/4)*sqrt(1+x) (zero parameters) versus 0.9281+0.2765*x for the negation-map DP walk (A=2, x = 2^DB/(2J)),
44 bits, general prime-order curves, window L=12, random different-jump escape, six cells x = 8, 16, 32 (two (J,DB) pairs each), plus two order-6 class-walk cells on j=0 curves
(A=6, x = 2^DB/(6J), law cost/sqrt(r/6) = sqrt(pi/2)*sqrt(1+x)).  Recertifies every curve, re-checks every recovered scalar ([k]P == Q and against the planted scalar),
recomputes additions/sqrt(r) with curve-cluster bootstrap CIs, cap statistics, chi-squared for both forms, pair agreement."""
import json, zlib, base64, math, random
D=json.loads(zlib.decompress(base64.b64decode(open('data.b64','rb').read())))
H={h:i for i,h in enumerate(D['header'])}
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
NEG=D['neg']; O6=D['o6']
for c in NEG['curves']:
    p,a,b,r,P=c['p'],c['a'],c['b'],c['r'],tuple(c['P'])
    assert is_prime(p) and is_prime(r) and p.bit_length()==44 and (P[1]**2-P[0]**3-a*P[0]-b)%p==0
    assert (4*a**3+27*b*b)%p!=0 and abs(p+1-r)<=2*math.isqrt(p)+2 and mul(r,P,a,p) is None
for c in O6['curves']:
    p,b,r,P,be,la=c['p'],c['b'],c['r'],tuple(c['P']),c['beta'],c['lam']
    assert is_prime(p) and is_prime(r) and p%12==7 and p.bit_length()==44 and (27*b*b)%p!=0 and (P[1]**2-P[0]**3-b)%p==0 and mul(r,P,0,p) is None
    assert abs(p+1-r)<=2*math.isqrt(p)+2 and pow(be,3,p)==1 and be!=1 and (la*la+la+1)%r==0 and la!=1 and mul(la,P,0,p)==(be*P[0]%p,P[1]) and r>4*math.isqrt(p)+4
assert len(NEG['curves'])==30 and len(O6['curves'])==30
def check(F,a_of):
    IQ={i[0]:i for i in F['instances']}; seen=set()
    for R in F['runs']:
        key=(R[H['J']],R[H['db']],R[H['idx']]); assert key not in seen; seen.add(key)
        _,ci,qx,qy,kp=IQ[R[H['idx']]]; c=F['curves'][ci]
        assert R[H['k']]==kp and mul(kp,tuple(c['P']),a_of(c),c['p'])==(qx,qy)
    return IQ
IQn=check(NEG,lambda c:c['a']); IQo=check(O6,lambda c:0)
rng=random.Random(1672); boot=[[rng.randrange(30) for _ in range(30)] for _ in range(2000)]
out={'ok':None,'neg_curves_certified':30,'o6_curves_certified':30,'neg_runs':len(NEG['runs']),'o6_runs':len(O6['runs'])}
def agg(F,IQ):
    A={}
    for R in F['runs']:
        ci=IQ[R[H['idx']]][1]; c=A.setdefault((R[H['J']],R[H['db']],ci),{'n':0,'sqr':0.0,'adds':0,'esc':0,'cap':0,'dp':0,'l2':0,'l3':0,'l4':0})
        c['n']+=1; c['sqr']+=math.sqrt(F['curves'][ci]['r']); c['adds']+=R[H['adds']]; c['esc']+=R[H['escapes']]; c['cap']+=R[H['capped']]; c['dp']+=R[H['dp']]
        c['l2']+=R[H['lag2']]; c['l3']+=R[H['lag3']]; c['l4']+=R[H['lag4']]
    return A
def S(A,cell,w,f): return sum(m*A[cell+(c,)][f] for c,m in enumerate(w))
def val(A,cell,w): return S(A,cell,w,'adds')/S(A,cell,w,'sqr')
FULL=[1]*30
def bw(b):
    m=[0]*30
    for c in b: m[c]+=1
    return m
BW=[bw(b) for b in boot]
def qi(v,f=4): v=sorted(v); return [round(v[int(0.025*len(v))],f),round(v[int(0.975*len(v))],f)]
def cells(A): return sorted({(k[0],k[1]) for k in A})
An=agg(NEG,IQn); Ao=agg(O6,IQo)
res={}
def law_sqrt(x,A): return math.sqrt(math.pi/(2*A))*math.sqrt(1+x)
def law_lin(x): return 0.9281+0.2765*x
chi_s=chi_l=0.0; dfn=0
for cell in cells(An):
    J,DB=cell; x=2**DB/(2*J); pre='neg_J%d_DB%d_'%(J,DB)
    n=sum(An[cell+(c,)]['n'] for c in range(30)); assert n==240
    v=val(An,cell,FULL); bs=[val(An,cell,w) for w in BW]; sd=(sum((u-sum(bs)/len(bs))**2 for u in bs)/(len(bs)-1))**0.5
    cap=S(An,cell,FULL,'cap'); adds=S(An,cell,FULL,'adds'); capfrac=cap*40*2**DB/adds
    out[pre+'x']=x; out[pre+'solves']=n; out[pre+'additions']=adds; out[pre+'adds_sqrt_r']=round(v,4); out[pre+'ci']=qi(bs); out[pre+'sd']=round(sd,4)
    out[pre+'cycle_events_per_dp_trail']=round(S(An,cell,FULL,'esc')/S(An,cell,FULL,'dp'),3)
    out[pre+'cap_restarts_per_solve']=round(cap/n,4); out[pre+'capped_additions_fraction']=round(capfrac,4); capbound=capfrac>0.05; out[pre+'cap_bound']=bool(capbound)
    ps,pl=law_sqrt(x,2),law_lin(x); out[pre+'pred_sqrt_law']=round(ps,4); out[pre+'pred_linear']=round(pl,4)
    out[pre+'resid_sqrt_law_sigma']=round((v-ps)/sd,2); out[pre+'resid_linear_sigma']=round((v-pl)/sd,2)
    out[pre+'ratio_to_sqrt_law']=round(v/ps,4); out[pre+'ratio_to_linear']=round(v/pl,4)
    if not capbound: chi_s+=((v-ps)/sd)**2; chi_l+=((v-pl)/sd)**2; dfn+=1
out['neg_chi2_sqrt_law']=round(chi_s,2); out['neg_chi2_linear']=round(chi_l,2); out['neg_chi2_df']=dfn
out['neg_verdict']='sqrt law survives' if chi_s<2*dfn and chi_l>3*chi_s else 'see residuals'
# one-parameter amplitude c in c*sqrt(1+x) over all non-cap-bound cells, and exponent check
import itertools
def fit_c(w):
    num=den=0.0
    for cell in cells(An):
        J,DB=cell; x=2**DB/(2*J); v=val(An,cell,w); s=math.sqrt(1+x); num+=v*s; den+=s*s
    return num/den
out['neg_amplitude_c_fit']=round(fit_c(FULL),4); out['neg_amplitude_c_ci']=qi([fit_c(w) for w in BW]); out['neg_amplitude_pred']=round(math.sqrt(math.pi/4),4)
# pair agreement at each x
for x0 in (8,16,32):
    pair=[c for c in cells(An) if 2**c[1]/(2*c[0])==x0]; assert len(pair)==2
    a,b=pair; rr=[val(An,a,w)/val(An,b,w) for w in BW]; r0=val(An,a,FULL)/val(An,b,FULL)
    out['pair_x%d_cells'%x0]=[list(a),list(b)]; out['pair_x%d_ratio'%x0]=round(r0,4); out['pair_x%d_ci'%x0]=qi(rr); out['pair_x%d_agree'%x0]=bool(qi(rr)[0]<=1<=qi(rr)[1])
# order-6 cells
chi_o=0.0; dfo=0
for cell in cells(Ao):
    J,DB=cell; x=2**DB/(6*J); pre='o6_J%d_DB%d_'%(J,DB)
    n=sum(Ao[cell+(c,)]['n'] for c in range(30)); assert n==240
    v=val(Ao,cell,FULL); bs=[val(Ao,cell,w) for w in BW]; sd=(sum((u-sum(bs)/len(bs))**2 for u in bs)/(len(bs)-1))**0.5
    cap=S(Ao,cell,FULL,'cap'); adds=S(Ao,cell,FULL,'adds'); capfrac=cap*40*2**DB/adds
    ps=law_sqrt(x,6); out[pre+'x']=round(x,4); out[pre+'adds_sqrt_r']=round(v,4); out[pre+'ci']=qi(bs); out[pre+'pred_sqrt_law']=round(ps,4)
    out[pre+'cost_over_sqrt_r_over_6']=round(v*math.sqrt(6),4); out[pre+'pred_cost_over_sqrt_r_over_6']=round(math.sqrt(math.pi/2)*math.sqrt(1+x),4)
    out[pre+'ratio_to_law']=round(v/ps,4); out[pre+'resid_sigma']=round((v-ps)/sd,2)
    out[pre+'cycle_events_per_dp_trail']=round(S(Ao,cell,FULL,'esc')/S(Ao,cell,FULL,'dp'),3)
    out[pre+'cap_restarts_per_solve']=round(cap/n,4); out[pre+'capped_additions_fraction']=round(capfrac,4); out[pre+'cap_bound']=bool(capfrac>0.05)
    if capfrac<=0.05: chi_o+=((v-ps)/sd)**2; dfo+=1
out['o6_chi2']=round(chi_o,2); out['o6_chi2_df']=dfo
out['ok']=bool(len(NEG['runs'])==1440 and len(O6['runs'])==480)
print(json.dumps(out,sort_keys=True,separators=(',',':')))
