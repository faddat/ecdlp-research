#!/usr/bin/env python3
"""Stdlib verifier for T-1706: order-4 class walk (A=4) on j=1728 curves y^2=x^3+a*x, 30 certified 44-bit curves with group order 2r (r prime), 240 planted targets,
J in {64,256,1024} at DB=10, both escape rules (esc 1 random different jump, esc 2 index+1), plus negation (A=2) and plain (A=1) baselines on the same instances.
Re-certifies every curve, re-checks every recovered scalar ([k]P == Q and against the planted scalar), recomputes every rate, cost and CI from the raw per-run records."""
import json, zlib, base64, math, random, sys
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
def add(P,Q,p,a):
    if P is None: return Q
    if Q is None: return P
    if P[0]==Q[0]:
        if (P[1]+Q[1])%p==0: return None
        m=(3*P[0]*P[0]+a)*pow(2*P[1],-1,p)%p
    else: m=(Q[1]-P[1])*pow(Q[0]-P[0],-1,p)%p
    x=(m*m-P[0]-Q[0])%p; return (x,(m*(P[0]-x)-P[1])%p)
def mul(k,P,p,a):
    R=None
    while k:
        if k&1: R=add(R,P,p,a)
        P=add(P,P,p,a); k>>=1
    return R
for c in curves:
    p,a,r,P,i,mu=c['p'],c['a'],c['r'],tuple(c['P']),c['i'],c['mu']
    assert is_prime(p) and p%4==1 and p.bit_length()==44 and a%p!=0 and (4*pow(a,3,p))%p!=0
    assert (P[1]**2-P[0]**3-a*P[0])%p==0 and is_prime(r) and mul(r,P,p,a) is None and mul(1,P,p,a)==P
    assert r>4*math.isqrt(p)+4 and abs(p+1-2*r)<=2*math.isqrt(p)+2     # Hasse: only one multiple of r in the interval, so #E = 2r (the 2-torsion point (0,0) is always present)
    assert (i*i+1)%p==0 and (mu*mu+1)%r==0 and mul(mu,P,p,a)==((-P[0])%p,i*P[1]%p)
assert len(curves)==30 and len(IQ)==240
CELLS=sorted({(R[0],R[1],R[2]) for R in runs}); assert len(CELLS)==10 and len(runs)==2400
seen=set(); DBV=10
for R in runs:
    key=(R[0],R[1],R[2],R[3]); assert key not in seen; seen.add(key)
    _,ci,qx,qy,kp=IQ[R[3]]; c=curves[ci]
    assert R[H['k']]==kp and mul(kp,tuple(c['P']),c['p'],c['a'])==(qx,qy) and R[H['db']]==DBV
A={0:1,2:2,1:4}; NAME={0:'plain',2:'negation',1:'order4'}
FIELDS=('adds','reseeds','escapes','lag2','lag3','lag4')
agg={}
for R in runs:
    ci=IQ[R[3]][1]; a=agg.setdefault((R[0],R[1],R[2],ci),{'n':0,'sqr':0.0,**{f:0 for f in FIELDS}})
    a['n']+=1; a['sqr']+=math.sqrt(curves[ci]['r'])
    for f in FIELDS: a[f]+=R[H[f]]
VEC={}
def vec(cell,f):
    k=(cell,f)
    if k not in VEC: VEC[k]=[agg[cell+(c,)][f] for c in range(30)]
    return VEC[k]
class W:   # a resample is a vector of 30 curve multiplicities (cluster bootstrap by curve, all targets of a curve kept together)
    def __init__(s,m): s.m=m
FULL=W([1]*30)
def S(cell,w,f): v=vec(cell,f); return sum(m*x for m,x in zip(w.m,v))
def val(cell,w): return S(cell,w,'adds')/S(cell,w,'sqr')
def r2(cell,w,N): return S(cell,w,'lag2')*N/S(cell,w,'adds')
def r3(cell,w,N): return S(cell,w,'lag3')*N*N/(2*S(cell,w,'adds'))
def r4(cell,w,N): return S(cell,w,'lag4')*N*N/S(cell,w,'adds')
def q(v,f): v=sorted(v); return [round(v[int(0.025*len(v))],f),round(v[int(0.975*len(v))],f)]
def pois(k):   # exact Garwood 95% interval for a Poisson mean (bisection on the cdf) for k<=300; Wilson-Hilferty chi-square quantiles above that
    if k>300:
        z=1.959964; lo=k*(1-1/(9*k)-z/(3*math.sqrt(k)))**3; k1=k+1; hi=k1*(1-1/(9*k1)+z/(3*math.sqrt(k1)))**3; return lo,hi
    def cdf(mu,k):
        if k<0: return 0.0
        if mu<=0: return 1.0
        t=math.exp(-mu); s=t
        for j in range(1,k+1):
            t*=mu/j; s+=t
        return s
    def solve(target,k):    # mu with cdf(mu,k)=target (decreasing in mu)
        lo,hi=0.0,k+10+10*math.sqrt(k+1)
        for _ in range(45):
            mid=(lo+hi)/2
            if cdf(mid,k)>target: lo=mid
            else: hi=mid
        return (lo+hi)/2
    return (0.0 if k==0 else solve(0.975,k-1)), solve(0.025,k)
rng=random.Random(1706); cis=FULL; boot=[]
for _ in range(2000):
    m=[0]*30
    for _ in range(30): m[rng.randrange(30)]+=1
    boot.append(W(m))
out={'ok':None,'curves_certified':30,'runs':len(runs),'group_order':'2r (r prime); P has prime order r; cofactor 2 is unavoidable on j=1728'}
xs={}; tot_lag3=0; tot_lag3_order4=0; tot_lag4_max=0
for cell in CELLS:
    var,J,esc=cell; Aa=A[var]; N=Aa*J; x=2**DBV/(N); pre='%s_e%d_J%d_'%(NAME[var],esc,J); xs[cell]=x
    n=sum(agg[cell+(c,)]['n'] for c in range(30)); assert n==240
    v=val(cell,cis); pred=math.sqrt(math.pi/(2*Aa))
    out[pre+'x']=round(x,4); out[pre+'solves']=n; out[pre+'additions_total']=S(cell,cis,'adds')
    out[pre+'adds_sqrt_r']=round(v,4); lo,hi=q([val(cell,b) for b in boot],4); out[pre+'adds_sqrt_r_ci']=[lo,hi]
    out[pre+'pred_floor']=round(pred,4)
    if esc==2:
        out[pre+'verdict_flat_at_floor']='pass' if lo<=pred<=hi else 'fail'
    else:
        t=pred*math.sqrt(1+x); out[pre+'pred_random_escape']=round(t,4); out[pre+'verdict_random_law']='pass' if lo<=t<=hi else 'fail'
        lo2,hi2=q([val(cell,b)/math.sqrt(1+x) for b in boot],4); out[pre+'cost_over_sqrt1px']=round(v/math.sqrt(1+x),4); out[pre+'cost_over_sqrt1px_ci']=[lo2,hi2]
        out[pre+'verdict_over_sqrt1px_vs_floor']='pass' if lo2<=pred<=hi2 else 'fail'
    capadds=S(cell,cis,'reseeds')*40*2**DBV
    out[pre+'cap_restarts_per_solve']=round(S(cell,cis,'reseeds')/n,4); out[pre+'capped_additions_fraction']=round(capadds/S(cell,cis,'adds'),4)
    out[pre+'cap_bound']=bool(capadds/S(cell,cis,'adds')>0.05)
    if var>0:
        l2,l3,l4=S(cell,cis,'lag2'),S(cell,cis,'lag3'),S(cell,cis,'lag4'); out[pre+'lag2_lag3_lag4_counts']=[l2,l3,l4]
        out[pre+'lag2_per_1e5']=round(1e5*l2/S(cell,cis,'adds'),2); out[pre+'lag4_per_1e5']=round(1e5*l4/S(cell,cis,'adds'),3)
        e2,e3,e4=r2(cell,cis,N),r3(cell,cis,N),r4(cell,cis,N)
        out[pre+'lag2_N_over_adds']=round(e2,4); out[pre+'lag2_N_over_adds_boot_ci']=q([r2(cell,b,N) for b in boot],4)
        pl,ph=pois(l2); out[pre+'lag2_N_over_adds_poisson_ci']=[round(pl*N/S(cell,cis,'adds'),4),round(ph*N/S(cell,cis,'adds'),4)]
        out[pre+'lag3_N2_over_2adds']=round(e3,4); out[pre+'lag3_N2_over_2adds_boot_ci']=q([r3(cell,b,N) for b in boot],4)
        pl,ph=pois(l3); out[pre+'lag3_N2_over_2adds_poisson_ci']=[round(pl*N*N/(2*S(cell,cis,'adds')),4),round(ph*N*N/(2*S(cell,cis,'adds')),4)]
        out[pre+'lag4_N2_over_adds']=round(e4,4); out[pre+'lag4_N2_over_adds_boot_ci']=q([r4(cell,b,N) for b in boot],4)
        pl,ph=pois(l4); out[pre+'lag4_N2_over_adds_poisson_ci']=[round(pl*N*N/S(cell,cis,'adds'),4),round(ph*N*N/S(cell,cis,'adds'),4)]
        tot_lag3+=l3; tot_lag4_max=max(tot_lag4_max,l4)
        if var==1: tot_lag3_order4+=l3
        # verdicts against 1, 0, 1 (Poisson interval of the count, because counts are the raw data)
        P2=out[pre+'lag2_N_over_adds_poisson_ci']; P3=out[pre+'lag3_N2_over_2adds_poisson_ci']; P4=out[pre+'lag4_N2_over_adds_poisson_ci']
        out[pre+'verdict_lag2_eq_1']='pass' if P2[0]<=1<=P2[1] else 'fail'
        out[pre+'verdict_lag3_eq_0']='pass' if l3==0 else 'fail'
        out[pre+'verdict_lag4_eq_1']=('pass' if P4[0]<=1<=P4[1] else 'fail') if l4>=20 else 'too few events (%d)'%l4
out['odd_lag_events_total_all_cells']=tot_lag3; out['odd_lag_events_order4_cells']=tot_lag3_order4; out['max_lag4_count_in_a_cell']=tot_lag4_max
# tax: random-escape cost over index+1 cost at the same cell vs sqrt(1+x)
for var in (1,):
    for J in (64,256,1024):
        cr,cd=(var,J,1),(var,J,2); x=xs[cr]; tr=[val(cr,b)/val(cd,b) for b in boot]; pre='tax_%s_J%d_'%(NAME[var],J)
        out[pre+'random_over_index1']=round(val(cr,cis)/val(cd,cis),4); out[pre+'ci']=q(tr,4); out[pre+'sqrt1px']=round(math.sqrt(1+x),4)
        out[pre+'ok']=out[pre+'ci'][0]<=math.sqrt(1+x)<=out[pre+'ci'][1]
# order-4 over plain and over negation (index+1 escape)
c0=(0,256,2)
for J in (64,256,1024):
    for var,tgt in ((1,0.5),(2,2**-0.5)):
        cd=(var,J,2); rr=[val(cd,b)/val(c0,b) for b in boot]; pre='detratio_%s_J%d_over_plain_J256_'%(NAME[var],J)
        out[pre[:-1]]=round(val(cd,cis)/val(c0,cis),4); out[pre+'ci']=q(rr,4); out[pre+'target']=round(tgt,4); out[pre+'ok']=out[pre+'ci'][0]<=tgt<=out[pre+'ci'][1]
for J in (64,256,1024):
    cd4,cd2=(1,J,2),(2,J,2); rr=[val(cd4,b)/val(cd2,b) for b in boot]; pre='order4_over_negation_J%d_'%J
    out[pre[:-1]]=round(val(cd4,cis)/val(cd2,cis),4); out[pre+'ci']=q(rr,4); out[pre+'ok_vs_0.7071']=out[pre+'ci'][0]<=2**-0.5<=out[pre+'ci'][1]
out['ok']=bool(len(runs)==2400 and len(curves)==30 and len(IQ)==240 and len(seen)==2400)   # integrity only (all asserts above passed); pass/fail verdicts are separate keys
print(json.dumps(out,sort_keys=True,separators=(',',':')))
