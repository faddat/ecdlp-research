#!/usr/bin/env python3
"""Stdlib verifier for T-1667: multi-target DP rho (shared DP table, m = 1..64 targets), 40/44 bits, 30 sessions per size paired across m.
Certifies the 20 curves, checks the 60 x 64 planted scalars ([k]P == Q) and that every recovered scalar equals its planted scalar, and recomputes the
collision accounting (within- vs cross-target productive collisions, wasted collisions), table size/memory vs m and the cache crossing points
with cluster-bootstrap (by curve, ratio of sums) 95% CIs."""
import json, zlib, base64, math, random
D=json.loads(zlib.decompress(base64.b64decode(open('data.b64','rb').read())))
SES=D['sessions']; RUNS=D['runs']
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
seen_curve=set()
for si,(bits,ci,p,a,b,r,P,Qs,ks) in enumerate(SES):
    if (bits,ci) not in seen_curve:
        seen_curve.add((bits,ci)); P=tuple(P)
        assert is_prime(p) and is_prime(r) and p.bit_length()==bits and (P[1]**2-P[0]**3-a*P[0]-b)%p==0
        assert (4*a**3+27*b*b)%p!=0 and abs(p+1-r)<=2*math.isqrt(p)+2 and mul(r,P,a,p) is None
    assert len(Qs)==64 and len(ks)==64
    for q,k in zip(Qs,ks): assert 0<k<r and mul(k,tuple(P),a,p)==tuple(q)
assert len(seen_curve)==20 and len(SES)==60 and len(RUNS)==420
MS=(1,2,4,8,16,32,64); H={h:i for i,h in enumerate(D['header'])}
seenr=set()
for R in RUNS:
    sid,m=R[0],R[1]; assert (sid,m) not in seenr; seenr.add((sid,m))
    assert R[3]==m and R[15]==1 and R[9]+R[10]+R[11]==m          # all m targets verified in C, productive collisions = m
    assert R[20:20+m]==SES[sid][8][:m]                              # recovered scalars equal the planted ones
FIELDS=('adds','dp','entries','useless','wasted','p_within','p_merge','p_xsolve','restarts','wasted_solved','wasted_samecomp','t_first','t_half')
agg={}
for R in RUNS:
    sid,m=R[0],R[1]; bits,ci,r=SES[sid][0],SES[sid][1],SES[sid][5]
    a=agg.setdefault((bits,m,ci),{'n':0,'m':0,'sqr':0.0,'sqm':0.0,**{f:0 for f in FIELDS}})
    a['n']+=1; a['m']+=m; a['sqr']+=math.sqrt(r); a['sqm']+=math.sqrt(math.pi*r*m/2)
    for f in FIELDS[:-2]: a[f]+=R[H[f]]
    a['t_first']+=R[H['t_first']]/R[H['adds']]; a['t_half']+=R[H['t_half']]/R[H['adds']]
def S(bits,m,cis,f): return sum(agg[(bits,m,c)][f] for c in cis)
def metrics(bits,m,cis):
    n=S(bits,m,cis,'n'); M=S(bits,m,cis,'m'); A=S(bits,m,cis,'adds'); prod=M
    return dict(per_target_sqrt_r=A/M*0+ (A/ (S(bits,m,cis,'sqr')*m)), vs_ks=A/S(bits,m,cis,'sqm'),
        within=S(bits,m,cis,'p_within')/prod, merge=S(bits,m,cis,'p_merge')/prod, xsolve=S(bits,m,cis,'p_xsolve')/prod,
        wasted_per_prod=S(bits,m,cis,'wasted')/prod, wasted_frac=S(bits,m,cis,'wasted')/(S(bits,m,cis,'wasted')+prod),
        entries=S(bits,m,cis,'entries')/n, dp=S(bits,m,cis,'dp')/n, t_first=S(bits,m,cis,'t_first')/n, t_half=S(bits,m,cis,'t_half')/n,
        useless_per_run=S(bits,m,cis,'useless')/n, wasted_solved=S(bits,m,cis,'wasted_solved')/n, wasted_samecomp=S(bits,m,cis,'wasted_samecomp')/n)
def fitexp(bits,cis,key):
    xs=[math.log(m) for m in MS]; ys=[math.log(metrics(bits,m,cis)[key]) for m in MS]
    mx=sum(xs)/7; my=sum(ys)/7; s=sum((x-mx)*(y-my) for x,y in zip(xs,ys))/sum((x-mx)**2 for x in xs); return s,my-s*mx
def ci(v):
    v=sorted(v); return [round(v[int(0.025*len(v))],4),round(v[int(0.975*len(v))],4)]
rng=random.Random(1667); out={'ok':True,'curves_certified':20,'sessions':60,'runs':len(RUNS),'planted_scalars_checked':60*64,'recovered_scalars_equal_planted':sum(R[1] for R in RUNS)}
ENTRY_BYTES=32
for bits in (40,44):
    cis=list(range(10)); boot=[[rng.choice(cis) for _ in cis] for _ in range(1000)]
    base1=metrics(bits,1,cis)
    for m in MS:
        mt=metrics(bits,m,cis); pre='b%d_m%d_'%(bits,m)
        out[pre+'n']=S(bits,m,cis,'n'); out[pre+'adds_mean']=round(S(bits,m,cis,'adds')/out[pre+'n'])
        bm=[metrics(bits,m,b) for b in boot]
        for k in ('per_target_sqrt_r','vs_ks','within','merge','xsolve','wasted_per_prod','wasted_frac','entries','dp','t_first','t_half'):
            out[pre+k]=round(mt[k],4); out[pre+k+'_ci']=ci([x[k] for x in bm])
        out[pre+'table_bytes']=round(mt['entries']*ENTRY_BYTES); out[pre+'cross_frac']=round(mt['merge']+mt['xsolve'],4)
        out[pre+'cross_frac_ci']=ci([x['merge']+x['xsolve'] for x in bm])
        out[pre+'speedup_vs_m1']=round(base1['per_target_sqrt_r']/mt['per_target_sqrt_r'],4)
        out[pre+'speedup_vs_m1_ci']=ci([metrics(bits,1,b)['per_target_sqrt_r']/metrics(bits,m,b)['per_target_sqrt_r'] for b in boot])
        out[pre+'wasted_solved']=round(mt['wasted_solved'],1); out[pre+'wasted_samecomp']=round(mt['wasted_samecomp'],1)
    for key,name in (('entries','entries'),('per_target_sqrt_r','pertarget')):
        s,c=fitexp(bits,cis,key); out['b%d_fit_%s_exp'%(bits,name)]=round(s,4); out['b%d_fit_%s_ci'%(bits,name)]=ci([fitexp(bits,b,key)[0] for b in boot])
    s,c=fitexp(bits,cis,'entries'); out['b%d_entries_m1_fit'%bits]=round(math.exp(c),1)
    # cache crossing: table_bytes(m) = ENTRY_BYTES * e1 * m^s  (DB scaled with sqrt(r) as in the runs, so independent of r)
    for name,sz in (('256KiB',256<<10),('1MiB',1<<20),('4MiB',4<<20),('32MiB',32<<20),('128MiB',128<<20)):
        out['b%d_m_cross_%s'%(bits,name)]=round((sz/ENTRY_BYTES/math.exp(c))**(1/s),1)
# rho = sqrt(r)/2^DB at m = 1 (ratio of sums); entries(m) ~= kappa * rho * m^s with kappa = e1/rho0 (valid for the DB policy of the runs)
for bits in (40,44):
    rr=[R for R in RUNS if R[1]==1 and SES[R[0]][0]==bits]
    rho0=sum(math.sqrt(SES[R[0]][5])/2**R[2] for R in rr)/len(rr); out['b%d_rho0'%bits]=round(rho0,1)
    e1=out['b%d_entries_m1_fit'%bits]; s=out['b%d_fit_entries_exp'%bits]; kappa=e1/rho0; out['b%d_kappa'%bits]=round(kappa,4)
    for lr in (6,8,10,12,14,16):
        for name,sz in (('1MiB',1<<20),('32MiB',32<<20)):
            out['b%d_mstar_rho2^%d_%s'%(bits,lr,name)]=round((sz/ENTRY_BYTES/(kappa*2**lr))**(1/s),2)
print(json.dumps(out,sort_keys=True,separators=(',',':')))
