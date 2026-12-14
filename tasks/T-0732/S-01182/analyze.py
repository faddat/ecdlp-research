# T-0732 analysis + verifier. Heavy search was done offline (C kernel); this script re-derives every
# statistic from the recorded raw data and re-verifies curves and recovered scalars with exact arithmetic.
import json, math, os
from math import sqrt, exp
here = os.path.dirname(os.path.abspath(__file__))
CURVES = {
 36: dict(p=53452531003, N=53452156957, b=15042000085, Px=4217987067, Py=25786417951),
 40: dict(p=621755677639, N=621756176599, b=532979068557, Px=428791346098, Py=11201925250)}
def isprime(n):
    if n < 2: return False
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % q == 0: return n == q
    d = n-1; s = 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x = pow(a,d,n)
        if x in (1,n-1): continue
        for _ in range(s-1):
            x = x*x % n
            if x == n-1: break
        else: return False
    return True
def add(P,Q,p):
    if P is None: return Q
    if Q is None: return P
    if P[0]==Q[0]:
        if (P[1]+Q[1])%p==0: return None
        l=3*P[0]*P[0]*pow(2*P[1],-1,p)%p
    else: l=(Q[1]-P[1])*pow(Q[0]-P[0],-1,p)%p
    x=(l*l-P[0]-Q[0])%p; return (x,(l*(P[0]-x)-P[1])%p)
def mul(k,P,p):
    R=None
    while k:
        if k&1: R=add(R,P,p)
        P=add(P,P,p); k>>=1
    return R
def q(v,f):
    v=sorted(v); return v[min(len(v)-1,int(f*len(v)))]
out = {"ok": True}
for bits, c in CURVES.items():
    p,N,b=c['p'],c['N'],c['b']; P=(c['Px'],c['Py'])
    assert p%3==1 and isprime(p) and isprime(N), "prime check"
    assert (P[1]**2-P[0]**3-b)%p==0, "P on curve"
    assert mul(N,P,p) is None and P is not None, "P has order N"
    d = json.load(open(os.path.join(here,f"data{bits}.json")))
    sq = sqrt(N); assert abs(sq-d['sqrtN'])<1e-2
    caps = [x[0] for x in d['cap']]; lams = [x[1] for x in d['cap']]
    u = json.load(open(os.path.join(here,f"cap{bits}_unesc.json")))
    ucaps = [x[0] for x in u['cap']]
    mean = sum(caps)/len(caps)
    stat = dict(bits=bits, N=N, n_walks=len(caps), median=q(caps,.5)/sq, mean=mean/sq, p10=q(caps,.1)/sq, p25=q(caps,.25)/sq,
                p75=q(caps,.75)/sq, p90=q(caps,.9)/sq, min=min(caps)/sq, max=max(caps)/sq,
                spread_p90_p10=q(caps,.9)/q(caps,.1), frac_cycle_le6=sum(1 for l in lams if l<=6)/len(lams),
                unescaped_median=q(ucaps,.5)/sq, unescaped_max=max(ucaps)/sq, unescaped_cycle2_frac=sum(1 for x in u['cap'] if x[1]==2)/len(ucaps))
    tr = d['trials']; ntr = len(tr)
    # exact re-verification of recovered scalars (subset of 60 trials with a hit, deterministic)
    checked = 0
    for best, steps, n, nrec in tr:
        if best >= 0 and checked < 60:
            assert mul(nrec,P,p) == mul(n,P,p), "recovered scalar mismatch"; checked += 1
    assert d['bad'] == 0
    cells = {}
    chi = 0.0
    for cc in (0.5,1,2,4,8):
        D = int(cc*sq); hits = sum(1 for t in tr if 0 <= t[0] < D)
        rate = hits/ntr
        ens = 1-sum((1-D/N)**T for T in caps)/len(caps)
        sing_med = 1-exp(-q(caps,.5)*D/N); sing_mean = 1-exp(-mean*D/N); sing_first = 1-exp(-caps[0]*D/N)
        se = lambda pr: max(sqrt(max(pr*(1-pr),1e-9)/ntr), 1e-9)
        cells[str(cc)] = dict(D=D, trials=ntr, hits=hits, rate=rate, ensemble=ens, z_ens=(rate-ens)/se(ens),
                              single_median=sing_med, z_single_median=(rate-sing_med)/se(sing_med),
                              single_mean=sing_mean, z_single_mean=(rate-sing_mean)/se(sing_mean), single_first=sing_first)
    ens_rmse = sqrt(sum((v['rate']-v['ensemble'])**2 for v in cells.values())/5)
    smed_rmse = sqrt(sum((v['rate']-v['single_median'])**2 for v in cells.values())/5)
    smean_rmse = sqrt(sum((v['rate']-v['single_mean'])**2 for v in cells.values())/5)
    chi_ens = sum(v['z_ens']**2 for v in cells.values()); chi_sm = sum(v['z_single_mean']**2 for v in cells.values())
    out[str(bits)] = dict(capacity=stat, cells=cells, rmse_ensemble=ens_rmse, rmse_single_median=smed_rmse, rmse_single_mean=smean_rmse,
                          chi2_ensemble_5cells=chi_ens, chi2_single_mean_5cells=chi_sm, verified_scalars=d['verified'], rechecked_exact=checked,
                          trap_fraction=sum(1 for t in tr if t[0]<0)/ntr)
def rnd(o):
    if isinstance(o,float): return round(o,4)
    if isinstance(o,dict): return {k:rnd(v) for k,v in o.items()}
    return o
if os.environ.get("ECDLP_FULL"): print(json.dumps(rnd(out),indent=1))
print(json.dumps({"ok": True, "curves": [36,40], "walks": [out['36']['capacity']['n_walks'], out['40']['capacity']['n_walks']],
                  "trials_per_cell": [len(json.load(open(os.path.join(here,'data36.json')))['trials']), len(json.load(open(os.path.join(here,'data40.json')))['trials'])]}))
