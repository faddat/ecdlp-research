#!/usr/bin/env python3
"""T-1375 stdlib verifier: verify all 240 per-seed noisy DP-rho records via
EC arithmetic, recompute means/bootstrap CIs, and live-replay every 24-bit record."""
import json,random,statistics
from t1375_measure import dp_solve, ec_mul, ec_add

CURVES={24:(16777213,1394026,16770451,15216488,5912187),
        28:(268435147,109223235,268402669,41696324,160333878),
        32:(4294966981,1262420551,4294939651,3659832132,1812025548)}
def is_prime(n):
    if n<2:return False
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n%q==0:return n==q
    d=n-1;s=0
    while d%2==0:d//=2;s+=1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        if a>=n:continue
        x=pow(a,d,n)
        if x in (1,n-1):continue
        for _ in range(s-1):
            x=x*x%n
            if x==n-1:break
        else:return False
    return True

def boot(vals):
    rng=random.Random(1375); v=list(vals); out=[]
    for _ in range(1000):
        s=sorted(rng.choice(v) for _ in v); out.append(statistics.mean(s))
    out.sort(); return [round(out[25],2),round(out[974],2)]

def main():
    D=json.load(open('t1375_results.json')); det=D['details']; rows=D['rows']
    assert len(det)==240 and D['seeds_per_cell']==20 and D['eps_values']==[0.0,0.0001,0.0002,0.0005]
    for bits,(p,b,r,px,py) in CURVES.items():
        assert is_prime(p) and is_prime(r)
        P=(px,py); assert (py*py-px**3-b)%p==0 and ec_mul(r,P,p) is None
    # all 240 records: candidate = true n and [cand]P=[n]P
    for rec in det:
        bits=rec['bits']; p,b,r,px,py=CURVES[bits]; P=(px,py)
        assert 0<=rec['n']<r and rec['cand']==rec['n'] and rec['verified']
        assert ec_mul(rec['cand'],P,p)==ec_mul(rec['n'],P,p)
    # aggregates and CIs recomputed per cell
    for row in rows:
        sub=[x for x in det if x['bits']==row['bits'] and x['eps']==row['eps']]
        assert len(sub)==20 and sum(x['verified'] for x in sub)==20==row['success']
        st=[x['steps'] for x in sub]; fm=[x['false_merges'] for x in sub]; rs=[x['restarts'] for x in sub]
        assert row['mean_additions']==round(statistics.mean(st),2)
        assert row['ci95_mean_additions']==boot(st)
        assert row['mean_false_merges']==round(statistics.mean(fm),2)
        assert row['mean_restarts']==round(statistics.mean(rs),2)
        assert row['max_steps']==max(st)
    # live deterministic replay of all 24-bit records
    rep=0
    for rec in det:
        if rec['bits']!=24: continue
        out=dp_solve(CURVES[24][2],rec['n'],rec['eps'],rec['seed'],maxsteps=12_000_000)
        assert out['success'] and out['cand']==rec['n'] and out['steps']==rec['steps'] and out['false_merges']==rec['false_merges'] and out['restarts']==rec['restarts']
        rep+=1
    print(json.dumps({'ok':True,'records':len(det),'curves':3,'replayed24':rep,'all_verified':True},separators=(',',':')))
if __name__=='__main__': main()
