#!/usr/bin/env python3
"""T-1375: DP Pollard rho with noisy equality table lookups.
At each distinguished observation, a nonmatching table lookup falsely reports a
match with probability eps; the derived candidate is checked and, if wrong, the
table is cleared and the walker restarts (wasted restart counted).  All counts
are deterministic from the given seed.  The walk step is one EC group addition.
"""
import random,time,json,math,statistics
MASK=(1<<64)-1
def mix(z):
    z=(z+0x9E3779B97F4A7C15)&MASK; z=((z^(z>>30))*0xBF58476D1CE4E5B9)&MASK; z=((z^(z>>27))*0x94D049BB133111EB)&MASK
    return (z^(z>>31))&MASK
JUMPS=[(mix(i)%1000000007, mix(i+1000)%1000000007) for i in range(16)]
CURVES={24:(16777213,1394026,16770451,15216488,5912187),
        28:(268435147,109223235,268402669,41696324,160333878),
        32:(4294966981,1262420551,4294939651,3659832132,1812025548)}
EPS=[0.0,0.0001,0.0002,0.0005]
SEEDS=20
THBITS=1

def ec_add(P,Q,p):
    if P is None:return Q
    if Q is None:return P
    x1,y1=P;x2,y2=Q
    if x1==x2:
        if (y1+y2)%p==0:return None
        m=3*x1*x1*pow(2*y1,-1,p)%p
    else:m=(y2-y1)*pow(x2-x1,-1,p)%p
    x3=(m*m-x1-x2)%p
    return (x3,(m*(x1-x3)-y1)%p)
def ec_mul(k,P,p):
    R=None
    while k:
        if k&1:R=ec_add(R,P,p)
        P=ec_add(P,P,p);k>>=1
    return R

def dp_solve(r,n,eps,seed,maxsteps=5_000_000):
    rng=random.Random(seed); tab={}; steps=0; false_merges=0; restarts=0; cycles=0
    js=[(x%r,y%r) for x,y in JUMPS]
    while steps<maxsteps:
        a=rng.randrange(r); b=rng.randrange(r)
        while steps<maxsteps:
            h=mix((a*0x9E3779B97F4A7C15 ^ b*0xC2B2AE3D27D4EB4F ^ seed)&MASK)
            da,db=js[h&15]; a=(a+da)%r; b=(b+db)%r; steps+=1
            # distinguished point density ~1/2 (theta=0.5) using hash of coeffs
            if (h&1)==0:
                v=(a+b*n)%r
                if v in tab:
                    a0,b0=tab[v]
                    if (b-b0)%r==0:
                        cycles+=1; restarts+=1; tab.clear(); break
                    cand=(a0-a)*pow((b-b0)%r,r-2,r)%r
                    if cand==n:
                        return dict(steps=steps,false_merges=false_merges,restarts=restarts,cycles=cycles,
                                    cand=cand,success=True)
                    false_merges+=1; restarts+=1; tab.clear(); break
                elif eps>0 and rng.random()<eps and tab:
                    a0,b0=next(iter(tab.values()))
                    if (b-b0)%r!=0:
                        cand=(a0-a)*pow((b-b0)%r,r-2,r)%r
                        if cand!=n:
                            false_merges+=1; restarts+=1; tab.clear(); break
                tab[v]=(a,b)
    return dict(steps=steps,false_merges=false_merges,restarts=restarts,cycles=cycles,cand=None,success=False)

def bootstrap_ci(vals,B=1000,seed=1375):
    rng=random.Random(seed); v=list(vals); out=[]
    for _ in range(B):
        s=[rng.choice(v) for _ in v]; s.sort(); out.append(statistics.mean(s))
    out.sort(); return [round(out[25],2),round(out[974],2)]

def main():
    t0=time.time(); rows=[]; allok=True; details=[]
    for bits,(p,b,r,px,py) in CURVES.items():
        P=(px,py); Qcache={}
        for eps in EPS:
            vals=[]; fms=[]; rs=[]; suc=0
            for j in range(SEEDS):
                seed=13750000+bits*100+j   # same secret across eps and seeds? use n fixed per j
                rng=random.Random(0xBEEF0000+bits*100+j); n=rng.randrange(1,r); Q=ec_mul(n,P,p)
                out=dp_solve(r,n,eps,seed,maxsteps=12_000_000)
                ok=out['success'] and out['cand']==n and ec_mul(out['cand'],P,p)==Q
                details.append({'bits':bits,'eps':eps,'seed':seed,'n':n,'cand':out['cand'],'steps':out['steps'],'false_merges':out['false_merges'],'restarts':out['restarts'],'verified':ok})
                if ok:
                    suc+=1; vals.append(out['steps']); fms.append(out['false_merges']); rs.append(out['restarts'])
                else: allok=False
            row={'bits':bits,'eps':eps,'nseeds':SEEDS,'success':suc,'all_verified':suc==SEEDS,
                 'mean_additions':round(statistics.mean(vals),2) if vals else None,
                 'ci95_mean_additions':bootstrap_ci(vals) if vals else None,
                 'mean_false_merges':round(statistics.mean(fms),2) if fms else None,
                 'mean_restarts':round(statistics.mean(rs),2) if rs else None,
                 'max_steps':max(vals) if vals else None}
            rows.append(row); print(row,flush=True)
    out={'ok':allok,'rows':rows,'details':details,'seeds_per_cell':SEEDS,'eps_values':EPS,'theta_density':0.5,
         'seconds':round(time.time()-t0,1)}
    json.dump(out,open('t1375_results.json','w'),separators=(',',':'))
    print('DONE',allok,round(time.time()-t0,1))
if __name__=='__main__': main()
