#!/usr/bin/env python3
"""R51.2 analysis: per-arm lag spectrum, c_k, cluster-bootstrap CIs, log-log slopes.
Reads results_<J>.txt (lines: id solved adds escapes k lag2..lag16) and
instances.json. Deterministic (seeded bootstrap). Writes r51_results.json."""
import json, sys, os
from math import log
import random as _r
_poiss_cache={}
def _poisson(lam, rng):
    # Knuth for small lam, else normal approx rounded (deterministic given rng)
    if lam<30:
        L=2.718281828459045**(-lam); kk=0; pr=1.0
        while True:
            pr*=rng.random()
            if pr<=L: return kk
            kk+=1
    else:
        import math
        v=int(round(max(0,lam+math.sqrt(lam)*_gauss(rng))))
        return v
def _gauss(rng):
    u1=rng.random(); u2=rng.random()
    import math
    return math.sqrt(-2*math.log(u1))*math.cos(2*math.pi*u2)

RES = '/tmp/ecdlp04/work/r51'
JS = [64,128,256,512,1024,2048,4096]
RNG_SEED = 510442001
NBOOT = 2000

def load(J):
    rows=[]
    with open(f'{RES}/results_{J}.txt') as f:
        for line in f:
            t=line.split()
            if len(t)!=21: continue
            id_,solved,adds,esc,degen,k = int(t[0]),int(t[1]),int(t[2]),int(t[3]),int(t[4]),int(t[5])
            lags=[int(x) for x in t[6:]]
            rows.append(dict(id=id_,solved=solved,adds=adds,escapes=esc,degen=degen,k=k,lags=lags))
    return rows

def arm_stats(rows, J):
    tot_adds=sum(r['adds'] for r in rows)
    cnt=[0]*18  # index by lag
    for r in rows:
        for i,l in enumerate(r['lags'],start=2): cnt[i]+=l
    even={d:cnt[d] for d in (2,4,6,8,10,12,14,16)}
    odd={d:cnt[d] for d in (3,5,7,9,11,13,15)}
    res=dict(n=len(rows), nsolved=sum(r['solved'] for r in rows),
             total_additions=tot_adds, events_by_lag=cnt,
             total_escapes=sum(r['escapes'] for r in rows),
             total_degenerate=sum(r['degen'] for r in rows),
             even_counts=even, odd_counts=odd)
    res['rates']={str(d): cnt[d]/tot_adds for d in range(2,17)}
    res['expected_counts_c1']={str(2*k): tot_adds/(2*(J**k)) for k in (1,2,3,4)}
    return res

def main():
    import random
    rng=random.Random(RNG_SEED)
    arms={}
    for J in JS:
        rows=load(J)
        arms[J]=rows
        st=arm_stats(rows, J)
        print(f"J={J}: n={st['n']} solved={st['nsolved']} adds={st['total_additions']} events={sum(st['events_by_lag'][2:])}")
    # c_k per arm with cluster bootstrap
    out={'js':JS,'arms':{},'meta':{'dp_theta':1/1024,'L':16,'nboot':NBOOT,'seed':RNG_SEED}}
    for J in JS:
        rows=arms[J]
        st=arm_stats(rows, J)
        A=st['total_additions']
        ck={}
        for k in (1,2,3,4):
            c=st['events_by_lag'][2*k]
            point=2*(J**k)*c/A
            # bootstrap
            n=len(rows); rng2=random.Random(RNG_SEED+J*10+k)
            bs=[]
            for _ in range(NBOOT):
                idx=[rng2.randrange(n) for _ in range(n)]
                Ab=sum(rows[i]['adds'] for i in idx)
                cb=0
                for i in idx:
                    cb+=rows[i]['lags'][2*k-2]
                bs.append(2*(J**k)*cb/Ab)
            bs.sort()
            lo=bs[int(0.025*NBOOT)]; hi=bs[int(0.975*NBOOT)-1]
            ck[k]={'count':c,'expected_c1_model':None,'c_k':point,'ci95':[lo,hi]}
        st['c']=ck
        out['arms'][str(J)]=st
    # log-log slope of rate(2k) vs J for k=1,2 over all arms
    import statistics
    slopes={}
    for k in (1,2):
        xs=[log(J) for J in JS]
        # bootstrap over clusters pooled across arms (independent bootstrap per arm, resample jointly by cluster index)
        pts=[]
        for J in JS:
            st=out['arms'][str(J)]
            pts.append((log(J), log(st['rates'][str(2*k)])))
        # OLS
        n=len(pts); mx=sum(x for x,_ in pts)/n; my=sum(p[1] for p in pts)/n
        sxy=sum((p[0]-mx)*(p[1]-my) for p in pts); sxx=sum((p[0]-mx)**2 for p in pts)
        slope=sxy/sxx
        slopes[k]={'slope':slope,'predicted':-k}
        # CI by Poisson parametric bootstrap on the event counts (adds fixed)
        rng3=random.Random(RNG_SEED+777+k)
        sb=[]
        for _ in range(NBOOT):
            p2=[]
            for J in JS:
                st2=out['arms'][str(J)]
                lam=st2['events_by_lag'][2*k]
                cb=_poisson(lam, rng3)
                Ab=st2['total_additions']
                p2.append((log(J), log(cb/Ab) if cb>0 else None))
            if any(q[1] is None for q in p2): continue
            nn=len(p2); mx=sum(q[0] for q in p2)/nn; my=sum(q[1] for q in p2)/nn
            sxy=sum((q[0]-mx)*(q[1]-my) for q in p2); sxx=sum((q[0]-mx)**2 for q in p2)
            if sxx>0: sb.append(sxy/sxx)
        sb.sort()
        slopes[k]['ci95']=[sb[int(0.025*NBOOT)], sb[int(0.975*NBOOT)-1]]
    out['slopes']=slopes
    json.dump(out, open(f'{RES}/r51_results.json','w'), indent=1)
    print("slopes:", json.dumps(slopes))
    for J in JS:
        st=out['arms'][str(J)]
        print(J, {k:round(v['c_k'],4) for k,v in st['c'].items()}, 'counts', [st['events_by_lag'][2] , st['events_by_lag'][4], st['events_by_lag'][6], st['events_by_lag'][8]])
    print("LASTLINE:"+json.dumps({'slopes':{str(k):round(slopes[k]['slope'],3) for k in slopes},
          'c1_at_64':round(out['arms']['64']['c'][1]['c_k'],4),
          'c2_at_64':round(out['arms']['64']['c'][2]['c_k'],4)}))

if __name__=='__main__':
    main()
