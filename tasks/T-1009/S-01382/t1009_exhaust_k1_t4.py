import itertools,time,sys
from t1009_explore import pat_count

def run(r):
    # quadratics vanishing at 0, written by coefficients (a,b) for a n^2 + b n
    Q=[(a,b) for a in range(r) for b in range(r)]
    def vals(q): a,b=q; return tuple((a*n*n+b*n)%r for n in range(r))
    V={q:vals(q) for q in Q}
    five=set()
    t0=time.time()
    for comb in itertools.combinations(Q,3):
        if pat_count([V[x] for x in comb],r)==5:
            five.add(tuple(sorted(comb)))
    print('5-pattern triples',len(five),'loadsec',round(time.time()-t0,1),flush=True)
    # orbit canonical under n->u n, output scaling v, and permutation
    unrepped=set(five); reps=[]; seen=set()
    for tri in list(five):
        if tri in seen: continue
        reps.append(tri)
        orbit=set()
        for u in range(1,r):
            for c in range(1,r):
                img=tuple(sorted((a*u*u*c%r,b*u*c%r) for a,b in tri))
                orbit.add(img)
        seen |= orbit
    print('orbits',len(reps),flush=True)
    # all quadratic functions (including nonzero constant at0 after shift? adding k can have any constant c, yes r^3)
    all_q=[tuple((a*n*n+b*n+c)%r for n in range(r)) for a in range(r) for b in range(r) for c in range(r)]
    maxall=0; arg=None
    for ni,tri in enumerate(reps):
        fs=[V[x] for x in tri]
        base=[fs[0][n] for n in range(r)]
        for k in all_q:
            s=pat_count(fs+[k],r)
            if s>maxall: maxall=s; arg=(tri,k); print('new max',maxall,'rep',ni,'time',round(time.time()-t0,1),flush=True)
        if (ni+1)%100==0: print('reps done',ni+1,round(time.time()-t0,1),flush=True)
    print('RESULT r',r,'max_t4_k1',maxall,'arg',arg,'seconds',round(time.time()-t0,1),flush=True)
    return maxall,arg
if __name__=='__main__':
 for r in [11,13]: run(r)
