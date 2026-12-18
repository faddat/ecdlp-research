import itertools, functools, sys, time

def solve(r,n,T,q,verbose=False):
    allX=list(itertools.product(range(r), repeat=n))
    # initial equality patterns
    from collections import defaultdict
    pats=defaultdict(list)
    for x in allX:
        key=tuple(tuple(i for i in range(n) if x[i]==x[j]) for j in range(n))
        # canonical partition as frozenset of blocks
        blocks=[]
        seen=set()
        for j in range(n):
            if j in seen: continue
            b=tuple(i for i in range(n) if x[i]==x[j]); blocks.append(b); seen|=set(b)
        pats[frozenset(blocks)].append(x)
    initforms=tuple(tuple(1 if i==j else 0 for i in range(n)) for j in range(n))
    calls=0
    @functools.lru_cache(maxsize=None)
    def V(S, forms, t, qq):
        nonlocal calls
        calls+=1
        if not S: return 0
        if t==0 and qq==0: return 1
        nf=len(forms)
        best=1
        # DL queries
        if qq>0:
            for fi in range(nf):
                f=forms[fi]
                parts=defaultdict(list)
                for x in S:
                    val=sum(f[i]*x[i] for i in range(n))%r
                    parts[val].append(x)
                cand=sum(V(frozenset(v), forms, t, qq-1) for v in parts.values())
                if cand>best: best=cand
        if t>0:
            for i in range(nf):
                for j in range(i,nf):
                    c=tuple((forms[i][k]+forms[j][k])%r for k in range(n))
                    if c in forms: continue
                    parts=defaultdict(list)
                    for x in S:
                        cv=sum(c[k]*x[k] for k in range(n))%r
                        sig=tuple((cv-sum(d[k]*x[k] for k in range(n)))%r==0 for d in forms)
                        parts[sig].append(x)
                    if len(parts)==1 and len(forms)+(1)>=0 and next(iter(parts))==(False,)*nf:
                        # no collision; still might add form for future
                        pass
                    newforms=forms+(c,)
                    cand=sum(V(frozenset(v), newforms, t-1, qq) for v in parts.values())
                    if cand>best: best=cand
        return best
    total=0
    for blocks,S in pats.items():
        total+=V(frozenset(S), initforms, T, q)
    # clear cache (per call local)
    if verbose: print('calls',calls,'cache',V.cache_info())
    return total, len(allX)

if __name__=='__main__':
    for r in [3,5]:
        for q in [1,2]:
            for T in [0,1,2]:
                t0=time.time(); num,den=solve(r,q+1,T,q,True); print(f'r={r} q={q} T={T}: {num}/{den} = {num/den:.4f} ({time.time()-t0:.2f}s)',flush=True)
