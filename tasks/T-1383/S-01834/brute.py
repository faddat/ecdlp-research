import itertools
def run(r,f):
    forms=[(a,b) for a in range(r) for b in range(r)]
    L=[(1,0),(0,1)]
    ev=lambda g,x:(g[0]+g[1]*x)%r
    best=0
    for w in forms:
        def truth(x):
            for g in L:
                if ev(g,x)==ev(w,x): return g
            return None
        pats=[None]+L
        for guesses in itertools.product(range(r),repeat=len(pats)):
            G=dict(zip(pats,guesses)); solved=set()
            for x in range(r):
                ok = G[truth(x)]==x
                if ok and f>0:
                    ok = all(G[p]==x for p in pats)   # adversary may report any valid pattern (one lie)
                if ok: solved.add(x)
            solved.add(1)
            best=max(best,len(solved))
    return best
for r in (5,7,11):
    print(r,[ (f,run(r,f),2+2//(f+1)) for f in (0,1,2)])
