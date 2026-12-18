import sys
from fractions import Fraction
from functools import lru_cache
def solve(r,K):
    pts=[(a,b) for a in range(r) for b in range(r)]
    @lru_cache(None)
    def V(qs,cons,k):
        # qs: tuple of queried points; cons: frozenset of consistent n (all hypotheses equally likely)
        best=1  # guess: 1 of |cons|
        # value counted as number of hypotheses won (integer), later /r
        if len(cons)<=1: return len(cons)
        best=1
        if k==0: return best
        for p in pts:
            if p in qs: continue
            groups={}
            for n in cons:
                c=(p[0]+p[1]*n)%r
                pat=frozenset(q for q in qs if (q[0]+q[1]*n)%r==c)
                groups.setdefault(pat,[]).append(n)
            tot=sum(V(tuple(sorted(qs+(p,))),frozenset(g),k-1) for g in groups.values())
            if tot>best: best=tot
        return best
    return [Fraction(V((),frozenset(range(r)),k),r) for k in range(K+1)]
if __name__=="__main__":
    r=int(sys.argv[1]);K=int(sys.argv[2])
    import time;t=time.time()
    out=solve(r,K)
    print(r,[str(x) for x in out],round(time.time()-t,1))
