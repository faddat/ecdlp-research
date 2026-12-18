import sys, time
from functools import lru_cache
def central(r,T):
    @lru_cache(None)
    def V(held,S,t):
        # held: tuple of forms (a,b) with a+b*n; S: frozenset of consistent n; t: queries left
        if len(S)<=1 or t==0: return 1 if S else 0
        best=1; seen=set()
        for i in range(len(held)):
            for j in range(i,len(held)):
                for sgn in (1,-1):
                    if sgn==-1 and i==j: continue
                    for (ui,vi) in ((i,j),(j,i)) if sgn==-1 and i!=j else ((i,j),):
                        u,v=held[ui],held[vi]
                        w=((u[0]+sgn*v[0])%r,(u[1]+sgn*v[1])%r)
                        if w in held or w in seen: continue
                        seen.add(w)
                        groups={}
                        for n in S:
                            pat=frozenset(k for k,f in enumerate(held) if (w[0]-f[0]+(w[1]-f[1])*n)%r==0)
                            groups.setdefault(pat,[]).append(n)
                        tot=sum(V(held+(w,),frozenset(g),t-1) for g in groups.values())
                        if tot>best: best=tot
        return best
    # free initial comparison of P and Q labels: both held by one party
    held=((1,0),(0,1)); S=frozenset(range(r))
    g={}
    for n in S: g.setdefault(frozenset([0]) if (1-0+(0-1)*n)%r==0 else frozenset(),[]).append(n)
    return sum(V(held,frozenset(x),T) for x in g.values())
if __name__=="__main__":
    r=int(sys.argv[1]);Tm=int(sys.argv[2]);t0=time.time()
    print(r,[central(r,T) for T in range(Tm+1)],round(time.time()-t0,1))
