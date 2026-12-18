# delta_max(m): sup over down-closed finite S in N^2 of  sum k(i,j) / sum (i+j),  k=min(m, floor(min(i,j)/2))
# (HG exponent: sum_S [delta(i+j) - k(i,j)] < 0). Exact via Dinkelbach + max-weight closure (min cut) on [0,L)^2.
import sys
from fractions import Fraction
def kk(i,j,m): return min(m,min(i,j)//2)
def closure_min(delta,L,m):
    """min over down-closed S subset [0,L)^2 of sum w, w=delta*(i+j)-k. Returns (value,S). Project-selection min cut."""
    # node (i,j) in S requires (i-1,j),(i,j-1) in S. weights w; min total weight = -max profit with profit=-w.
    import collections
    n=L*L; src=n; snk=n+1
    cap=collections.defaultdict(lambda: collections.defaultdict(Fraction))
    INF=Fraction(10**18)
    idx=lambda i,j:i*L+j
    pos=Fraction(0)
    for i in range(L):
        for j in range(L):
            w=delta*(i+j)-kk(i,j,m); p=-w
            if p>0: cap[src][idx(i,j)]+=p; pos+=p
            elif p<0: cap[idx(i,j)][snk]+=-p
            if i>0: cap[idx(i,j)][idx(i-1,j)]+=INF
            if j>0: cap[idx(i,j)][idx(i,j-1)]+=INF
    # Dinic-free simple Edmonds-Karp with BFS (graph small)
    res={u:dict(v) for u,v in cap.items()}
    for u in list(res):
        for v in list(res[u]): res.setdefault(v,{}).setdefault(u,Fraction(0))
    flow=Fraction(0)
    while True:
        par={src:None};q=[src]
        for u in q:
            for v,c in res.get(u,{}).items():
                if c>0 and v not in par: par[v]=u;q.append(v)
            if snk in par:break
        if snk not in par:break
        v=snk;b=INF
        while par[v] is not None: b=min(b,res[par[v]][v]);v=par[v]
        v=snk
        while par[v] is not None: res[par[v]][v]-=b;res[v][par[v]]+=b;v=par[v]
        flow+=b
    S=[(i,j) for i in range(L) for j in range(L) if idx(i,j) in par]
    return -(pos-flow),S
def dmax(m,L):
    d=Fraction(1,100); best=None
    for _ in range(60):
        val,S=closure_min(d,L,m)
        if val>=0: return d,best
        num=sum(kk(i,j,m) for i,j in S); den=sum(i+j for i,j in S)
        nd=Fraction(num,den); best=S
        if nd<=d: return d,best
        d=nd
    return d,best
if __name__=="__main__":
    L=int(sys.argv[1]); 
    for m in map(int,sys.argv[2:]):
        d,S=dmax(m,L); print(m,L,float(d),d,len(S),max(i for i,j in S)+1,max(j for i,j in S)+1)
