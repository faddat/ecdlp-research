"""Exact optima of the orbit-equality oracle game (all-M adaptive, number of distinct transcripts) vs Uk.
Route A: memoised DP over (consistent set, ordered handle functions). Route B: plain game-tree search over affine forms.
Pure stdlib; prints the table and a JSON ok line."""
import sys, time, json, itertools
from functools import lru_cache
from math import comb
t0 = time.time()
def mu_group(r,k):
    # subgroup of order k in (Z/r)^*, k | r-1
    assert (r-1)%k==0
    for g in range(2,r):
        if pow(g,(r-1)//k,r)!=1 or k==1: pass
    h=[x for x in range(1,r) if pow(x,k,r)==1]
    assert len(h)==k, (r,k,h)
    return tuple(h)
def solve(r,M,k,t,verbose=False,free=False):
    Z=mu_group(r,k)
    secs=list(itertools.product(range(r),repeat=M)); N=len(secs)
    forms=[(a,)+b for a in range(r) for b in itertools.product(range(r),repeat=M)]
    fv=[tuple((f[0]+sum(c*x for c,x in zip(f[1:],s)))%r for s in secs) for f in forms]
    fvset=list(dict.fromkeys(fv))
    P=tuple([1]*N); Qs=[tuple(s[j] for s in secs) for j in range(M)]
    zeta_tab=[[ (z*v)%r for v in range(r)] for z in Z]
    orb=[frozenset(z*v%r for z in Z) for v in range(r)]   # orbit of w: {z w}; q in orbit of w
    # collision test q==z*w  <=> q in orb[w]
    memo={}
    def V(S,H,tl):
        # S: tuple of indices; H: tuple of handle functions (tuples over ALL secs); tl: remaining queries
        if tl==0: return 1
        key=(S,H,tl)
        if key in memo: return memo[key]
        best=1
        seenparts=set()
        # restriction of handles to S for dedupe of queries
        for q in fvset:
            # answer per secret
            groups={}
            for n in S:
                v=q[n]; a=len(H)
                for i,h in enumerate(H):
                    if v in orb[h[n]]: a=i; break
                groups.setdefault(a,[]).append(n)
            if len(groups)==1 and 0 in groups and len(H)>0 and False: pass
            part=tuple(sorted((a,tuple(g)) for a,g in groups.items()))
            if part in seenparts: continue
            seenparts.add(part)
            if len(groups)==1:
                # no information: only skip when query adds nothing
                a=next(iter(groups))
                if a<len(H): continue   # redundant (collides with a known handle for every n)
            val=0
            for a,g in groups.items():
                val+=V(tuple(g),H+(q,),tl-1)
            if val>best: best=val
        memo[key]=best; return best
    # initial handles revealed
    H0=(P,)+tuple(Qs)
    # initial transcript: sequentially, handle j collides with earlier ones -> apply as queries with no choice
    def start(S,idx,Hc):
        if idx==len(H0): return V(tuple(S),Hc,t)
        q=H0[idx]; groups={}
        for n in S:
            v=q[n]; a=len(Hc)
            for i,h in enumerate(Hc):
                if v in orb[h[n]]: a=i; break
            groups.setdefault(a,[]).append(n)
        return sum(start(g,idx+1,Hc+(q,)) for g in groups.values())
    if free: return V(tuple(range(N)),(),t+M+1)
    return start(list(range(N)),0,())

def optB(r, M, k, t):
    """Independent route: explicit game-tree search over affine forms (no memo, no query dedupe).
    value = max over strategies of the number of distinct final transcripts (each transcript class is solved by one guess)."""
    g = next(x for x in range(2, r) if len({pow(x, e, r) for e in range(1, r)}) == r - 1)   # primitive root
    Z = sorted({pow(g, e * ((r - 1) // k), r) for e in range(k)})
    assert len(Z) == k
    forms = [(a,) + b for a in range(r) for b in itertools.product(range(r), repeat=M)]
    def val(f, n): return (f[0] + sum(c * x for c, x in zip(f[1:], n))) % r
    def first(L, q, n):
        v = val(q, n)
        for i, h in enumerate(L):
            w = val(h, n)
            if any(v == (z * w) % r for z in Z): return i
        return len(L)
    def split(S, L, q):
        d = {}
        for n in S: d.setdefault(first(L, q, n), []).append(n)
        return list(d.values())
    def search(S, L, left):
        if left == 0: return 1
        best = 1
        for q in forms:
            parts = split(S, L, q)
            if len(parts) == 1: continue               # no information (a query that never splits can be dropped)
            best = max(best, sum(search(p, L + [q], left - 1) for p in parts))
        return best
    secs = list(itertools.product(range(r), repeat=M))
    init = [(1,) + (0,) * M] + [(0,) + tuple(1 if i == j else 0 for i in range(M)) for j in range(M)]
    def start(S, idx, L):
        if idx == len(init): return search(S, L, t)
        return sum(start(p, idx + 1, L + [init[idx]]) for p in split(S, L, init[idx]))
    return start(secs, 0, [])

def Uk(k,t,d,m):
    if t==0 or d==0: return 1
    return Uk(k,t-1,d,m+1)+k*m*Uk(k,t-1,d-1,m+1)
CELLS=[]
for r,ks in ((5,(1,2,4)),(7,(1,2,3,6)),(11,(1,2,5,10)),(13,(1,2,3,4,6,12))):
    for k in ks:
        for t in range(0,4):
            if t==3 and r>=11 and k<=3: continue      # slow cells (computed offline: (11,1,1,3)=11, (11,1,2,3)=11, (13,1,1,3)=11, (13,1,2,3)=13, (13,1,3,3)=13)
            CELLS.append((r,1,k,t))
for r,k in ((5,1),(5,2),(5,4),(7,1),(7,2),(7,3),(7,6)):
    for t in range(0,3): CELLS.append((r,2,k,t))
for r,k in ((5,1),(5,2),(7,1),(7,2)):
    for t in range(0,2): CELLS.append((r,3,k,t))
rows=[]; ok=True; nB=0
for c in CELLS:
    r,M,k,t=c; T=t+M+1; v=solve(r,M,k,t)
    u=Uk(k,T,M,0); cap=min(r**M,u)
    if (M==1 and r<=7 and t<=2) or (M==2 and r<=7 and t<=1 and k in (2,6,4)) or (M==1 and r==13 and t<=1):
        b=optB(r,M,k,t); ok&= (b==v); nB+=1
    ok&= v<=cap
    if k==1 and M==1: ok&= v==min(r,1+comb(T,2))
    rows.append((r,M,k,t,T,v,u,cap,"tight" if v==cap else "strict"))
print("  r M  k t T  opt  Uk  min(r^M,Uk)  class")
for x in rows: print("%3d %d %2d %d %d %4d %5d %6d  %s"%x)
first=[x for x in sorted(rows,key=lambda x:(x[3],x[0],x[1],x[2])) if x[8]=="strict"][0]
print("first strict cell (t, r, M, k):", first[3], first[0], first[1], first[2])
print(json.dumps({"ok":bool(ok),"cells":len(rows),"routeB_cells":nB,"tight":sum(1 for x in rows if x[8]=="tight"),"strict":sum(1 for x in rows if x[8]=="strict"),"seconds":round(time.time()-t0,1)}))
