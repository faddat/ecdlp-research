import sys, json
def run(r,t):
    forms=[tuple((a+b*n)%r for n in range(r)) for a in range(r) for b in range(r)]
    forms=sorted(set(forms))
    def V(S,hist,i):
        if not S: return 0
        if i==t: return 1
        best=0
        # prune: only the forms that split S differently matter
        seen=set()
        for p in forms:
            key=tuple(p[n] for n in S), tuple(tuple(h[n] for n in S) for h in hist)
            # dedupe by pattern over S: equality with earlier answers and within-S structure irrelevant beyond pattern
            sig=tuple(tuple(p[n]==h[n] for n in S) for h in hist)
            if sig in seen and True: 
                continue
            seen.add(sig)
            groups={}
            for n in S:
                groups.setdefault(tuple(p[n]==h[n] for h in hist),[]).append(n)
            tot=0
            for g in groups.values():
                tot+=V(tuple(g),hist+(p,),i+1)
            best=max(best,tot)
        return best
    return V(tuple(range(r)),(),0)
res={}
T=int(sys.argv[1])
for r in map(int,sys.argv[2:]):
    for t in range(1,T+1):
        v=run(r,t); b=t*(t-1)//2+1
        res[f"{r},{t}"]=[v,b,min(r,b)]; print(r,t,v,b,"OK" if v<=b else "VIOLATION",flush=True)
json.dump(res,open("exh_%s.json"%"_".join(sys.argv[2:]),"w"))
