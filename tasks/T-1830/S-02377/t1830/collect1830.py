import json, subprocess, math, os, random
from concurrent.futures import ProcessPoolExecutor
SIZES=(32,)
MS=(8,16,32,64)
NS=150
CURVES={b: json.load(open('curves%d.json'%b)) for b in SIZES}
def seed_of(bits,m,s): return (bits*1000003 + m*7919 + s*61) & 0xFFFFFFFF
def maxadds(r,m): return int(40*math.sqrt(r*m)*math.log(8*m))+100000
def one(job):
    bits,m,s = job
    cs = CURVES[bits]
    if isinstance(cs, dict): cs = cs['curves']
    c = cs[s % len(cs)]
    p,a,b,r = c['p'],c['a'],c['b'],c['r']
    P=(c['Px'],c['Py'])
    rng=random.Random(18300000+s*97+m)
    ns=[1+rng.randrange(r-1) for _ in range(m)]
    Qs=[]
    for n in ns:
        Q=mulQ(n,P,p,a); Qs += [Q[0],Q[1]]
    args=['./br',str(p),str(a),str(b),str(r),str(P[0]),str(P[1]),str(m),'64','6','0',str(seed_of(bits,m,s)),str(maxadds(r,m))]+[str(q) for q in Qs]
    out=subprocess.run(args,capture_output=True,text=True,timeout=600)
    t=out.stdout.split()
    if len(t) < 8+m: return None
    rec=[int(v) for v in t[8:8+m]]
    ok=1 if (t[0]=='1' and rec==ns) else 0
    rel,use,rank=int(t[2]),int(t[3]),int(t[4])
    return dict(bits=bits,m=m,s=s,curve=c['p'],r=r,ok=ok,solved=int(t[0]),adds=int(t[1]),
                relations=rel,useless=use,indep=rel-use,rank=rank,
                censored=1 if rank<m else 0, dp_entries=int(t[5]))
def mulQ(n,P,p,a):
    def add(A,B):
        if A is None: return B
        if B is None: return A
        x1,y1=A;x2,y2=B
        if x1==x2:
            if (y1+y2)%p==0: return None
            lam=(3*x1*x1+a)*pow(2*y1,-1,p)%p
        else:
            lam=(y2-y1)*pow(x2-x1,-1,p)%p
        x3=(lam*lam-x1-x2)%p; return (x3,(lam*(x1-x3)-y1)%p)
    R=None;G=P
    while n:
        if n&1: R=add(R,G)
        G=add(G,G); n>>=1
    return R
def main():
    jobs=[(b,m,s) for b in SIZES for m in MS for s in range(NS)]
    print('jobs',len(jobs),flush=True)
    n=0
    with open('results1830_32.tsv','a') as f, ProcessPoolExecutor(max_workers=6) as ex:
        for i,r in enumerate(ex.map(one, jobs, chunksize=2)):
            if r:
                f.write(json.dumps(r)+'\n'); n+=1
            if (i+1)%100==0: print('done',i+1,'kept',n,flush=True); f.flush()
    print('total',n,flush=True)
if __name__=='__main__':
    main()
