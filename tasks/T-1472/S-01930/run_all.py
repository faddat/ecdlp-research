import json,subprocess,sys,math,resource
from concurrent.futures import ThreadPoolExecutor
CUR={b:json.load(open("curves%d.json"%b)) for b in (36,40,44)}
def sqrt_med(b):
    rs=sorted(c["r"] for c in CUR[b]);return math.isqrt(rs[len(rs)//2])
def dpb(b): return int(math.log2(sqrt_med(b)))-10
CK=(0,256,64,16,4,1)           # checkpoint interval = sqrt(r_med)/CK additions; 0 = none
MT=(0.5,2,8)                   # mean additions between crashes = MT x sqrt(r_med)
def cells(b):
    s=sqrt_med(b);out=[("free",0,0)]
    for m in MT:
        for k in CK: out.append(("m%s"%m,(s//k if k else 0),int(m*s)))
    return out
if __name__=="__main__":
    jobs=[(b,ci,i) for b in (44,40,36) for ci in range(len(cells(b))) for i in range(10)]
    def job(a):
        b,ci,i=a;c=CUR[b][i];name,ck,mt=cells(b)[ci];seed=1000*b+i+1   # same seed => same n, jump table, walker stream, crash stream across all cells of this curve
        o=subprocess.run(["./rho6",str(c["p"]),str(c["a"]),str(c["b"]),str(c["r"]),str(c["P"][0]),str(c["P"][1]),"10",str(seed),str(dpb(b)),str(ck),str(mt)],capture_output=True,text=True)
        assert not o.stderr,o.stderr
        return [dict(json.loads(l),bits=b,cell=ci,rate=name,ck=ck,mtbc=mt,curve=i,inst=k) for k,l in enumerate(o.stdout.splitlines())]
    with ThreadPoolExecutor(int(sys.argv[1]) if len(sys.argv)>1 else 8) as ex: res=[x for rs in ex.map(job,jobs) for x in rs]
    json.dump(res,open("raw.json","w"),separators=(",",":"));print(len(res),all(r["ok"] for r in res))
