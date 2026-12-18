import json,subprocess,sys,math
from concurrent.futures import ThreadPoolExecutor
CUR={b:json.load(open("curves%d.json"%b)) for b in (36,40,44)}
BS=(0,64,256,1024,4096)
def dens(b):
    rs=sorted(c["r"] for c in CUR[b]);f=int(math.log2(math.sqrt(rs[len(rs)//2])))
    return {"A":f-13,"B":f-10}
if __name__=="__main__":
    jobs=[(b,dn,B,i) for b in (36,40,44) for dn in "AB" for B in BS for i in range(10)]
    def job(a):
        b,dn,B,i=a;c=CUR[b][i];d=dens(b)[dn]
        seed=1000*b+100*(dn=="B")*1+10*BS.index(B)+i+1+(100000 if dn=="B" else 0)
        o=subprocess.run(["./rho4",str(c["p"]),str(c["a"]),str(c["b"]),str(c["r"]),str(c["P"][0]),str(c["P"][1]),"10",str(seed),str(d),str(B)],capture_output=True,text=True)
        assert not o.stderr,o.stderr
        return [dict(json.loads(l),bits=b,dens=dn,dpbits=d,B=B,curve=i) for l in o.stdout.splitlines()]
    with ThreadPoolExecutor(int(sys.argv[1]) if len(sys.argv)>1 else 6) as ex: res=[x for rs in ex.map(job,jobs) for x in rs]
    json.dump(res,open("raw.json","w"),separators=(",",":"));print(len(res),all(r["ok"] for r in res))
