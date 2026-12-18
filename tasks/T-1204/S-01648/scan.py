import subprocess, json, sys, math, time
mode=int(sys.argv[1]); Ws=list(map(int,sys.argv[2].split(',')))
res={}
for W in Ws:
    lb=math.ceil(2*math.sqrt(W)) if mode==0 else math.ceil(math.sqrt(2*W))
    t0=time.time(); tot=lb
    while True:
        hit=None; allnodes=0
        for na in range(1,tot):
            nb=tot-na
            o=json.loads(subprocess.run(["./symdfs",str(W),str(W),str(mode),str(na),str(nb)],capture_output=True,text=True).stdout)
            allnodes+=o["nodes"]
            if o["found"]: hit=o; break
        print(W,"tot",tot,"found" if hit else "none",allnodes,round(time.time()-t0,1),hit and (hit["A"],hit["B"]),flush=True)
        if hit: res[W]=dict(tot=tot,lb=lb,A=hit["A"],B=hit["B"],R=W); break
        tot+=1
    json.dump(res,open(f"res_dfs_{mode}.json","w"))
