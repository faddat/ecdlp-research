import subprocess, math, json, sys
primes=[3,5,7,11,13,17,19,23,29,31,37,41,43,47]
mode=int(sys.argv[1]); out={}
for r in primes:
    lb=math.ceil((1+math.sqrt(8*r+1 if mode==0 else 8*r-7))/2)
    t=lb
    while True:
        o=subprocess.run(["./search",str(r),str(t),str(mode),"3000000000"],capture_output=True,text=True,timeout=1500).stdout.split("\n")
        print(r,t,o[0],o[1][:200] if len(o)>1 else "",flush=True)
        if "found=1" in o[0]:
            out[r]=dict(T=t,LBpair=lb,cert=o[1]); break
        if "found=-1" in o[0]: out[r]=dict(T=None,unsolved_at=t,LBpair=lb); break
        t+=1
    json.dump(out,open(f"tstar_mode{mode}.json","w"))
