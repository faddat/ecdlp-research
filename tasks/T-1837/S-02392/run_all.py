import json,subprocess,sys
from concurrent.futures import ThreadPoolExecutor
CH=5_000_000_000
PLAN=[(64,50),(48,30),(32,16)]   # J, number of chunks
def job(a):
    J,k=a
    o=subprocess.run(["./cyc",str(J),str(CH),str(10000*J+k)],capture_output=True,text=True)
    d=json.loads(o.stdout); open("chunks.jsonl","a").write(json.dumps(d,separators=(",",":"))+"\n"); return d
if __name__=="__main__":
    jobs=[(J,k) for k in range(60) for J,n in PLAN if k<n]
    with ThreadPoolExecutor(int(sys.argv[1])) as ex: out=list(ex.map(job,jobs))
    print(len(out))
