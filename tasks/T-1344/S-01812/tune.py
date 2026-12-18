import json,subprocess,sys,itertools,math
from concurrent.futures import ThreadPoolExecutor
cs=json.load(open('curves.json'))
def run(ci,pat,L,ns,seed,mr,dpb,nw,ft,fw,esc=1,lenf=40,gm=0):
    c=cs[ci]
    a=[c['p'],c['b'],c['r'],c['P'][0],c['P'][1],c['omega'],c['lam'],pat,L,ns,seed,mr,dpb,nw,ft,fw,esc,lenf,gm]
    out=subprocess.run(['./glv']+[str(x) for x in a],capture_output=True,text=True)
    rows=[json.loads(l) for l in out.stdout.splitlines() if l.strip()]
    return rows
def stat(rows):
    v=[r['ops']/math.sqrt(r['W']) for r in rows]
    ok=sum(r['ok'] for r in rows)
    m=sum(v)/len(v); sd=(sum((x-m)**2 for x in v)/(len(v)-1))**.5
    return m, sd/len(v)**.5, ok, len(rows)
if __name__=="__main__":
    ci=int(sys.argv[1]); L=int(sys.argv[2]); ns=int(sys.argv[3])
    jobs=[]
    for pat in (0,1,2,3):
        for mr in (0.5,1,2,4):
            for ft in (0.5,1.0):
                jobs.append((pat,mr,ft))
    def f(j):
        pat,mr,ft=j
        return j, stat(run(ci,pat,L,ns,7,mr,0,32,ft,ft))
    with ThreadPoolExecutor(8) as ex:
        for j,s in ex.map(f,jobs):
            print(j,"mean %.3f +-%.3f ok %d/%d"%s,flush=True)
