import json, math, random, sys, glob, gzip, base64, collections
def boot(f,n,B=1000,seed=1):
    rng=random.Random(seed); v=[]
    for _ in range(B): v.append(f([rng.randrange(n) for _ in range(n)]))
    v.sort(); return (v[int(.025*B)],v[int(.975*B)])
def rows_from(files):
    for fn in files:
        for l in open(fn):
            t=l.split(); yield dict(idx=int(t[0]),P=int(t[1]),d=int(t[2]),r=int(t[3]),stepR=int(t[4]),hops=int(t[5]),maxq=int(t[6]),npk=int(t[7]),stepC=int(t[8]),kR=int(t[9]),kC=int(t[10]),npkC=int(t[11]),deliv=int(t[12]))
def bits_of(idx): return 32 if idx<30 else (36 if idx<60 else 40)
def summarize(rows):
    G=collections.defaultdict(list)
    for x in rows: G[(bits_of(x['idx']),x['P'],x['d'])].append(x)
    out={}
    for key in sorted(G):
        R=sorted(G[key],key=lambda x:x['idx']); n=len(R); P=key[1]
        adds=[P*x['stepR'] for x in R]; steps=[x['stepR'] for x in R]; hops=[x['hops'] for x in R]; mq=[x['maxq'] for x in R]
        stepsC=[x['stepC'] for x in R]; addsC=[P*x['stepC'] for x in R]
        work=[a+h for a,h in zip(adds,hops)]
        m=lambda v,idx: sum(v[i] for i in idx)/len(idx)
        o=dict(n=n,adds=sum(adds)/n,steps=sum(steps)/n,hops=sum(hops)/n,maxq=sum(mq)/n,maxq_max=max(mq),AT=P*sum(steps)/n,work=sum(work)/n,
               adds_ctrl=sum(addsC)/n,steps_ctrl=sum(stepsC)/n,AT_ctrl=P*sum(stepsC)/n,slowdown=sum(steps)/sum(stepsC),dps=sum(x['npk'] for x in R)/n,
               ci_steps=boot(lambda idx:m(steps,idx),n),ci_AT=boot(lambda idx:P*m(steps,idx),n),ci_adds=boot(lambda idx:m(adds,idx),n),
               ci_hops=boot(lambda idx:m(hops,idx),n),ci_work=boot(lambda idx:m(work,idx),n),ci_slow=boot(lambda idx:m(steps,idx)/m(stepsC,idx),n),
               ci_ctrl=boot(lambda idx:m(stepsC,idx),n))
        out["%d|%d|%d"%key]=o
    return out
if __name__=="__main__":
    raw=gzip.decompress(base64.b64decode("".join(open("data.b64").read().split()))).decode().splitlines()
    open("/tmp/_rows_t1498.txt","w").write("\n".join(raw)+"\n"); rows=list(rows_from(["/tmp/_rows_t1498.txt"])); print(len(rows))
    o=summarize(rows); json.dump(o,open("summary.json","w"),indent=1)
    for b in (32,36,40):
        for P in (4,16,64,256):
            ks=[k for k in o if k.startswith("%d|%d|"%(b,P))]
            best=min(ks,key=lambda k:o[k]['AT']); bw=min(ks,key=lambda k:o[k]['work'])
            print(b,P,"AT-opt d",best.split('|')[2],"AT %.3g"%o[best]['AT'],"work-opt d",bw.split('|')[2],"work %.3g"%o[bw]['work'],"| steps/d:",[(k.split('|')[2],round(o[k]['steps'])) for k in ks])
