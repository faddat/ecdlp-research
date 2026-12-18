import json, math, random, sys, gzip, collections, base64
def rows_iter():
    raw=gzip.decompress(base64.b64decode("".join(open("results.b64").read().split())))
    return raw.decode().splitlines()
def boot(f,n,B=2000,seed=1):
    rng=random.Random(seed); v=[]
    for _ in range(B): v.append(f([rng.randrange(n) for _ in range(n)]))
    v.sort(); return (v[int(.025*B)],v[int(.975*B)])
def load():
    I=json.load(open("inst_min.json")); C=I["curves"]; rows=[]
    for l in rows_iter():
        t=l.split(); i=int(t[0]); c=C[I["inst"][i][0]]
        rows.append(dict(idx=i,var=int(t[1]),njl=int(t[2]),esc=int(t[3]),adds=int(t[4]),cyc=int(t[5]),reseeds=int(t[6]),secs=float(t[7]),k=int(t[8]),bits=c['bits'],r=c['r'],ktrue=I["inst"][i][1]))
    return rows
def summarize(rows):
    G=collections.defaultdict(lambda:{0:{},1:{}})
    for x in rows: G[(x['bits'],x['njl'],x['esc'])][x['var']][x['idx']]=x
    out={}
    for key in sorted(G):
        R=G[key]; ids=sorted(set(R[0])&set(R[1])); n=len(ids)
        a0=[R[0][i]['adds'] for i in ids]; a1=[R[1][i]['adds'] for i in ids]
        s0=[R[0][i]['secs'] for i in ids]; s1=[R[1][i]['secs'] for i in ids]; r=[R[0][i]['r'] for i in ids]
        m=lambda x,idx: sum(x[i] for i in idx)/len(idx)
        out["%d|%d|%d"%key]=dict(n=n,censored_plain=sum(1 for i in ids if R[0][i]['k']<0),censored_neg=sum(1 for i in ids if R[1][i]['k']<0),
          k_ok_uncensored=all(R[v][i]['k']==R[v][i]['ktrue'] for v in (0,1) for i in ids if R[v][i]['k']>=0),
          rt0=sum(a/math.sqrt(q) for a,q in zip(a0,r))/n,rt1=sum(a/math.sqrt(q) for a,q in zip(a1,r))/n,
          speedup=sum(a0)/sum(a1),ci=boot(lambda idx:m(a0,idx)/m(a1,idx),n),
          ns0=1e9*sum(s0)/sum(a0),ns1=1e9*sum(s1)/sum(a1),
          cyc_per_1e5=1e5*sum(R[1][i]['cyc'] for i in ids)/sum(a1),reseeds1=sum(R[1][i]['reseeds'] for i in ids)/n,
          time_speedup=sum(s0)/sum(s1),ci_t=boot(lambda idx:m(s0,idx)/m(s1,idx),n))
    return out
if __name__=="__main__":
    o=summarize(load()); json.dump(o,open("summary.json","w"),indent=1)
    for k,v in o.items():
        print(k,"n",v['n'],"cens",v['censored_plain'],v['censored_neg'],"rt %.3f/%.3f"%(v['rt0'],v['rt1']),"speedup %.3f [%.3f,%.3f]"%(v['speedup'],*v['ci']),"ns %.0f/%.0f"%(v['ns0'],v['ns1']),"cyc/1e5 %.1f"%v['cyc_per_1e5'],"reseeds %.1f"%v['reseeds1'],"tsp %.3f [%.3f,%.3f]"%(v['time_speedup'],*v['ci_t']))
