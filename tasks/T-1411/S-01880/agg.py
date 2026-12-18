import json, math, random, sys, collections, statistics as st
def load(fn):
    inst=json.load(open("instances.json")); rows=[]
    for fnm in fn:
        for l in open(fnm):
            t=l.split(); i=int(t[0]); d=inst[i]
            rows.append(dict(idx=i,var=int(t[1]),db=int(t[2]),r=int(t[3]),adds=int(t[4]),esc=int(t[5]),reseeds=int(t[6]),dps=int(t[7]),bad=int(t[8]),secs=float(t[9]),k=int(t[10]),bits=d['bits'],ktrue=d['k']))
    return rows
def boot(f,n,B=2000,seed=1):
    rng=random.Random(seed); vals=[]
    for _ in range(B):
        idx=[rng.randrange(n) for _ in range(n)]
        vals.append(f(idx))
    vals.sort(); return vals[int(0.025*B)],vals[int(0.975*B)]
def summarize(rows):
    out={}
    for bits in (40,44,48):
        R={0:{},1:{}}
        for x in rows:
            if x['bits']==bits: R[x['var']][x['idx']]=x
        ids=sorted(set(R[0])&set(R[1])); n=len(ids)
        if n==0: continue
        a0=[R[0][i]['adds'] for i in ids]; a1=[R[1][i]['adds'] for i in ids]
        s0=[R[0][i]['secs'] for i in ids]; s1=[R[1][i]['secs'] for i in ids]
        r=[R[0][i]['r'] for i in ids]
        ok=all(R[v][i]['k']==R[v][i]['ktrue'] for v in (0,1) for i in ids)
        def mean(x,idx): return sum(x[i] for i in idx)/len(idx)
        res=dict(n=n,all_k_equal_true=ok)
        for v,(a,s) in enumerate(((a0,s0),(a1,s1))):
            res[f"mean_adds_v{v}"]=sum(a)/n
            res[f"mean_adds_over_sqrt_r_v{v}"]=sum(ai/math.sqrt(ri) for ai,ri in zip(a,r))/n
            res[f"ns_per_step_v{v}"]=1e9*sum(s)/sum(a)
            res[f"secs_per_solve_v{v}"]=sum(s)/n
            res[f"ci_adds_v{v}"]=boot(lambda idx: sum(a[i] for i in idx)/len(idx),n)
            res[f"ci_ns_v{v}"]=boot(lambda idx: 1e9*sum(s[i] for i in idx)/sum(a[i] for i in idx),n)
        res["add_speedup"]=res["mean_adds_v0"]/res["mean_adds_v1"]
        res["ci_add_speedup"]=boot(lambda idx: mean(a0,idx)/mean(a1,idx),n)
        res["time_speedup"]=res["secs_per_solve_v0"]/res["secs_per_solve_v1"]
        res["ci_time_speedup"]=boot(lambda idx: mean(s0,idx)/mean(s1,idx),n)
        res["step_cost_ratio"]=res["ns_per_step_v1"]/res["ns_per_step_v0"]
        res["ci_cost_ratio"]=boot(lambda idx:(sum(s1[i] for i in idx)/sum(a1[i] for i in idx))/(sum(s0[i] for i in idx)/sum(a0[i] for i in idx)),n)
        res["escapes_per_solve"]=sum(R[1][i]['esc'] for i in ids)/n; res["escapes_per_100k_adds"]=1e5*sum(R[1][i]['esc'] for i in ids)/sum(a1)
        res["reseeds_per_solve_v0"]=sum(R[0][i]['reseeds'] for i in ids)/n; res["reseeds_per_solve_v1"]=sum(R[1][i]['reseeds'] for i in ids)/n
        res["badcoll"]=sum(R[v][i]['bad'] for v in (0,1) for i in ids)
        res["dp_bits"]=[R[0][ids[0]]['db'],R[1][ids[0]]['db']]
        res["ideal_ratio_sqrt6"]=math.sqrt(6)
        out[bits]=res
    return out
if __name__=="__main__":
    rows=load(sys.argv[1:]); o=summarize(rows)
    json.dump(o,open("summary.json","w"),indent=1)
    for b,r in o.items():
        print(b,"n",r['n'],"ktrue",r['all_k_equal_true'],"adds %.3g/%.3g (÷√r %.3f/%.3f)"%(r['mean_adds_v0'],r['mean_adds_v1'],r['mean_adds_over_sqrt_r_v0'],r['mean_adds_over_sqrt_r_v1']),
              "addspeedup %.3f [%.3f,%.3f]"%(r['add_speedup'],*r['ci_add_speedup']),"ns/step %.1f/%.1f ratio %.3f [%.3f,%.3f]"%(r['ns_per_step_v0'],r['ns_per_step_v1'],r['step_cost_ratio'],*r['ci_cost_ratio']),
              "timespeedup %.3f [%.3f,%.3f]"%(r['time_speedup'],*r['ci_time_speedup']),"esc/solve %.1f (%.1f/1e5)"%(r['escapes_per_solve'],r['escapes_per_100k_adds']),"reseeds",r['reseeds_per_solve_v0'],r['reseeds_per_solve_v1'],"bad",r['badcoll'])
