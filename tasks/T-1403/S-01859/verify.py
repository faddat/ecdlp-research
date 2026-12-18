"""T-1403 verifier (stdlib): re-checks every logged solve and recomputes all statistics from results36/40/44.json.
For each instance: curve y^2=x^3+b over F_p (p%3==1, j=0), prime group order r (checked [r]P=O, r prime), claimed log n: [found]P == [n]P
by exact affine arithmetic. T_detect = group additions (all walkers) when the solving DP collision is processed; T_coll = index of the first
repeated point among all visited points (instrumented exact birthday time). Ideal law: P(T>t sqrt r)=exp(-t^2/2)."""
import json, math, random, statistics as st, time
def isprime(n):
    if n<2: return False
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n%a==0: return n==a
    d=n-1;s=0
    while d%2==0:d//=2;s+=1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x=pow(a,d,n)
        if x in (1,n-1):continue
        for _ in range(s-1):
            x=x*x%n
            if x==n-1:break
        else:return False
    return True
def add(P,Q,p):
    if P is None:return Q
    if Q is None:return P
    if P[0]==Q[0]:
        if (P[1]+Q[1])%p==0:return None
        l=3*P[0]**2*pow(2*P[1],-1,p)%p
    else:l=(Q[1]-P[1])*pow(Q[0]-P[0],-1,p)%p
    x=(l*l-P[0]-Q[0])%p;return (x,(l*(P[0]-x)-P[1])%p)
def mul(k,P,p):
    R=None
    while k:
        if k&1:R=add(R,P,p)
        P=add(P,P,p);k>>=1
    return R
def q(v,f):
    s=sorted(v); i=f*(len(s)-1); lo=int(i); hi=min(lo+1,len(s)-1); return s[lo]+(s[hi]-s[lo])*(i-lo)
def ks(v):
    s=sorted(v);n=len(s);D=0.0
    for i,x in enumerate(s):
        F=1-math.exp(-x*x/2); D=max(D,abs(F-i/n),abs((i+1)/n-F))
    lam=(math.sqrt(n)+0.12+0.11/math.sqrt(n))*D
    pv=2*sum((-1)**(k-1)*math.exp(-2*k*k*lam*lam) for k in range(1,101)); return D,max(0.0,min(1.0,pv))
def boot(v,fn,rng,B=1000):
    n=len(v);xs=sorted(fn([v[rng.randrange(n)] for _ in range(n)]) for _ in range(B)); return xs[int(0.025*B)],xs[int(0.975*B)]
def wilson(k,n,z=1.96):
    ph=k/n;d=1+z*z/n;c=ph+z*z/(2*n);h=z*math.sqrt(ph*(1-ph)/n+z*z/(4*n*n));return (c-h)/d,(c+h)/d
def main():
    t0=time.time();out={"sizes":{}};rng=random.Random(2024);curves=set();alld=[];allc=[]
    for bits in (36,40,44):
        J=json.load(open("results%d.json"%bits));rows=[]
        for c in J["curves"]:
            for n,found,ok,td,tc,dps,us,cy in c["inst"]:
                rows.append({"p":c["p"],"b":c["b"],"r":c["r"],"Px":c["P"][0],"Py":c["P"][1],"dpbits":c["dpbits"],"n":n,"found":found,"ok":ok,"t_detect":td,"t_coll":tc,"dps":dps,"useless":us,"cyc_restarts":cy})
        bad=0
        for d in rows:
            key=(d["p"],d["b"],d["r"])
            if key not in curves:
                curves.add(key);p,r=d["p"],d["r"];P=(d["Px"],d["Py"])
                assert isprime(p) and p%3==1 and isprime(r) and (P[1]**2-P[0]**3-d["b"])%p==0 and mul(r,P,p) is None and p.bit_length()==bits
            P=(d["Px"],d["Py"]);p=d["p"]
            bad+=0 if (d["ok"]==1 and d["found"]==d["n"] and mul(d["found"],P,p)==mul(d["n"],P,p) and mul(d["n"],P,p) is not None) else 1
        sq=[math.sqrt(d["r"]) for d in rows]
        T=[d["t_detect"]/s for d,s in zip(rows,sq)];C=[d["t_coll"]/s for d,s in zip(rows,sq)]
        ov=[(d["t_detect"]-d["t_coll"])/d["t_detect"] for d in rows]
        res={"n":len(rows),"curves":len({(d["p"],d["b"]) for d in rows}),"verify_failures":bad,"dpbits":rows[0]["dpbits"],"useless_dp_hits":sum(d["useless"] for d in rows),
             "cycle_restarts":sum(d["cyc_restarts"] for d in rows),"mean_dps":round(st.mean(d["dps"] for d in rows),1)}
        for name,v in (("solve",T),("coll",C)):
            r={}
            for sn,fn in (("mean",lambda x:sum(x)/len(x)),("median",lambda x:q(x,.5)),("p90",lambda x:q(x,.9)),("p99",lambda x:q(x,.99))):
                lo,hi=boot(v,fn,rng); r[sn]=[round(fn(v),3),round(lo,3),round(hi,3)]
            D,pv=ks(v); r["ks_D"]=round(D,4);r["ks_p"]=round(pv,4)
            kk=sum(x>=2.385 for x in v);lo,hi=wilson(kk,len(v));r["tail_ge_2.385"]=[kk,round(kk/len(v),4),round(lo,4),round(hi,4)]
            res[name]=r
        res["overhead_share_mean"]=round(st.mean(ov),4);res["overhead_share_max"]=round(max(ov),4)
        res["mean_extra_steps_over_sqrt_r"]=round(st.mean(a-b for a,b in zip(T,C)),4)
        out["sizes"][str(bits)]=res;alld+=T;allc+=C
    D,pv=ks(allc);out["pooled_coll_ks"]=[round(D,4),round(pv,4)];D,pv=ks(alld);out["pooled_solve_ks"]=[round(D,4),round(pv,4)]
    out["pooled_n"]=len(alld);out["ideal"]={"mean":round(math.sqrt(math.pi/2),4),"median":round(math.sqrt(2*math.log(2)),4),"p90":round(math.sqrt(2*math.log(10)),4),"p99":round(math.sqrt(2*math.log(100)),4),"tail_ge_2.385":round(math.exp(-2.385**2/2),4)}
    out["all_verified"]=all(s["verify_failures"]==0 for s in out["sizes"].values()) and all(s["n"]>=200 for s in out["sizes"].values())
    out["seconds"]=round(time.time()-t0,1);print(json.dumps(out))
main()
