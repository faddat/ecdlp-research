"""T-1418 verifier (stdlib): exact transition structure of the r-adding walk on G6 / G2 orbit classes of j=0 prime-order curves.
Chain: state = class of a in Z/r under G6=<-1,lambda> (G2=<-1>) plus the class {0}; from the class with canonical rep rho (min of the images),
jump index i uniform in 0..s-1, next state = class(rho+m_i mod r), m = random.Random(seed).sample(range(1,r),s), seed=100000*curve+1000*s+k.
Recomputed here: curve certification (p,r prime, [r]P=O, lambda from phi(P)=[lambda]P), and for sample sets (k<SAMP) in every cell: stationary law,
N_eff=1/sum pi^2, |lambda_2| (deflated power iteration), exact TV mixing time from 24 evenly spaced starts, deterministic-walk collision statistics.
All 480 stored instances are aggregated into per-cell means with 95% confidence intervals and correlations."""
import json, math, random, statistics as st, time
SAMP=2
def isprime(n): return n>1 and all(n%q for q in range(2,int(n**.5)+1))
def add(P,Q,p):
    if P is None: return Q
    if Q is None: return P
    if P[0]==Q[0]:
        if (P[1]+Q[1])%p==0: return None
        l=3*P[0]**2*pow(2*P[1],-1,p)%p
    else: l=(Q[1]-P[1])*pow(Q[0]-P[0],-1,p)%p
    x=(l*l-P[0]-Q[0])%p; return (x,(l*(P[0]-x)-P[1])%p)
def mul(k,P,p):
    R=None
    while k:
        if k&1: R=add(R,P,p)
        P=add(P,P,p);k>>=1
    return R
def classes(r,lam,group):
    l2=lam*lam%r
    rep=[0]*r
    for a in range(1,r):
        ims=[a,r-a] if group==2 else [a,lam*a%r,l2*a%r,r-a,(r-lam*a%r)%r,(r-l2*a%r)%r]
        rep[a]=min(ims)
    reps=sorted(set(rep[1:])); mp={v:i for i,v in enumerate(reps)}
    idx=[0]*r
    for a in range(1,r): idx[a]=mp[rep[a]]
    idx[0]=len(reps); return reps+[0],idx,rep
def succ(allreps,idx,r,m): return [[idx[(a+x)%r] for x in m] for a in allreps]
def push(J,u,s):
    n=len(J);v=[0.0]*n
    for i in range(n):
        ui=u[i]/s
        if ui:
            for j in J[i]: v[j]+=ui
    return v
def stationary(J,s):
    n=len(J);u=[1.0/n]*n
    for _ in range(5000):
        v=push(J,u,s);v=[0.5*a+0.5*b for a,b in zip(u,v)]
        d=sum(abs(a-b) for a,b in zip(u,v));u=v
        if d<1e-15: break
    t=sum(u);return [x/t for x in u]
def lam2_power(J,pi,s,seed=1,T=130,win=50):
    n=len(J);rng=random.Random(seed);v=[rng.gauss(0,1) for _ in range(n)];norms=[]
    for _ in range(T):
        w=push(J,v,s);sv=sum(v);w=[a-b*sv for a,b in zip(w,pi)]
        nm=math.sqrt(sum(a*a for a in w));norms.append(nm);v=[a/nm for a in w]
    lg=sum(math.log(x) for x in norms[-win:])/win;return math.exp(lg)
def tmix(J,pi,s,nst=24,eps=0.25):
    n=len(J);step=max(1,n//nst);starts=list(range(0,n,step))[:nst];X=[]
    for a in starts: x=[0.0]*n;x[a]=1.0;X.append(x)
    for t in range(1,3000):
        X=[push(J,x,s) for x in X]
        if max(0.5*sum(abs(a-b) for a,b in zip(x,pi)) for x in X)<=eps: return t
def collisions(allreps,rep,r,m,s,starts,seed):
    rng=random.Random(seed);pool=allreps[:-1];out=[]
    for _ in range(starts):
        a=rng.choice(pool);seen={};t=0
        while a not in seen:
            seen[a]=t;a=rep[(a+m[((a*2654435761)>>7)%s])%r];t+=1
        out.append((t,t-seen[a]))
    return out
def rm_short(n,N=4000,seed=5):
    rng=random.Random(seed*1000003+n);cnt=0;L=0
    for _ in range(N):
        mp={};a=rng.randrange(n);seen={};t=0
        while a not in seen:
            seen[a]=t
            if a not in mp: mp[a]=rng.randrange(n)
            a=mp[a];t+=1
        cnt+=(t-seen[a])<=6;L+=t
    return [round(cnt/N,3),round(L/N/math.sqrt(math.pi*n/2),3)]
def ci95(v):
    n=len(v);t=2.0227 if n==40 else 2.0;h=t*st.stdev(v)/math.sqrt(n);return [round(st.mean(v),3),round(h,3)]
def corr(a,b):
    ma,mb=st.mean(a),st.mean(b);sa=math.sqrt(sum((x-ma)**2 for x in a));sb=math.sqrt(sum((x-mb)**2 for x in b));return sum((x-ma)*(y-mb) for x,y in zip(a,b))/(sa*sb)
def main():
    t0=time.time();curves=json.load(open("curves.json"));D=json.load(open("results.json"));rows=D["rows"];out={}
    for c in curves:
        p,b,r,P,beta,lam=c["p"],c["b"],c["r"],tuple(c["P"]),c["beta"],c["lam"]
        assert isprime(p) and isprime(r) and r%3==1 and (P[1]**2-P[0]**3-b)%p==0 and mul(r,P,p) is None and abs(p+1-r)<=2*math.isqrt(p)+1
        assert pow(beta,3,p)==1 and beta!=1 and (lam*lam+lam+1)%r==0 and mul(lam,P,p)==(beta*P[0]%p,P[1])
    out["curves_certified"]=len(curves);out["r"]=[c["r"] for c in curves]
    # recompute sample
    bad=0;checked=0;maxdl=0.0;cache={}
    for ci,c in enumerate(curves):
        r,lam=c["r"],c["lam"]
        for g in (6,2): cache[(ci,g)]=classes(r,lam,g)
    for ci,s,k,g6,g2,rd in rows:
        if k>=SAMP: continue
        r=curves[ci]["r"];seed=100000*ci+1000*s+k;m=random.Random(seed).sample(range(1,r),s)
        for g,stored in ((6,g6),(2,g2)):
            allreps,idx,rep=cache[(ci,g)];J=succ(allreps,idx,r,m);n=len(allreps)
            pi=stationary(J,s);neff=1/sum(x*x for x in pi);l2=lam2_power(J,pi,s)
            cl=collisions(allreps,rep,r,m,s,200,seed+g);cm=sum(a for a,b in cl)/200;sc=sum(1 for a,b in cl if b<=6)/200
            checked+=1;maxdl=max(maxdl,abs(l2-stored[1]))
            ok=n==stored[0] and abs(neff-stored[2])<1e-2 and abs(l2-stored[1])<0.05 and abs(cm-stored[5])<1e-2 and abs(sc-stored[6])<1e-9
            if (g==6 or n<=1300) and s<=32 and k==0: ok=ok and tmix(J,pi,s)==stored[4]
            bad+=0 if ok else 1
    out["recomputed_instances"]=checked;out["recompute_mismatches"]=bad;out["max_lam2_power_vs_stored"]=round(maxdl,4)
    # aggregates
    cells={}
    for ci,s,k,g6,g2,rd in rows: cells.setdefault((ci,s),[]).append((g6,g2,rd))
    tab=[]
    for (ci,s),L in sorted(cells.items()):
        n6,n2=L[0][0][0],L[0][1][0]
        e=lambda f:[f(x) for x in L]
        tab.append({"r":curves[ci]["r"],"s":s,"sets":len(L),"lam2_G6":ci95(e(lambda x:x[0][1])),"lam2_G2":ci95(e(lambda x:x[1][1])),"lam2_rand_sout":ci95(e(lambda x:x[2][0])),
          "tmix_G6":ci95(e(lambda x:x[0][4])),"tmix_G2":ci95(e(lambda x:x[1][4])),"neff_over_n_G6":ci95(e(lambda x:x[0][2]/n6)),
          "coll_over_ideal_G6":ci95(e(lambda x:x[0][5]/math.sqrt(math.pi*n6/2))),"coll_over_ideal_G2":ci95(e(lambda x:x[1][5]/math.sqrt(math.pi*n2/2))),
          "short_cycle_G6":ci95(e(lambda x:x[0][6])),"short_cycle_G2":ci95(e(lambda x:x[1][6])),"lam2_ratio_G2_over_G6":round(st.mean(e(lambda x:x[1][1]))/st.mean(e(lambda x:x[0][1])),3)})
    out["cells"]=tab
    out["random_mapping_baseline_[short_cycle_share,length_ratio]_by_n"]={str(n):rm_short(n) for n in sorted({x[3][0] for x in rows}|{x[4][0] for x in rows})}
    for g,gi in (("G6",3),("G2",4)):
        out["short_cycle_excess_over_random_mapping_"+g]=round(st.mean(x[gi][6]-rm_short(x[gi][0],800)[0] for x in rows[::7]),3)
    out["min_sets_per_cell"]=min(c["sets"] for c in tab)
    for g,gi in (("G6",3),("G2",4)):
        out["pooled_corr_lam2_vs_coll_ratio_"+g]=round(corr([x[gi][1] for x in rows],[x[gi][5]/math.sqrt(math.pi*x[gi][0]/2) for x in rows]),3)
        out["within_cell_corr_range_"+g]=[round(min(corr([x[gi][1] for x in L],[x[gi][5] for x in L]) for L in [[y for y in rows if y[0]==ci and y[1]==s] for ci in range(3) for s in (8,16,32,64)]),3),
                                           round(max(corr([x[gi][1] for x in L],[x[gi][5] for x in L]) for L in [[y for y in rows if y[0]==ci and y[1]==s] for ci in range(3) for s in (8,16,32,64)]),3)]
    out["G6_max_tmix_over_sqrt_n"]=round(max(x[3][4]/math.sqrt(x[3][0]) for x in rows),3)
    out["G6_tmix_minus_gap_estimate_mean"]=round(st.mean(x[3][4]-math.log(4)/(-math.log(x[3][1])) for x in rows),2)
    out["G6_neff_predicted_over_observed_coll_ratio"]=[round(st.mean(math.sqrt(x[3][2]/x[3][0]) for x in rows),3),round(st.mean(x[3][5]/math.sqrt(math.pi*x[3][0]/2) for x in rows),3)]
    out["rand_sout_lam2_times_sqrt_s"]=round(st.mean(x[5][0]*math.sqrt(x[1]) for x in rows),3)
    out["ok"]=bad==0 and out["min_sets_per_cell"]>=20
    out["seconds"]=round(time.time()-t0,1);print(json.dumps(out))
main()
