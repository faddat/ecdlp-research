"""T-1392 verifier (pure stdlib). Canonical lift: E~: y^2=x^3+ax+b over Z/p^6 with a,b in [0,p). Points: Q_n=[n]P in E(F_p), lifted by Hensel
with x fixed (integer representative) and y lifted to p^6, independently for every n. K_n=[r]Q~_n in E_1(Z/p^6), t=-x/y, psi(t)=t+(2a/5)t^5 (p>7).
u_n=(psi(t(K_n))/p)/(psi(t(K_P))/p) mod p^5, digits d_0..d_4 base p.  Complete projective (RCB) arithmetic: exact."""
import json, math, random, statistics as st, time, sys
from padic import Lift, isprime, count, leg, sqrtp
def affadd(P,Q,a,p):
    if P is None: return Q
    if Q is None: return P
    if P[0]==Q[0]:
        if (P[1]+Q[1])%p==0: return None
        l=(3*P[0]**2+a)*pow(2*P[1],-1,p)%p
    else: l=(Q[1]-P[1])*pow(Q[0]-P[0],-1,p)%p
    x=(l*l-P[0]-Q[0])%p; return (x,(l*(P[0]-x)-P[1])%p)
def phi(z): return 0.5*(1+math.erf(z/math.sqrt(2)))
def chi2_p(counts,N,k):
    chi=k/N*sum(c*c for c in counts)-N
    mean=k-1; var=2*(k-1)*(N-1)/N
    z=(chi-mean)/math.sqrt(var); return chi,2*min(phi(z),1-phi(z))
def poisson_tv(lam):
    # E TV for Poisson(lam)-count bins: 0.5*E|c-lam|/lam ... (per-bin, sum over p bins / H cancels to this)
    e=0.0;pm=math.exp(-lam);c=0
    while c<60+10*lam:
        e+=pm*abs(c-lam); c+=1; pm*=lam/c
    return 0.5*e/lam
def corr(xs,ys):
    mx=sum(xs)/len(xs);my=sum(ys)/len(ys)
    sx=sum((x-mx)**2 for x in xs);sy=sum((y-my)**2 for y in ys)
    return sum((x-mx)*(y-my) for x,y in zip(xs,ys))/math.sqrt(sx*sy) if sx>0 and sy>0 else 0.0
def run_curve(kind,p,a,b,r,rng):
    assert isprime(p) and p>7 and (4*a**3+27*b*b)%p!=0 and count(p,a,b)==r
    anom=(r==p); assert anom or isprime(r)
    L=Lift(p,a,b); M=L.M
    # additivity test of the exact log on E_1(Z/p^6): random K1,K2 = [r]Q~ ; psi(t(K1+K2)) = psi(t(K1))+psi(t(K2)) mod p^6
    def rand_pt():
        while True:
            x=rng.randrange(p);v=(x**3+a*x+b)%p
            if leg(v,p)==1: return x,sqrtp(v,p)
    add_ok=0;lin_ok=0;trials=0
    for _ in range(12):
        K=[L.mul(r,L.lift_point(*rand_pt())) for _ in range(2)]
        # make the two kernel points have valuation exactly 1 mostly; compare exactness anyway
        S=L.add(K[0],K[1]); assert L.oncurve(S)
        t=[L.t_of(k) for k in K]; ts=L.t_of(S)
        trials+=1
        add_ok+= L.flog(ts)==(L.flog(t[0])+L.flog(t[1]))%M
        lin_ok+= L.flog(ts,True)==(L.flog(t[0],True)+L.flog(t[1],True))%M
    # base point
    while True:
        P=rand_pt(); KP=L.mul(r,L.lift_point(*P)); vP=L.flog(L.t_of(KP))
        if vP%p==0 and vP%(p*p)!=0: break
    kP=vP//p; kinv=pow(kP,-1,p**5)
    digs=[[] for _ in range(5)]; ns=[]; Q=None; d0ok=0
    for n in range(1,r):
        Q=affadd(Q,P,a,p)
        if Q is None: break
        K=L.mul(r,L.lift_point(*Q)); v=L.flog(L.t_of(K)); assert v%p==0
        u=(v//p)*kinv%(p**5)
        for j in range(5): digs[j].append(u//p**j%p)
        ns.append(n)
        if u%p==n%p: d0ok+=1
    N=len(ns); res={"kind":kind,"p":p,"a":a,"r":r,"anomalous":anom,"N":N,"additivity_ok":add_ok,"linear_only_ok":lin_ok,"trials":trials,"d0_recovery":d0ok,"digits":[]}
    H=N//2       # negation symmetry: u_{r-n}=-u_n, so only n<=(r-1)/2 give independent samples
    for j in range(5):
        cnt=[0]*p
        for d in digs[j][:H]: cnt[d]+=1
        tv=0.5*sum(abs(c/H-1/p) for c in cnt); chi,pv=chi2_p(cnt,H,p)
        cs={m:corr(digs[j][:H],[n%m for n in ns[:H]]) for m in (2,3,5)}
        res["digits"].append({"j":j,"tv":round(tv,4),"chi2":round(chi,1),"p":round(pv,4),
                              "maxcorr_sqrt_r":round(max(abs(c) for c in cs.values())*math.sqrt(H),3),"z":(chi-(p-1))/math.sqrt(2*(p-1)*(H-1)/H)})
    return res
def main():
    t0=time.time(); rng=random.Random(3)
    curves=json.load(open("curves.json")); R=[run_curve(*c,rng) for c in curves]
    non=[x for x in R if not x["anomalous"]]; an=[x for x in R if x["anomalous"]]
    cells=[(x["p"],d) for x in non for d in x["digits"]]
    minp=min(d["p"] for _,d in cells); bonf=min(1.0,minp*len(cells))
    out={"curves_nonanomalous":len(non),"general_a_nonzero":sum(1 for x in non if x["a"]!=0),"j0":sum(1 for x in non if x["a"]==0),"anomalous_controls":len(an),
         "additivity_exact_all":all(x["additivity_ok"]==x["trials"] for x in R),
         "linear_only_fails_on_a_nonzero":all(x["linear_only_ok"]<x["trials"] for x in R if x["a"]!=0),
         "anomalous_d0_recovery":[x["d0_recovery"]==x["N"] for x in an],
         "anomalous_higher_digit_min_p":[min(d["p"] for d in x["digits"] if d["j"]>0) for x in an],
         "digit_cells":len(cells),"min_chi2_p":minp,"bonferroni_min_p":round(bonf,3),
         "max_corr_sqrt_r":max(d["maxcorr_sqrt_r"] for _,d in cells),
         "mean_tv":round(st.mean(d["tv"] for _,d in cells),4),"mean_poisson_null_tv":round(st.mean(poisson_tv(((x["r"]-1)//2)/x["p"]) for x in non),4),
         "d0_recovery_nonanomalous_max_frac":max(x["d0_recovery"]/x["N"] for x in non),
         "per_curve":[{"p":x["p"],"a":x["a"],"r":x["r"],"min_p":min(d["p"] for d in x["digits"]),"max_corr":max(d["maxcorr_sqrt_r"] for d in x["digits"])} for x in non]}
    out["verdict"]="supports" if (out["additivity_exact_all"] and all(out["anomalous_d0_recovery"]) and out["bonferroni_min_p"]>0.01 and out["max_corr_sqrt_r"]<3.5) else "refutes"
    out["seconds"]=round(time.time()-t0,1); print(json.dumps(out))
main()
