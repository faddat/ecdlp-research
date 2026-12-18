"""T-1393 verifier: recertifies 12 curves and recomputes ALL 36 cells (k=8,16,24) exactly in stdlib.
Small-x set = k/2 smallest x with a point on E, +-y; generators are +-log_P. Controls: 30 random negation-symmetric k-sets of Z/r (uniform
logs) per cell, seeded. lambda_*=max_{xi!=0}|mu_hat(xi)|, mu_hat=(2/k) sum_{s in half set} cos(2 pi xi s/r) (|mu_hat(xi)|=|mu_hat(r-xi)|, so
xi<=(r-1)/2 suffices; Parseval sum_{xi!=0} mu_hat^2 = r/k-1 is checked). t_mix = smallest t with sqrt(sum_{xi!=0} mu_hat^{2t}) <= 1/4."""
import json, math, random, statistics as st, time
def isprime(n): return n>1 and all(n%q for q in range(2,int(n**.5)+1))
def leg(v,p):
    v%=p; return 0 if v==0 else (1 if pow(v,(p-1)//2,p)==1 else -1)
def order(p,A,B): return p+1+sum(leg(x**3+A*x+B,p) for x in range(p))
def sqrtp(v,p):
    v%=p
    if p%4==3: return pow(v,(p+1)//4,p)
    for y in range(p):
        if y*y%p==v: return y
def add(P,Q,A,p):
    if P is None: return Q
    if Q is None: return P
    if P[0]==Q[0]:
        if (P[1]+Q[1])%p==0: return None
        l=(3*P[0]**2+A)*pow(2*P[1],-1,p)%p
    else: l=(Q[1]-P[1])*pow(Q[0]-P[0],-1,p)%p
    x=(l*l-P[0]-Q[0])%p; return (x,(l*(P[0]-x)-P[1])%p)
def mus(r,S,cost,hx):
    h=len(S); acc=[0.0]*hx
    for s in S:
        acc=[a+cost[(xi*s)%r] for a,xi in zip(acc,range(1,hx+1))]
    return [a/h for a in acc]
def tmix(a2,eps=0.25):          # a2 = mu_hat^2 for xi=1..(r-1)/2 ; full sum = 2x
    t=1; cur=[1.0]*len(a2)
    while True:
        cur=[c*b for c,b in zip(cur,a2)]
        if 2*sum(cur)<=eps*eps: return t
        t+=1
def main():
    t0=time.time(); CURVES=json.load(open("curves.json")); rng=random.Random(11)
    out={"curves":0,"cells":0,"parseval_ok":True}; cells=[]
    for kind,p,A,B,r,Px,Py in CURVES:
        assert isprime(p) and isprime(r) and (4*A**3+27*B*B)%p!=0 and order(p,A,B)==r and (Py*Py-Px**3-A*Px-B)%p==0
        if kind=="j0": assert A==0 and p%3==1
        out["curves"]+=1; P=(Px,Py); tab={}; Q=P
        for k in range(1,r): tab[Q]=k; Q=add(Q,P,A,p)
        assert Q is None
        cost=[math.cos(2*math.pi*i/r) for i in range(r)]; hx=(r-1)//2
        xs=[(x,sqrtp(x**3+A*x+B,p)) for x in range(p) if leg(x**3+A*x+B,p)==1]
        for k in (8,16,24):
            half=k//2; sm=[min(tab[xy],r-tab[xy]) for xy in xs[:half]]
            m=mus(r,sm,cost,hx); a2=[v*v for v in m]
            out["parseval_ok"]&=abs(2*sum(a2)+1-r/k)<1e-8*r/k+1e-9
            ls=max(abs(v) for v in m); ts=tmix(a2); cl=[];ct=[]
            for _ in range(30):
                S=rng.sample(range(1,hx+1),half); mc=mus(r,S,cost,hx)
                cl.append(max(abs(v) for v in mc)); ct.append(tmix([v*v for v in mc]))
            mu=st.mean(cl); sd=st.pstdev(cl) or 1e-12
            cells.append({"k":k,"ratio":ls/st.median(cl),"z":(ls-mu)/sd,"tr":ts/st.median(ct),"tdiff":ts-st.median(ct),
                          "in_range":min(cl)<=ls<=max(cl),"within_t":abs(ts-st.median(ct))<=max(1,0.1*st.median(ct))})
            out["cells"]+=1
    R=[c["ratio"] for c in cells]; Z=[c["z"] for c in cells]; TR=[c["tr"] for c in cells]
    n=len(R); se=st.stdev(R)/math.sqrt(n)
    out["median_lambda_ratio"]=round(st.median(R),3); out["mean_lambda_ratio"]=round(st.mean(R),3); out["max_lambda_ratio"]=round(max(R),3)
    out["cells_ratio_above_1.10"]=sum(x>1.10 for x in R); out["cells_ratio_below_0.90"]=sum(x<0.90 for x in R)
    out["lambda_in_control_range"]=sum(c["in_range"] for c in cells)
    out["mean_z"]=round(st.mean(Z),2); out["t_stat_mean_ratio_eq_1"]=round((st.mean(R)-1)/se,2)
    pos=sum(x>1 for x in R); out["sign_pos"]=pos
    out["sign_p_larger"]=round(sum(math.comb(n,i) for i in range(pos,n+1))/2**n,3)
    out["median_tmix_ratio"]=round(st.median(TR),3); out["mean_tmix_ratio"]=round(st.mean(TR),3)
    out["cells_tmix_slower_15pct"]=sum(x>1.15 for x in TR); out["cells_tmix_within_1step_or_10pct"]=sum(c["within_t"] for c in cells)
    for k in (8,16,24):
        sub=[c for c in cells if c["k"]==k]; out["k%d_median_lambda_ratio"%k]=round(st.median([c["ratio"] for c in sub]),3)
    out["verdict_lambda"]="supports" if st.median(R)<1.10 and out["sign_p_larger"]>=0.01 else "refutes"
    out["verdict_tmix"]="supports" if st.median(TR)<1.15 else "refutes"
    out["verdict"]="supports" if out["verdict_lambda"]==out["verdict_tmix"]=="supports" else "refutes"
    out["seconds"]=round(time.time()-t0,1); print(json.dumps(out))
main()
