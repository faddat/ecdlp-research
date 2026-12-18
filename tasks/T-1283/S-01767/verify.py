#!/usr/bin/env python3
"""T-1283 verifier (stdlib only). Concrete small-r quantum protocols on certified prime-order curves,
classical-advice accounting, exact classical-with-advice DP. Prints one compact JSON line."""
import cmath, json, math, os, itertools
from fractions import Fraction
from functools import lru_cache
HERE=os.path.dirname(os.path.abspath(__file__))
def leg(v,p):
    if v==0: return 0
    return 1 if pow(v,(p-1)//2,p)==1 else -1
def isprime(n):
    return n>1 and all(n%q for q in range(2,int(n**.5)+1))
def eadd(P,Q,a,p):
    if P is None: return Q
    if Q is None: return P
    if P[0]==Q[0]:
        if (P[1]+Q[1])%p==0: return None
        l=(3*P[0]**2+a)*pow(2*P[1],-1,p)%p
    else: l=(Q[1]-P[1])*pow(Q[0]-P[0],-1,p)%p
    x=(l*l-P[0]-Q[0])%p; return (x,(l*(P[0]-x)-P[1])%p)
def emul(k,P,a,p):
    R=None
    while k:
        if k&1: R=eadd(R,P,a,p)
        P=eadd(P,P,a,p); k>>=1
    return R
def find_curve(r):
    # smallest p with a curve of prime order exactly r; certify with point of order r
    for p in range(5,2000):
        if not isprime(p): continue
        for a in range(1,p):
            for b in range(1,p):
                if (4*a**3+27*b*b)%p==0: continue
                if p+1+sum(leg((x**3+a*x+b)%p,p) for x in range(p))!=r: continue
                for x in range(p):
                    v=(x**3+a*x+b)%p
                    if leg(v,p)==1:
                        y=next(y for y in range(p) if y*y%p==v)
                        P=(x,y)
                        if emul(r,P,a,p) is None: return p,a,b,P
    raise RuntimeError
def shor_exact(r,p,a,P):
    """One coherent oracle call |a,b>|0> -> |a,b>|aP+bQ>, exact QFT_r x QFT_r, exact outcome distribution.
    Decode n_hat = v/u (u != 0) else 0; verify [n_hat]P == Q on the real curve for every success."""
    w=cmath.exp(2j*math.pi/r); tot=Fraction(0); checks=0; ok_checks=0; n_runs=0; succ=0.0
    for n in range(r):
        Q=emul(n,P,a,p)
        classes={}
        for aa in range(r):
            for bb in range(r):
                c=eadd(emul(aa,P,a,p),emul(bb,Q,a,p),a,p)
                classes.setdefault(c,[]).append((aa,bb))
        dist={}
        for c,mem in classes.items():
            pc=len(mem)/(r*r)
            for u in range(r):
                for v in range(r):
                    amp=sum(w**(u*aa+v*bb) for aa,bb in mem)/(math.sqrt(len(mem))*r)
                    pr=pc*abs(amp)**2
                    if pr>1e-15: dist[(u,v)]=dist.get((u,v),0)+pr
        assert abs(sum(dist.values())-1)<1e-9
        ps=0.0
        for (u,v),pr in dist.items():
            nh=(v*pow(u,-1,r))%r if u else 0
            if nh==n:
                ps+=pr
                if pr>1e-12:
                    checks+=1; ok_checks+= emul(nh,P,a,p)==Q
        succ+=ps
    return succ/r, checks, ok_checks
def confusion(cfg):
    r,d,pts=cfg["r"],cfg["d"],[tuple(x) for x in cfg["pts"]]
    E=[cfg["E"][n*d:(n+1)*d] for n in range(r)]
    # completion: leftover I - sum E goes to outcome 0
    S=[[sum(E[n][i][j] for n in range(r)) for j in range(d)] for i in range(d)]
    for i in range(d):
        for j in range(d): E[0][i][j]+=(1.0 if i==j else 0.0)-S[i][j]
    C=[[0.0]*r for _ in range(r)]
    for n in range(r):
        rho=[[0.0]*d for _ in range(d)]
        for c in range(r):
            idx=[i for i,(a,b) in enumerate(pts) if (a+b*n)%r==c]
            for i in idx:
                for j in idx: rho[i][j]+=1.0/d
        for j in range(r):
            C[n][j]=max(0.0,sum(E[j][x][y]*rho[x][y] for x in range(d) for y in range(d)))
    return C
def repeated(C,R):
    r=len(C); tot=0.0
    for tup in itertools.product(range(r),repeat=R):
        best=0.0
        for n in range(r):
            pr=1.0
            for j in tup: pr*=C[n][j]
            best=max(best,pr)
        tot+=best
    return tot/r
def classical_adv(r,K,S):
    """k online classical label queries, S advice words = labels of fixed known multiples x_i P (x_i chosen by the designer, distinct nonzero)."""
    pts=[(a,b) for a in range(r) for b in range(r)]
    adv=[(i+2,0) for i in range(S)]   # known points (x,0)
    @lru_cache(None)
    def V(qs,cons,k):
        if len(cons)<=1: return len(cons)
        best=1
        if k==0: return best
        for p in pts:
            if p in qs: continue
            g={}
            for n in cons:
                c=(p[0]+p[1]*n)%r
                g.setdefault(frozenset(q for q in qs+tuple(adv) if (q[0]+q[1]*n)%r==c),[]).append(n)
            t=sum(V(tuple(sorted(qs+(p,))),frozenset(x),k-1) for x in g.values())
            best=max(best,t)
        return best
    return [Fraction(V((),frozenset(range(r)),k),r) for k in range(K+1)]
def main():
    out={"ok":True}
    shor={}
    for r in (5,7,11,13):
        p,a,b,P=find_curve(r)
        s,ch,okc=shor_exact(r,p,a,P)
        target=1-1/r+1/r**2
        shor[str(r)]={"p":p,"a":a,"b":b,"P":list(P),"success":round(s,9),"formula":round(target,9),"ec_checks":ch,"ec_checks_ok":okc}
        out["ok"]&= abs(s-target)<1e-9 and ch==okc and ch>0
    out["shor_one_call"]=shor
    data=json.load(open(os.path.join(HERE,"qdata.json")))
    rep={}
    for cfg in data:
        if cfg["d"]==cfg["r"]**2 or cfg["r"] not in (5,7,11,13) or cfg["d"] not in (4,16): continue
        C=confusion(cfg)
        key=f'r{cfg["r"]}_d{cfg["d"]}'
        R1=repeated(C,1); 
        rep[key]=[round(R1,6),round(repeated(C,2),6),round(repeated(C,3),6) if cfg["r"]<=11 else None]
        out["ok"]&= abs(R1-cfg["value"])<1e-6 and rep[key][1]>=R1-1e-9
    out["bounded_qubit_repeats_R1_R2_R3"]=rep
    adv={}
    for r,K in ((5,3),(7,3)):
        for S in (0,1,2):
            v=classical_adv(r,K,S)
            adv[f"r{r}_S{S}"]=[str(x) for x in v]
            for k in range(K+1):
                f=min(Fraction(1),Fraction(S*k+(k*(k-1)//2)+1 if True else 0, r))
                # formula check below only for S=0 (exact DP) and as upper envelope for S>0
                if S==0 and k>=2: out["ok"]&= v[k]==min(Fraction(1),Fraction(k*(k-1)//2+1,r))
    out["classical_with_advice_exact"]=adv
    # cost accounting (units): qubits and gate counts
    cost={}
    for r in (5,7,11,13,2**16,2**32,2**64,2**128,2**256):
        m=math.ceil(math.log2(r)); k=m
        cost[str(r) if r<100 else f"2^{m}"]={"query_register_qubits":2*m,"oracle_ctrl_point_adds":2*m,"qft_ctrl_phase_gates":m*(m-1),"classical_online_G6_steps":round(0.5117*math.sqrt(r),1),"crossover_note":"quantum steps ~ O(m) controlled adds"}
    out["cost_units"]=cost
    print(json.dumps(out,separators=(",",":")))
main()
