#!/usr/bin/env python3
"""T-1309 verifier (stdlib only): cost accounting for Smart t=1, MOV at kappa=ord_r(p), G6 rho, and the
Frobenius-defect (non-homomorphic lift) route; plus live checks on small curves. Prints one JSON line."""
import json, math, random, sys
def isprime(n):
    if n<2: return False
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n%a==0: return n==a
    d=n-1;s=0
    while d%2==0: d//=2;s+=1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x=pow(a,d,n)
        if x in (1,n-1): continue
        for _ in range(s-1):
            x=x*x%n
            if x==n-1: break
        else: return False
    return True
def leg(v,p):
    if v==0: return 0
    return 1 if pow(v,(p-1)//2,p)==1 else -1
def order(p,a,b): return p+1+sum(leg((x**3+a*x+b)%p,p) for x in range(p))
def sqrtp(v,p):
    if p%4==3: return pow(v,(p+1)//4,p)
    for y in range(1,p):
        if y*y%p==v: return y
class Curve:
    def __init__(s,p,a,b,M=None): s.p,s.a,s.b,s.M=p,a,b,(p*p if M is None else M)
    def add(s,P,Q):  # affine over Z/p^2; None = O
        if P is None: return Q
        if Q is None: return P
        M=s.M;(x1,y1),(x2,y2)=P,Q
        if x1==x2:
            if (y1+y2)%M==0: return None
            l=(3*x1*x1+s.a)*pow(2*y1,-1,M)%M
        else: l=(y2-y1)*pow(x2-x1,-1,M)%M
        x3=(l*l-x1-x2)%M; return (x3,(l*(x1-x3)-y1)%M)
    def mul(s,k,P):
        R=None
        for bit in bin(k)[2:]:
            R=s.add(R,R)
            if bit=='1': R=s.add(R,P)
        return R
def lift(E,x,y):
    p=E.p; num=x**3+E.a*x+E.b-y*y; assert num%p==0
    t=(num//p)*pow(2*y,-1,p)%p; return (x,(y+p*t)%E.M)
def mul_mod_p(E,k,P): # multiples in E(F_p) via same code reduced mod p
    return None
def find_curve(p,want_anom,rng):
    for _ in range(100000):
        a=rng.randrange(1,p); b=rng.randrange(1,p)
        if (4*a**3+27*b*b)%p==0: continue
        r=order(p,a,b)
        if want_anom:
            if r==p: return a,b,r
        elif isprime(r) and r!=p: return a,b,r
    raise RuntimeError
def point(E,r,rng):
    p=E.p
    while True:
        x=rng.randrange(p); v=(x**3+E.a*x+E.b)%p
        if leg(v,p)==1: return x,sqrtp(v,p)
def experiment(p,anom,seed):
    rng=random.Random(seed); a,b,r=find_curve(p,anom,rng); E=Curve(p,a,b)
    x,y=point(E,r,rng); L=lift(E,x,y)
    out={"p":p,"r":r,"anomalous":anom}
    if anom:
        # Smart: [p]L(P) in E_1, kappa = (x([p]L)/y)/p ; recover n from Q=[n]P
        def kappa(Lp):
            R=E.mul(p-1,Lp); dx=(Lp[0]-R[0])%E.M; dy=(Lp[1]-R[1])%E.M
            assert dx%p==0 and dy%p!=0; return (dx//p)*pow(dy,-1,p)%p
        kP=kappa(L); ok=0; tot=0
        Ep=Curve(p,a,b,p); cur=(x,y)
        for n in range(1,p):
            Lq=lift(E,cur[0],cur[1])
            tot+=1; ok+= kappa(Lq)*pow(kP,-1,p)%p==n%p
            cur=Ep.add(cur,(x,y))
            if cur is None: break
        out.update(smart_recovered=ok,smart_total=tot)
        return out
    u=pow(p,-1,r)
    # homomorphic section s(X)=[p*u]L(X): check order r exactly and kernel coordinate zero
    S=None
    for c in range(50):
        try: S=E.mul(p*u+c*p*r,L); break
        except ValueError: continue
    Rm=E.mul(r-1,S)
    out["section_order_r_exact"]= (Rm[0]-S[0])%E.M==0 and (Rm[1]+S[1])%E.M==0
    # x-fixed lift: kappa nonzero
    R=E.mul(r-1,L); dx=(L[0]-R[0])%E.M; dy=(L[1]-R[1])%E.M
    out["xfixed_lift_kappa_nonzero"]= dx%p==0 and dx%E.M!=0
    # additivity of section: s(2P)=2 s(P) in Z/p^2 (homomorphism up to lifted reps): compare mod p^2 of s(2P)
    P2=E.add(L,L); P2m=(P2[0]%p,P2[1]%p); L2=lift(E,*P2m); S2=None
    for c in range(50):
        try: S2=E.mul(p*u+c*p*r,L2); break
        except ValueError: continue
    out["section_homomorphic_on_2P"]= S2==E.add(S,S)
    return out
def main():
    res={}
    rng=random.Random(1)
    res["live"]=[experiment(p,False,s) for p,s in ((1021,3),(2039,4),(4093,5))]+[experiment(1009,True,1)]
    ok=all(r.get("section_order_r_exact",True) and r.get("xfixed_lift_kappa_nonzero",True) and r.get("section_homomorphic_on_2P",True) for r in res["live"])
    an=res["live"][-1]; ok&= an["smart_recovered"]==an["smart_total"]
    # cost model ------------------------------------------------------------
    c2=8   # M per Z/p^2 multiplication (4M product + 4M reduction), assumption
    def smart(k,hw=None):
        hw=k//2 if hw is None else hw
        dbl=7; add=16   # Jacobian a=0 dbl 2M+5S, add 12M+4S, S=M
        return 2*(k*dbl+hw*add)*c2 + 40 + 2*c2*30  # 2 scalar mults ([p]L(P),[p]L(Q)) + 1 inv mod p (~40M) + lift (Hensel) 
    def rho(k):  # G6 class rho, 0.5117 sqrt(r) adds * 6M (affine with batch inversion), r~2^k
        return 0.5117*2**(k/2)*6
    def nfs(bits): # heuristic L_Q(1/3,(64/9)^(1/3)) with o(1)=0, result in log2
        lnQ=bits*math.log(2); return ((64/9)**(1/3)*lnQ**(1/3)*math.log(lnQ)**(2/3))/math.log(2)
    def mov_log2(k,kappa):
        bits=kappa*k; Mk=kappa**1.585
        miller=k*(2.8*Mk)+ (kappa-1)*k*1.3*Mk
        return math.log2(miller+2**nfs(bits)), math.log2(miller), nfs(bits)
    cost={}
    for k in (24,32,64,128,192,256):
        row={"smart_log2M":round(math.log2(smart(k)),1),"g6_rho_log2M":round(math.log2(rho(k)),1)}
        win=[]
        for kappa in range(2,200):
            tot,_,_=mov_log2(k,kappa)
            if tot<math.log2(rho(k)): win.append(kappa)
        row["mov_beats_rho_for_kappa_up_to"]=max(win) if win else 0
        row["mov_log2M_at_kappa_6"]=round(mov_log2(k,6)[0],1)
        cost[str(k)]=row
    res["cost"]=cost
    # embedding degree of the T-1289 curves
    emb={}
    for bits,(p,r) in {24:(16776379,16768657),28:(268434703,268419667),32:(4294966591,4295002441)}.items():
        f=[];n=r-1;q=2
        while q*q<=n:
            if n%q==0:
                f.append(q)
                while n%q==0:n//=q
            q+=1
        if n>1:f.append(n)
        k=r-1
        for q in f:
            while k%q==0 and pow(p,k//q,r)==1: k//=q
        emb[str(bits)]={"kappa":k,"kappa_over_r":round(k/r,4)}
    res["kappa_t1289_curves"]=emb
    # defect route: with m=1-t = r mod p, extra unknown term m*kappa1(delta) uniform on F_p: candidates p vs rho sqrt(r)
    res["defect_route"]={"unknown_term":"m*kappa1(delta_n), m = r mod p = 1-t","candidates_per_n":"p","rho_steps_over_candidates_at_k_bits":{str(k):round(0.5117*2**(k/2)/2**k,6) for k in (24,32,64,128,256)}}
    res["ok"]=bool(ok)
    print(json.dumps(res,separators=(",",":")))
main()
