"""T-1408 verifier (stdlib). Curves y^2=x^3+b over F_p (j=0): (p=1021,b=10,r=1069,t=-47) and (p=1009,b=11,r=967,t=43).
Lift to Z/p^2 (b integer rep), points Q_n=[n]P lifted by Hensel (x fixed, y lifted). Complete projective (Renes-Costello-Batina) arithmetic, exact over Z/p^2.
Frobenius endomorphism pi = u + v*omega, u=(t+s)/2, v=s, 4p=t^2+3s^2, omega:(x,y)->(zeta x,y), zeta a primitive cube root of 1 in Z/p^2
(the sign of s and the choice zeta/zeta^2 are fixed by requiring (pi-1)Q=O on E(F_p)). D(Q)=log((pi-1)L(Q))/p mod p, kappa(Q)=log([r]L(Q))/p mod p,
log(t)=t mod p^2 (formal log, t=-x/y); identity (t-1)D=kappa mod p is checked for every n=1..r-1."""
import json, math, random, time, statistics as st
def isprime(n): return n>1 and all(n%q for q in range(2,int(n**.5)+1))
def leg(v,p):
    v%=p; return 0 if v==0 else (1 if pow(v,(p-1)//2,p)==1 else -1)
def sqrtp(v,p):
    v%=p
    for y in range(p):
        if y*y%p==v: return y
class E2:
    def __init__(s,p,b): s.p=p;s.b=b;s.M=p*p;s.b3=3*b%s.M
    def add(s,P,Q):
        M=s.M;b3=s.b3;X1,Y1,Z1=P;X2,Y2,Z2=Q      # a=0 specialisation of RCB Alg.1
        t0=X1*X2%M;t1=Y1*Y2%M;t2=Z1*Z2%M
        t3=(X1+Y1)*(X2+Y2)%M-(t0+t1)
        t4=(X1+Z1)*(X2+Z2)%M-(t0+t2)
        t5=(Y1+Z1)*(Y2+Z2)%M-(t1+t2)
        Z3=(b3*t2)%M; X3=(t1-Z3)%M; Z3=(t1+Z3)%M
        Y3=X3*Z3%M
        t1=3*t0%M; t4=b3*t4%M
        Y3=(Y3+t1*t4)%M; X3=(t3*X3-t5*t4)%M; Z3=(t5*Z3+t3*t1)%M
        return (X3,Y3,Z3)
    def mul(s,k,P):
        R=(0,1,0)
        for bit in bin(k)[2:]:
            R=s.add(R,R)
            if bit=='1': R=s.add(R,P)
        return R
    def neg(s,P): return (P[0],(-P[1])%s.M,P[2])
    def lift(s,x,y):
        M=s.M;f=(x**3+s.b)%M;Y=y
        for _ in range(4): Y=(Y-(Y*Y-f)*pow(2*Y,-1,M))%M
        assert (Y*Y-f)%M==0
        return (x%M,Y,1)
    def t_of(s,P): return (-P[0]*pow(P[1],-1,s.M))%s.M
def affadd(P,Q,p):
    if P is None: return Q
    if Q is None: return P
    if P[0]==Q[0]:
        if (P[1]+Q[1])%p==0: return None
        l=3*P[0]**2*pow(2*P[1],-1,p)%p
    else: l=(Q[1]-P[1])*pow(Q[0]-P[0],-1,p)%p
    x=(l*l-P[0]-Q[0])%p; return (x,(l*(P[0]-x)-P[1])%p)
def phi(z): return 0.5*(1+math.erf(z/math.sqrt(2)))
def chi2_p(cnt,N,k):
    chi=k/N*sum(c*c for c in cnt)-N; z=(chi-(k-1))/math.sqrt(2*(k-1)*(N-1)/N); return chi,2*min(phi(z),1-phi(z))
def poisson_tv(lam):
    e=0.0;pm=math.exp(-lam);c=0
    while c<60+10*lam: e+=pm*abs(c-lam);c+=1;pm*=lam/c
    return 0.5*e/lam
def corr(xs,ys):
    mx=sum(xs)/len(xs);my=sum(ys)/len(ys);sx=sum((x-mx)**2 for x in xs);sy=sum((y-my)**2 for y in ys)
    return sum((x-mx)*(y-my) for x,y in zip(xs,ys))/math.sqrt(sx*sy)
def dist(vals,ns,p,tag):
    N=len(vals);cnt=[0]*p
    for v in vals: cnt[v]+=1
    tv=0.5*sum(abs(c/N-1/p) for c in cnt);chi,pv=chi2_p(cnt,N,p)
    return {"N":N,"tv":round(tv,4),"tv_poisson_null":round(poisson_tv(N/p),4),"chi2_p":round(pv,4),
            "corr_sqrtN":{str(m):round(corr(vals,[n%m for n in ns])*math.sqrt(N),3) for m in (2,3,5)},"distinct":sum(1 for c in cnt if c)}
def run(p,b,r,t):
    assert isprime(p) and p%3==1 and isprime(r) and p+1+sum(leg(x**3+b,p) for x in range(p))==r and r==p+1-t
    s=math.isqrt((4*p-t*t)//3); assert t*t+3*s*s==4*p
    E=E2(p,b);M=E.M
    # primitive cube root of unity mod p^2 by Hensel
    z=next(z for z in range(2,p) if pow(z,3,p)==1); z=z%p
    for _ in range(4): z=(z-(z**3-1)*pow(3*z*z,-1,M))%M
    assert pow(z,3,M)==1 and (z*z+z+1)%M==0
    x0=next(x for x in range(p) if leg(x**3+b,p)==1); P=(x0,sqrtp(x0**3+b,p))
    # choose (sign of s, zeta) such that (pi-1)P=O mod p
    def pi_minus_1(L,sg,zz):
        u=(t+sg*s)//2;v=sg*s
        A=E.mul(abs(u-1),L) if u-1>=0 else E.neg(E.mul(abs(u-1),L))
        w=(zz*L[0]%M,L[1],L[2]); B=E.mul(abs(v),w) if v>=0 else E.neg(E.mul(abs(v),w))
        return E.add(A,B)
    L0=E.lift(*P);choice=None
    for sg in (1,-1):
        for zz in (z,z*z%M):
            S=pi_minus_1(L0,sg,zz)
            if S[2]%p==0 and S[1]%p!=0: choice=(sg,zz)
    assert choice
    # unique? both would make pi-1 kill P only if pi=1 or conj; check on a second point as well
    Dv=[];Kv=[];ns=[];Q=None;bad=0;ident=0
    for n in range(1,r):
        Q=affadd(Q,P,p)
        L=E.lift(*Q);S=pi_minus_1(L,*choice)
        assert S[2]%p==0 and S[1]%p!=0
        tt=E.t_of(S); assert tt%p==0
        D=(tt//p)%p
        K=E.mul(r,L);assert K[2]%p==0;kt=E.t_of(K);assert kt%p==0;kap=(kt//p)%p
        ident+=((t-1)*D-kap)%p==0
        Dv.append(D);Kv.append(kap);ns.append(n)
    res={"p":p,"b":b,"r":r,"t":t,"s":s,"n_checked":r-1,"identity_holds":ident,"D_zero":sum(1 for d in Dv if d==0)}
    # D(2P)/D(P)
    res["D_P"]=Dv[0];res["D_2P"]=Dv[1];res["ratio_D2P_over_DP"]=(Dv[1]*pow(Dv[0],-1,p))%p if Dv[0] else None
    res["ratio_is_2"]=res["ratio_D2P_over_DP"]==2
    # D(-Q)=-D(Q) pairing check
    res["neg_symmetry_ok"]=all((Dv[n-1]+Dv[r-n-1])%p==0 for n in range(1,r))
    # D/kappa ratio: constant 1/(t-1)
    inv=pow(t-1,-1,p);res["D_over_kappa_const"]=all(Kv[i]==0 or (Dv[i]*pow(Kv[i],-1,p))%p==inv for i in range(r-1))
    res["kappa_zero"]=sum(1 for k in Kv if k==0)
    H=(r-1)//2
    res["full_range"]=dist(Dv,ns,p,"full");res["half_range"]=dist(Dv[:H],ns[:H],p,"half")
    res["kappa_half_range"]=dist(Kv[:H],ns[:H],p,"half")
    # how often does D(2Q)=2D(Q) over all base points Q (not only the generator)? D(2P)/D(P)=2 test across all P
    hit=0;tot=0
    for n in range(1,r):
        # D(2 Q_n) is D at index 2n mod r; D(Q_n) at n
        m=(2*n)%r
        if m==0 or Dv[n-1]==0: continue
        tot+=1;hit+= (Dv[m-1]==2*Dv[n-1]%p)
    res["pairs_D2Q_eq_2DQ"]=[hit,tot,round(tot/p,3)]
    return res
def main():
    t0=time.time();out={"curves":[run(1021,10,1069,-47),run(1009,11,967,43)]}
    out["identity_all"]=all(c["identity_holds"]==c["n_checked"] for c in out["curves"])
    out["ratio_not_2"]=all(not c["ratio_is_2"] for c in out["curves"])
    out["seconds"]=round(time.time()-t0,1);print(json.dumps(out))
main()
