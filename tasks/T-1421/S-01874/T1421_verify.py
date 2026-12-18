#!/usr/bin/env python3
"""T-1421: sampled Frobenius-defect coordinate D(Q) on the 12 T-1297 j=0 curves.
Pure Python stdlib deterministic verifier. D(Q) is defined exactly as in T-1408:
lift Q to E(Z/p^2) with x fixed by Hensel; Frobenius pi=u+v*omega (omega:(x,y)->(zeta*x,y))
chosen so (pi-1)P=O mod p; D(Q)=log((pi-1)L(Q))/p mod p and kappa(Q)=log([r]L(Q))/p mod p,
where log is the formal-group parameter t=-X/Y (t is p*unit for E_1).  Checks
(t-1)D=kappa on every sampled n, D(2P)/D(P) != 2, and reports TV/chi-square and
correlations with n mod 2,3,5.  No asymptotic claim.
"""
import json, math, random, time
from collections import Counter
ROWS = [{'k': 20, 'c': 3, 'p': 1048573, 't': -1217, 'r': 1049791, 'b': 2, 'Px': 1, 'Py': 1047549}, {'k': 20, 'c': 27, 'p': 1048549, 't': -1973, 'r': 1050523, 'b': 7, 'Px': 2, 'Py': 277215}, {'k': 21, 'c': 19, 'p': 2097133, 't': 2803, 'r': 2094331, 'b': 5, 'Px': 2, 'Py': 1324241}, {'k': 22, 'c': 3, 'p': 4194301, 't': 373, 'r': 4193929, 'b': 2, 'Px': 1, 'Py': 2048}, {'k': 22, 'c': 27, 'p': 4194277, 't': 409, 'r': 4193869, 'b': 7, 'Px': 3, 'Py': 2372586}, {'k': 22, 'c': 33, 'p': 4194271, 't': -2441, 'r': 4196713, 'b': 6, 'Px': 3, 'Py': 2048}, {'k': 24, 'c': 3, 'p': 16777213, 't': 6763, 'r': 16770451, 'b': 7, 'Px': 6, 'Py': 8949508}, {'k': 24, 'c': 63, 'p': 16777153, 't': 2395, 'r': 16774759, 'b': 10, 'Px': 2, 'Py': 3585774}, {'k': 25, 'c': 61, 'p': 33554371, 't': 11419, 'r': 33542953, 'b': 3, 'Px': 1, 'Py': 33554369}, {'k': 26, 'c': 27, 'p': 67108837, 't': 12769, 'r': 67096069, 'b': 15, 'Px': 1, 'Py': 67108833}, {'k': 26, 'c': 45, 'p': 67108819, 't': 14323, 'r': 67094497, 'b': 2, 'Px': 3, 'Py': 61681610}, {'k': 33, 'c': 25, 'p': 8589934567, 't': -11519, 'r': 8589946087, 'b': 11, 'Px': 11, 'Py': 5284443022}]
def is_prime(n):
    if n<2:return False
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n%q==0:return n==q
    d=n-1;s=0
    while d%2==0:d//=2;s+=1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37,41):
        if a>=n:continue
        x=pow(a,d,n)
        if x in (1,n-1):continue
        for _ in range(s-1):
            x=x*x%n
            if x==n-1:break
        else:return False
    return True
def affadd(P,Q,p):
    if P is None:return Q
    if Q is None:return P
    x1,y1=P;x2,y2=Q
    if x1==x2:
        if (y1+y2)%p==0:return None
        l=3*x1*x1*pow(2*y1,-1,p)%p
    else:l=(y2-y1)*pow((x2-x1)%p,-1,p)%p
    x3=(l*l-x1-x2)%p
    return x3,(l*(x1-x3)-y1)%p
def affmul(k,P,p):
    R=None;Q=P
    while k:
        if k&1:R=affadd(R,Q,p)
        Q=affadd(Q,Q,p);k>>=1
    return R
class E2:
    def __init__(self,p,b): self.p=p; self.b=b; self.M=p*p; self.b3=3*b%self.M
    def add(self,P,Q):
        M=self.M;b3=self.b3;X1,Y1,Z1=P;X2,Y2,Z2=Q
        t0=X1*X2%M;t1=Y1*Y2%M;t2=Z1*Z2%M
        t3=(X1+Y1)*(X2+Y2)%M-(t0+t1)
        t4=(X1+Z1)*(X2+Z2)%M-(t0+t2)
        t5=(Y1+Z1)*(Y2+Z2)%M-(t1+t2)
        Z3=b3*t2%M;X3=(t1-Z3)%M;Z3=(t1+Z3)%M;Y3=X3*Z3%M
        t1=3*t0%M;t4=b3*t4%M
        Y3=(Y3+t1*t4)%M;X3=(t3*X3-t5*t4)%M;Z3=(t5*Z3+t3*t1)%M
        return X3,Y3,Z3
    def mul(self,k,P):
        R=(0,1,0)
        for bit in bin(k)[2:]:
            R=self.add(R,R)
            if bit=='1':R=self.add(R,P)
        return R
    def neg(self,P):return P[0],(-P[1])%self.M,P[2]
    def lift(self,x,y):
        M=self.M;f=(x*x*x+self.b)%M;Y=y
        for _ in range(4):Y=(Y-(Y*Y-f)*pow(2*Y,-1,M))%M
        assert (Y*Y-f)%M==0
        return x%M,Y,1
    def t_of(self,P):return (-P[0]*pow(P[1],-1,self.M))%self.M
def pi_minus_1(E,L,sg,s,zz,t):
    u=(t+sg*s)//2;v=sg*s;M=E.M
    A=E.mul(abs(u-1),L) if u-1>=0 else E.neg(E.mul(abs(u-1),L))
    w=(zz*L[0]%M,L[1],L[2])
    B=E.mul(abs(v),w) if v>=0 else E.neg(E.mul(abs(v),w))
    return E.add(A,B)
def stats(D,ns,p):
    N=len(D);cnt=Counter(D);d=len(cnt)
    tv=(sum(abs(c/N-1.0/p) for c in cnt.values())+(p-d)/p)*0.5
    e=N/p
    chi2=sum((c-e)*(c-e)/e for c in cnt.values())+(p-d)*e
    def corr(vals,base):
        n=len(vals);sx=sum(vals);sy=sum(base);sxx=sum(v*v for v in vals);syy=sum(v*v for v in base);sxy=sum(v*b for v,b in zip(vals,base))
        num=n*sxy-sx*sy;den=math.sqrt((n*sxx-sx*sx)*(n*syy-sy*sy))
        return abs(num/den) if den else 0.0
    cor={str(m):corr(D,[n%m for n in ns]) for m in (2,3,5)}
    return {'N':N,'distinct_D':d,'tv_full':round(tv,10),'chi2_full':round(chi2,2),'chi2_df':p-1,
            'abs_corr_nmod':{k:round(v,8) for k,v in cor.items()},
            'abs_corr_sqrtN':{k:round(v*math.sqrt(N),3) for k,v in cor.items()}}
def run(idx,row):
    k=row['k'];c=row['c'];p=row['p'];t=row['t'];r=row['r'];b=row['b'];P=(row['Px'],row['Py'])
    assert is_prime(p) and is_prime(r) and p%3==1
    assert (P[1]*P[1]-P[0]**3-b)%p==0 and affmul(r,P,p) is None
    assert abs(p+1-r)<=2*math.isqrt(p)+2 and r>4*math.isqrt(p)
    assert (4*p-t*t)%3==0
    s=math.isqrt((4*p-t*t)//3);assert t*t+3*s*s==4*p
    E=E2(p,b);M=E.M
    g=2
    while True:
        zeta=pow(g,(p-1)//3,p)
        if zeta!=1:break
        g+=1
    assert pow(zeta,3,p)==1
    for _ in range(4):zeta=(zeta-(pow(zeta,3,M)-1)*pow(3*zeta*zeta,-1,M))%M
    assert pow(zeta,3,M)==1 and (zeta*zeta+zeta+1)%M==0
    L0=E.lift(*P);choices=[]
    for sg in (1,-1):
        for zz in (zeta,zeta*zeta%M):
            S=pi_minus_1(E,L0,sg,s,zz,t)
            if S[2]%p==0 and S[1]%p!=0:choices.append((sg,zz))
    assert choices and len(choices)==2  # (1,zeta) and (-1,zeta^2): same map via omega^2=-omega-1
    sg,zz=choices[0];u=(t+sg*s)//2;v=sg*s
    seed=0x142100+idx
    rng=random.Random(seed)
    ns=list(range(1,21))+rng.sample(range(21,r),200)
    ns=sorted(set(ns));D=[];K=[];ident=0
    for n in ns:
        Qp=affmul(n,P,p);assert Qp is not None
        L=E.lift(*Qp);S=pi_minus_1(E,L,sg,s,zz,t)
        assert S[2]%p==0 and S[1]%p!=0
        tt=E.t_of(S);assert tt%p==0;d=(tt//p)%p
        KK=E.mul(r,L);assert KK[2]%p==0;kt=E.t_of(KK);assert kt%p==0;kapp=(kt//p)%p
        ident+=(((t-1)*d-kapp)%p==0);D.append(d);K.append(kapp)
    ratio=D[1]*pow(D[0],-1,p)%p if D[0]%p else None
    res={'k':k,'c':c,'p':p,'t':t,'r':r,'b':b,'P':list(P),'P_lift_y':L0[1],
         's':s,'frobenius_sign_s':sg,'frobenius_u':u,'frobenius_v':v,'zeta_mod_p2':zeta,'frobenius_choice_count':len(choices),
         'seed':seed,'samples':len(ns),'identity_holds':ident,'all_identity':ident==len(ns),
         'D_P':D[0],'D_2P':D[1],'ratio_D2P_over_DP':ratio,'ratio_is_2':ratio==2,
         'stats':stats(D,ns,p)}
    res['abs_correlation']=res['stats']['abs_corr_nmod']
    res['abs_correlation_sqrtN']=res['stats']['abs_corr_sqrtN']
    return res
def main():
    t0=time.time();out=[]
    for i,row in enumerate(ROWS):out.append(run(i,row))
    print(json.dumps({'ok':True,'curves':len(out),'all_identity':all(x['all_identity'] for x in out),
       'ratio_not_2':all(not x['ratio_is_2'] for x in out),'results':out,'seconds':round(time.time()-t0,2)},separators=(',',':')))
if __name__=='__main__':main()
