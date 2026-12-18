#!/usr/bin/env python3
"""R28.1 verifier: G6-quotient Semaev S_3/S_4 census on j=0 curves.
Pure Python stdlib. Polynomials in (x1,x2,x3,x4,b) as dicts
exponent-tuple -> integer coefficient. S_3 = e2^2 - 4 e1 (e3 + b)
(collinearity: x^3+b=(ux+v)^2 gives e1=u^2, e2=-2uv, e3=v^2-b).
S_4 = Res_x(S_3(x1,x2,x), S_3(x3,x4,x)) via quadratic resultant formula.
"""
import json, random
from collections import Counter
def add(P,Q):
    R=dict(P)
    for k,v in Q.items():
        R[k]=R.get(k,0)+v
        if R[k]==0: del R[k]
    return R
def mul(P,Q):
    R={}
    for k1,v1 in P.items():
        for k2,v2 in Q.items():
            k=tuple(a+b for a,b in zip(k1,k2)); R[k]=R.get(k,0)+v1*v2
    return {k:v for k,v in R.items() if v}
def scale(P,c): return {k:v*c for k,v in P.items()}
def var(i):
    e=[0]*5; e[i]=1; return {tuple(e):1}
ONE={(0,0,0,0,0):1}
def S3(i,j,k):
    a,c,d=var(i),var(j),var(k)
    e1=add(add(a,c),d); e2=add(add(mul(a,c),mul(c,d)),mul(d,a)); e3=mul(mul(a,c),d)
    return add(mul(e2,e2), scale(mul(e1,add(e3,var(4))),-4))
def coeffs_in(P,idx):
    # P quadratic in variable idx with other vars as coefficients: returns
    # [c0,c1,c2] polys with idx exponent zeroed
    out=[{},{},{}]
    for k,v in P.items():
        kk=list(k); d=kk[idx]; kk[idx]=0
        out[d][tuple(kk)]=out[d].get(tuple(kk),0)+v
    return out
def resultant_quad(A,B):
    a0,a1,a2=A; b0,b1,b2=B
    # det Sylvester 4x4 for quadratics, expanded:
    # (a2 b0 - a0 b2)^2 - (a2 b1 - a1 b2)(a1 b0 - a0 b1)
    t1=add(mul(a2,b0),scale(mul(a0,b2),-1))
    t2=add(mul(a2,b1),scale(mul(a1,b2),-1))
    t3=add(mul(a1,b0),scale(mul(a0,b1),-1))
    return add(mul(t1,t1),scale(mul(t2,t3),-1))
def census(P,nx,label):
    monoms=list(P.keys())
    print(label,"monomials",len(monoms),
          "per-var-degree",[max(m[i] for m in monoms) for i in range(nx)],
          "b-degree",max(m[4] for m in monoms),
          "total-degree",max(sum(m) for m in monoms),
          "x-degree-dist",dict(sorted(Counter(sum(m[:nx]) for m in monoms).items())),
          "perm-orbit-types",len(set(tuple(sorted(m[:nx],reverse=True))+(m[4],) for m in monoms)),
          "mod3-patterns",len(set(tuple(e%3 for e in m[:nx]) for m in monoms)))
    return len(monoms)
def evaluate(P,xs,b,p):
    tot=0
    for m,c in P.items():
        term=c%p
        for i in range(4): term=term*pow(xs[i],m[i],p)%p
        term=term*pow(b,m[4],p)%p; tot=(tot+term)%p
    return tot
def is_prime(n):
    if n<2: return False
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n%q==0: return n==q
    d=n-1;s=0
    while d%2==0: d//=2;s+=1
    for a in (2,3,5,7,11,13):
        x=pow(a,d,n)
        if x in (1,n-1): continue
        for _ in range(s-1):
            x=x*x%n
            if x==n-1: break
        else: return False
    return True
def find_p(bits):
    n=(1<<bits)+1
    while True:
        if n%12==7 and is_prime(n): return n  # p=1 mod 3 (beta exists), p=3 mod 4 (sqrt)
        n+=1
def ec_add(P,Q,p):
    if P is None: return Q
    if Q is None: return P
    x1,y1=P;x2,y2=Q
    if x1==x2 and (y1+y2)%p==0: return None
    lam=(3*x1*x1*pow(2*y1,-1,p) if P==Q else (y2-y1)*pow(x2-x1,-1,p))%p
    x3=(lam*lam-x1-x2)%p
    return (x3,(lam*(x1-x3)-y1)%p)
def main():
    s3=S3(0,1,2)
    # S4: resultant over a dummy variable; use slot 3 as dummy in first,
    # then remap: build S3(x1,x2,x) with x in slot 3, S3(x3,x4,x) needs
    # slots (2,3,dummy) conflict; instead compute with 6-slot polys via
    # embedding: use variable index 3 as dummy and shift second pair.
    # Simpler: resultant formula with coefficient polys from explicit forms.
    # S3(a,c,x) as quadratic in x: expand e2^2-4e1(e3+b) symbolically in
    # terms of a,c: coeff x^2: (a+c)^2-4ac=(a-c)^2 ; x^1: 2ac(a+c)-4(a+c)ac-4b
    # = -2ac(a+c)-4b ; x^0: a^2 c^2 -4b(a+c).
    def quad(i,j):
        a,c=var(i),var(j)
        c2=add(mul(a,a),add(scale(mul(a,c),-2),mul(c,c)))
        c1=add(scale(mul(mul(a,c),add(a,c)),-2),scale(var(4),-4))
        c0=add(mul(mul(a,a),mul(c,c)),scale(mul(var(4),add(a,c)),-4))
        return [c0,c1,c2]
    s4=resultant_quad(quad(0,1),quad(2,3))
    n3=census(s3,3,"S3"); n4=census(s4,4,"S4")
    assert n3==9 and n4==191
    assert all(sum(m[:4])%3==0 for m in s4), "S4 simultaneous-scaling invariant"
    assert all(sum(m[:3])%3==1 for m in s3), "S3 weight 1 mod 3"
    rng=random.Random(281)
    curves=0; tuples=0
    for bits in (16,18,20,22,24,26,28,32):
        p=find_p(bits); b=1
        beta=next(pow(g,(p-1)//3,p) for g in range(2,50) if pow(g,(p-1)//3,p)!=1)
        assert pow(beta,3,p)==1 and beta!=1
        def rand_point():
            while True:
                x=rng.randrange(p); rhs=(pow(x,3,p)+b)%p
                if pow(rhs,(p-1)//2,p)==1:
                    y=pow(rhs,(p+1)//4,p)
                    if y*y%p==rhs: return (x,y)
        for _ in range(300):
            P1,P2,P3=rand_point(),rand_point(),rand_point()
            P12=ec_add(P1,P2,p); 
            if P12 is None: continue
            P3n=(P12[0],(-P12[1])%p)
            assert evaluate(s3,[P1[0],P2[0],P3n[0],0],b,p)==0
            S=ec_add(P12,P3,p)
            if S is None: continue
            P4=(S[0],(-S[1])%p)
            xs=[P1[0],P2[0],P3[0],P4[0]]
            assert evaluate(s4,xs,b,p)==0
            # simultaneous phi scaling: S3 -> beta*S3 (zero preserved), S4 invariant
            assert evaluate(s4,[beta*x%p for x in xs],b,p)==0
            # phi(P) on curve
            assert (P1[1]*P1[1]-pow(beta*P1[0]%p,3,p)-b)%p==0
            tuples+=1
        curves+=1
        print("curve bits",bits,"p",p,"beta ok, tuples ok")
    print("ECDLP_RESULT_JSON: "+json.dumps({"ok":True,"s3_monomials":n3,"s4_monomials":n4,"curves":curves,"tuples":tuples}))
if __name__=="__main__": main()
