#!/usr/bin/env python3
"""R28.3: exact S_3 relation yield, small-x vs G6-orbit-closed vs random
factor bases of equal cardinality on certified j=0 curves y^2=x^3+b.
S_3(x1,x2,x) quadratic in x: A=(x1-x2)^2, B=-2 x1 x2 (x1+x2)-4b,
C=x1^2 x2^2-4b(x1+x2)  (from collinearity, cf. R28.1).
Coverage: distinct roots x_R over all FB pairs that are curve x-coords.
Pure stdlib."""
import json, random, time
CURVES=[
 {"bits":20,"p":1048759,"b":4,"r":348919,"cofactor":3,"Px":128171,"Py":948588,"beta":505268},
 {"bits":24,"p":16777291,"b":4,"r":5593801,"cofactor":3,"Px":2160757,"Py":1221626,"beta":15099971},
 {"bits":28,"p":268435579,"b":12,"r":268403623,"cofactor":1,"Px":102464794,"Py":241558998,"beta":249376207},
 {"bits":32,"p":4294967563,"b":4,"r":1431616027,"cofactor":3,"Px":1401483595,"Py":2265233388,"beta":2244880186},
 {"bits":36,"p":68719477207,"b":4,"r":22906637773,"cofactor":3,"Px":56285907803,"Py":63380688304,"beta":12663856091},
]
M=384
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
def ec_add(P,Q,p):
    if P is None: return Q
    if Q is None: return P
    x1,y1=P;x2,y2=Q
    if x1==x2 and (y1+y2)%p==0: return None
    lam=(3*x1*x1*pow(2*y1,-1,p) if P==Q else (y2-y1)*pow(x2-x1,-1,p))%p
    x3=(lam*lam-x1-x2)%p
    return (x3,(lam*(x1-x3)-y1)%p)
def ec_mul(k,P,p):
    R=None;Q=P
    while k:
        if k&1: R=ec_add(R,Q,p)
        Q=ec_add(Q,Q,p); k>>=1
    return R
def valid(x,p,b):
    rhs=(pow(x,3,p)+b)%p
    return rhs==0 or pow(rhs,(p-1)//2,p)==1
def coverage(fb,p,b):
    rel=0; covered=set()
    fb=list(fb)
    for i,x1 in enumerate(fb):
        for x2 in fb[i:]:
            A=(x1-x2)*(x1-x2)%p
            B=(-2*x1*x2*(x1+x2)-4*b)%p
            C=(x1*x1%p*(x2*x2%p)-4*b*(x1+x2))%p
            if A==0:  # x1==x2: linear B x + C = 0
                if B==0: continue
                roots=[(-C*pow(B,-1,p))%p]
            else:
                D=(B*B-4*A*C)%p
                if D==0:
                    roots=[(-B*pow(2*A,-1,p))%p]
                elif pow(D,(p-1)//2,p)==1:
                    s=pow(D,(p+1)//4,p)
                    if s*s%p!=D: continue
                    inv=pow(2*A,-1,p)
                    roots=[((-B+s)*inv)%p,((-B-s)*inv)%p]
                else:
                    continue
            for xR in roots:
                if valid(xR,p,b):
                    rel+=1; covered.add(xR)
    return rel, covered
def main():
    t0=time.time(); rows=[]
    for c in CURVES:
        p,b,beta,r=c["p"],c["b"],c["beta"],c["r"]
        assert is_prime(p) and is_prime(r) and p%12==7
        assert pow(beta,3,p)==1 and beta!=1
        P=(c["Px"],c["Py"])
        assert (P[1]*P[1]-pow(P[0],3,p)-b)%p==0
        assert ec_mul(r,P,p) is None and P is not None  # prime-order cert
        # small-x base
        small=[]; x=0
        while len(small)<M:
            if valid(x,p,b): small.append(x)
            x+=1
        # orbit-closed: M/3 smallest valid reps
        reps=[v for v in small if v!=0][:M//3]
        orbit=[]
        for x in reps: orbit += [x, beta*x%p, beta*beta%p*x%p]
        assert len(set(orbit))==M and len(set(small))==M
        assert all(valid(v,p,b) for v in orbit)
        res={}
        for name,fb in (("small",small),("orbit",orbit)):
            rel,cov=coverage(fb,p,b); res[name]=(rel,len(cov))
        # random bases, 5 seeds
        rand=[]
        for seed in range(3):
            rng=random.Random(283000+c["bits"]*10+seed); fb=set()
            while len(fb)<M:
                v=rng.randrange(p)
                if valid(v,p,b): fb.add(v)
            rel,cov=coverage(sorted(fb),p,b); rand.append((rel,len(cov)))
        rrel=sum(a for a,_ in rand)/3; rcov=sum(v for _,v in rand)/3
        row={"bits":c["bits"],"p":p,"b":b,"r":r,"cofactor":c["cofactor"],"m":M,
             "small_rel":res["small"][0],"small_cov":res["small"][1],
             "orbit_rel":res["orbit"][0],"orbit_cov":res["orbit"][1],
             "rand_rel_mean":rrel,"rand_cov_mean":rcov,
             "rand_cov": [v for _,v in rand],
             "orbit_cov_excess_vs_rand":res["orbit"][1]/rcov,
             "small_cov_excess_vs_rand":res["small"][1]/rcov,
             "orbit_rel_per_rep":res["orbit"][0]/(M//3),
             "cov_frac_orbit":res["orbit"][1]/(p/2)}
        rows.append(row); print(json.dumps(row))
    print("seconds",round(time.time()-t0,1))
    print("ECDLP_RESULT_JSON: "+json.dumps({"ok":True,"widths":len(rows),"m":M,
        "orbit_excess":[round(r_["orbit_cov_excess_vs_rand"],4) for r_ in rows],
        "small_excess":[round(r_["small_cov_excess_vs_rand"],4) for r_ in rows]}))
if __name__=="__main__": main()
