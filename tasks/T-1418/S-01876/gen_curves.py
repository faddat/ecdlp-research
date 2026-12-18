import random, json, math, sys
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
def sqrtp(v,p):
    for y in range(p):
        if y*y%p==v: return y
def gen(target,seed):
    rng=random.Random(seed)
    while True:
        a=rng.randrange(1,int(math.sqrt(target))+1);b=rng.randrange(1,int(math.sqrt(target/3))+1)
        p=a*a+3*b*b
        if not isprime(p) or p<50: continue
        for t in (2*a,-2*a,a+3*b,-(a+3*b),a-3*b,-(a-3*b)):
            r=p+1-t
            if r!=p and isprime(r) and r%3==1 and abs(r-target)<target*0.12 and 4*math.isqrt(p)<r:
                for _ in range(80):
                    b0=rng.randrange(1,p);x=rng.randrange(p);y=sqrtp((x**3+b0)%p,p)
                    if y is None: continue
                    P=(x,y)
                    if mul(r,P,p) is None:
                        beta=next(pow(g,(p-1)//3,p) for g in range(2,50) if pow(g,(p-1)//3,p)!=1)
                        lam=None
                        for l in range(2,r):
                            if (l*l+l+1)%r==0 and mul(l,P,p)==(beta*x%p,y): lam=l;break
                        assert lam is not None
                        return {"p":p,"b":b0,"r":r,"P":[x,y],"beta":beta,"lam":lam}
out=[gen(t,s) for t,s in ((1000,1),(2500,2),(5000,3))]
json.dump(out,open("curves.json","w"));print(out)
