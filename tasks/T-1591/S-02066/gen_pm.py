# pseudo-Mersenne prime-order j=0 curves y^2=x^3+b over p = 2^k - c (c small, p = 7 mod 12), with beta, lambda from glv_leak.setup
import json, math, random, sys
import gen_curves as G
import glv_leak
def cornacchia3(p):
    """p = a^2 + 3 b^2 for p = 1 mod 3"""
    x0=G.sqrtmod((-3)%p,p)
    if x0>p//2: x0=p-x0
    r0,r1=p,x0; lim=math.isqrt(p)
    while r1>lim: r0,r1=r1,r0%r1
    s=(p-r1*r1)
    assert s%3==0; b=math.isqrt(s//3); assert r1*r1+3*b*b==p
    return r1,b
def gen(k,count,seed):
    rng=random.Random(seed); out=[]; c=1
    while len(out)<count:
        c+=2; p=(1<<k)-c
        if p%12!=7 or not G.isprime(p): continue
        a,b=cornacchia3(p)
        for t in (2*a,-2*a,a+3*b,-(a+3*b),a-3*b,-(a-3*b)):
            N=p+1-t
            if N!=p and G.isprime(N) and N>4*math.isqrt(p):
                for _ in range(80):
                    b0=rng.randrange(1,p); x=rng.randrange(p); y=G.sqrtmod((x**3+b0)%p,p)
                    if y is None: continue
                    if G.mul(N,(x,y),p) is None:
                        cu={"bits":k,"p":p,"b":b0,"r":N,"P":[x,y],"c":c}; s=glv_leak.setup(cu); cu["beta"]=s["beta"]; cu["lam"]=s["lam"]; out.append(cu); break
                break
    return out
if __name__=="__main__":
    k=int(sys.argv[1]); cs=gen(k,int(sys.argv[2]),int(sys.argv[3])); json.dump(cs,open("pm%d.json"%k,"w")); print(k,len(cs),[c["c"] for c in cs])
