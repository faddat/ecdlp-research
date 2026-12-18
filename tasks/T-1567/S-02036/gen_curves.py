import random, json, math, sys
def isprime(n):
    if n<2: return False
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n%a==0: return n==a
    d=n-1;s=0
    while d%2==0:d//=2;s+=1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x=pow(a,d,n)
        if x in (1,n-1):continue
        for _ in range(s-1):
            x=x*x%n
            if x==n-1:break
        else:return False
    return True
def sqrtmod(a,p):
    a%=p
    if pow(a,(p-1)//2,p)!=1:return None
    if p%4==3:return pow(a,(p+1)//4,p)
    q=p-1;s=0
    while q%2==0:q//=2;s+=1
    z=2
    while pow(z,(p-1)//2,p)!=p-1:z+=1
    c=pow(z,q,p);x=pow(a,(q+1)//2,p);t=pow(a,q,p);m=s
    while t!=1:
        i=0;tt=t
        while tt!=1:tt=tt*tt%p;i+=1
        bb=pow(c,1<<(m-i-1),p);x=x*bb%p;c=bb*bb%p;t=t*c%p;m=i
    return x
def add(P,Q,p):
    if P is None:return Q
    if Q is None:return P
    if P[0]==Q[0]:
        if (P[1]+Q[1])%p==0:return None
        l=3*P[0]**2*pow(2*P[1],-1,p)%p
    else:l=(Q[1]-P[1])*pow(Q[0]-P[0],-1,p)%p
    x=(l*l-P[0]-Q[0])%p;return (x,(l*(P[0]-x)-P[1])%p)
def mul(k,P,p):
    R=None
    while k:
        if k&1:R=add(R,P,p)
        P=add(P,P,p);k>>=1
    return R
def gen(bits,count,seed):
    rng=random.Random(seed);out=[]
    while len(out)<count:
        a=rng.randrange(1<<(bits//2-1),1<<(bits//2+0)); b=rng.randrange(1,(1<<(bits//2))//2)
        p=a*a+3*b*b
        if p.bit_length()!=bits or not isprime(p): continue
        for t in (2*a,-2*a,a+3*b,-(a+3*b),a-3*b,-(a-3*b)):
            N=p+1-t
            if N!=p and isprime(N) and N>4*math.isqrt(p):
                # find twist b0: random point, [N]G==O
                for _ in range(60):
                    b0=rng.randrange(1,p)
                    x=rng.randrange(p); v=(x**3+b0)%p; y=sqrtmod(v,p)
                    if y is None: continue
                    if mul(N,(x,y),p) is None and (x,y)!=None:
                        out.append({"bits":bits,"p":p,"b":b0,"r":N,"P":[x,y]});break
                break
    return out
if __name__=="__main__":
    bits=int(sys.argv[1]);cnt=int(sys.argv[2]);seed=int(sys.argv[3])
    cs=gen(bits,cnt,seed)
    for c in cs:
        assert isprime(c["p"]) and isprime(c["r"]) and c["p"]%3==1 and mul(c["r"],tuple(c["P"]),c["p"]) is None
    json.dump(cs,open("curves%d.json"%bits,"w"));print(bits,len(cs),cs[0])
