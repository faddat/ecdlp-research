"""Random general curves y^2=x^3+ax+b over F_p with certified prime group order: BSGS for N' in the Hasse interval with [N']G=O;
if N' is prime then ord(G)=N' > interval width, so N'=#E (unique multiple of ord(G) in the interval) and <G>=E(F_p)."""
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
def add(P,Q,p,a):
    if P is None:return Q
    if Q is None:return P
    if P[0]==Q[0]:
        if (P[1]+Q[1])%p==0:return None
        l=(3*P[0]**2+a)*pow(2*P[1],-1,p)%p
    else:l=(Q[1]-P[1])*pow(Q[0]-P[0],-1,p)%p
    x=(l*l-P[0]-Q[0])%p;return (x,(l*(P[0]-x)-P[1])%p)
def mul(k,P,p,a):
    R=None
    while k:
        if k&1:R=add(R,P,p,a)
        P=add(P,P,p,a);k>>=1
    return R
def neg(P,p): return None if P is None else (P[0],(-P[1])%p)
def order_in_interval(G,p,a):
    lo=p+1-2*math.isqrt(p)-2;hi=p+1+2*math.isqrt(p)+2
    m=math.isqrt(hi-lo)+1
    base=mul(lo,G,p,a)           # [lo]G
    baby={}                      # [j]G for j=0..m-1
    R=None
    for j in range(m):
        baby[R]=j;R=add(R,G,p,a)
    giant=mul(m,G,p,a);ngiant=neg(giant,p)
    # find i,j with lo+? : [lo + i*m + j]G = O  <=> [j]G = -[lo+i m]G ... search N=lo+t, t=i*m+j: [t]G = -[lo]G
    target=neg(base,p);Y=target;sols=[]
    for i in range(m+1):
        if Y in baby: sols.append(lo+i*m+baby[Y])
        Y=add(Y,ngiant,p,a)
    return sols
def gen(bits,count,seed):
    rng=random.Random(seed);out=[]
    while len(out)<count:
        p=rng.randrange(1<<(bits-1),1<<bits)|1
        if not isprime(p) or p%4==1 and False: continue
        a=rng.randrange(1,p);b=rng.randrange(1,p)
        if (4*a**3+27*b*b)%p==0: continue
        x=rng.randrange(p);y=sqrtmod((x**3+a*x+b)%p,p)
        if y is None or y==0: continue
        G=(x,y);sols=order_in_interval(G,p,a)
        if len(sols)!=1: continue
        N=sols[0]
        if isprime(N) and N!=p and mul(N,G,p,a) is None:
            out.append({"bits":bits,"p":p,"a":a,"b":b,"r":N,"P":[x,y]})
    return out
if __name__=="__main__":
    bits=int(sys.argv[1]);cnt=int(sys.argv[2]);seed=int(sys.argv[3])
    cs=gen(bits,cnt,seed);json.dump(cs,open("curves%d.json"%bits,"w"));print(bits,len(cs),cs[0])
