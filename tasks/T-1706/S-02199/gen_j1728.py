# Instance generator for T-1706: j=1728 curves y^2=x^3+a*x over F_p, p = 1 mod 4, group order 2r with r prime
# (every j=1728 curve has the rational 2-torsion point (0,0), so the order is even and cofactor 1 is impossible; P has prime order r).
import random, json, sys, math
def is_prime(n):
    if n<2: return False
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n%q==0: return n==q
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
def add(P,Q,p,a):
    if P is None: return Q
    if Q is None: return P
    if P[0]==Q[0]:
        if (P[1]+Q[1])%p==0: return None
        l=(3*P[0]*P[0]+a)*pow(2*P[1],-1,p)%p
    else: l=(Q[1]-P[1])*pow(Q[0]-P[0],-1,p)%p
    x=(l*l-P[0]-Q[0])%p; return (x,(l*(P[0]-x)-P[1])%p)
def mul(k,P,p,a):
    R=None
    while k:
        if k&1: R=add(R,P,p,a)
        P=add(P,P,p,a); k>>=1
    return R
def sqrt_m1(m):
    g=2
    while True:
        w=pow(g,(m-1)//4,m)
        if w*w%m==m-1: return w
        g+=1
def sqrt_mod(n,p):
    n%=p
    if n==0: return 0
    if pow(n,(p-1)//2,p)!=1: return None
    q=p-1;e=0
    while q%2==0: q//=2;e+=1
    z=2
    while pow(z,(p-1)//2,p)!=p-1: z+=1
    m=e;c=pow(z,q,p);t=pow(n,q,p);r=pow(n,(q+1)//2,p)
    while t!=1:
        i=0;tt=t
        while tt!=1: tt=tt*tt%p;i+=1
        b=pow(c,1<<(m-i-1),p);m=i;c=b*b%p;t=t*c%p;r=r*b%p
    return r
def two_squares(p):
    r0=sqrt_m1(p); a,b=p,r0; lim=math.isqrt(p)
    while b>lim: a,b=b,a%b
    s=b; t=math.isqrt(p-s*s); assert s*s+t*t==p
    return s,t
def gen_curve(bits,rng):
    while True:
        p=rng.randrange(int(0.8*2**bits),2**bits)
        if p%4!=1 or not is_prime(p): continue
        s,t=two_squares(p)
        if t%2: s,t=t,s            # t even
        cand=[]
        for T in (2*t,-2*t):
            N=p+1-T
            assert N%4==2
            if is_prime(N//2) and N//2>4*math.isqrt(p): cand.append(N)
        if not cand: continue
        N=rng.choice(cand); r=N//2
        for _ in range(4000):
            a=rng.randrange(1,p)
            x=rng.randrange(1,p); y2=(x**3+a*x)%p; y=sqrt_mod(y2,p)
            if y is None or y==0: continue
            X=(x,y)
            if mul(N,X,p,a) is not None: continue          # wrong quartic twist
            P=mul(2,X,p,a)
            if P is None or mul(r,P,p,a) is not None: continue
            return dict(p=p,a=a,r=r,P=P)
def make_instances(bits,ncurves,nq,seed):
    rng=random.Random(seed); out=[]
    for ci in range(ncurves):
        c=gen_curve(bits,rng); p,a,r,P=c['p'],c['a'],c['r'],c['P']
        i=sqrt_m1(p); assert r%4==1
        mu0=sqrt_m1(r); iotaP=((-P[0])%p,i*P[1]%p)
        mu=None
        for m in (mu0,r-mu0):
            if mul(m,P,p,a)==iotaP: mu=m
        if mu is None:
            i=p-i; iotaP=((-P[0])%p,i*P[1]%p)
            for m in (mu0,r-mu0):
                if mul(m,P,p,a)==iotaP: mu=m
        assert mu is not None and (mu*mu+1)%r==0 and (i*i+1)%p==0
        for qi in range(nq):
            k=rng.randrange(1,r); Q=mul(k,P,p,a)
            out.append(dict(bits=bits,curve=ci,p=p,a=a,r=r,P=list(P),Q=list(Q),i=i,mu=mu,k=k,seed=rng.randrange(1,2**62)))
    return out
if __name__=="__main__":
    ncurves,nq,bits,seed=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4])
    allv=make_instances(bits,ncurves,nq,seed)
    json.dump(allv,open("instances.json","w"))
    with open("instances.txt","w") as f:
        for idx,d in enumerate(allv):
            f.write("%d %d %d %d %d %d %d %d %d %d %d\n"%(idx,d['p'],d['a'],d['r'],d['P'][0],d['P'][1],d['Q'][0],d['Q'][1],d['i'],d['mu'],d['seed']))
    print(len(allv),"instances")
