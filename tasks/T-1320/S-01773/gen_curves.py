import json, random, math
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
    if a==0:return 0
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
def factor(n):
    f=[];q=2
    while q*q<=n:
        if n%q==0:
            f.append(q)
            while n%q==0:n//=q
        q+=1 if q==2 else 2
    if n>1:f.append(n)
    return f
specs=[(24,16777213,16770451,[69,230,4861]),(28,268432777,268424227,[126,651,22907]),(32,4294966177,4294835173,[276,1941,72153]),(36,68719476247,68719300873,[498,4029,273972])]
rng=random.Random(7); out=[]
for bits,p,r,ds in specs:
    assert isprime(p) and isprime(r) and p%3==1 and 4*math.isqrt(p)<r and abs(p+1-r)<=2*math.isqrt(p)+2
    for d in ds+[6]: assert (r-1)%d==0, (bits,d)
    found=None
    for b in range(1,200):
        for _ in range(8):
            x=rng.randrange(p);y=sqrtmod(x**3+b,p)
            if y is None:continue
            P=(x,y)
            if mul(r,P,p) is None: found=(b,P);break
        if found:break
    b,P=found
    g=2
    while pow(g,(p-1)//3,p)==1:g+=1
    beta=pow(g,(p-1)//3,p)
    lam=None
    for h in range(2,10**6):
        l=pow(h,(r-1)//3,r)
        if l!=1: lam=l;break
    for bb in (beta,beta*beta%p):
        for ll in (lam,lam*lam%r):
            if mul(ll,P,p)==(bb*P[0]%p,P[1]): fb,fl=bb,ll
    assert (fl*fl+fl+1)%r==0 and pow(fb,3,p)==1
    out.append({"bits":bits,"p":p,"b":b,"r":r,"P":list(P),"beta":fb,"lam":fl,"d":[6]+ds})
json.dump(out,open("curves.json","w"),indent=0)
print(json.dumps(out))
