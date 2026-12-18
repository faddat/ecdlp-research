import math, random, collections, sys
def isprime(n):
    if n<2: return False
    d=2
    while d*d<=n:
        if n%d==0: return False
        d+=1
    return True
def lam_roots(p):
    g=2
    while True:
        l=pow(g,(p-1)//3,p)
        if l!=1: return l,(p-1-l)%p
        g+=1
def reduced(p,lam):
    a=(p,0);b=((p-lam)%p,1)
    while True:
        na=a[0]**2+a[1]**2; nb=b[0]**2+b[1]**2
        if nb<na: a,b=b,a;na,nb=nb,na
        q=round((a[0]*b[0]+a[1]*b[1])/na)
        if q==0: return a,b
        b=(b[0]-q*a[0],b[1]-q*a[1])
random.seed(1)
cnt=collections.Counter(); ex={}
ps=[p for p in range(7,2200) if p%3==1 and isprime(p)]
for p in ps:
    for lam in lam_roots(p):
        a,b=reduced(p,lam)
        pts=[(i*a[0]+j*b[0],i*a[1]+j*b[1]) for i in range(-4,5) for j in range(-4,5)]
        rel=set()
        for _ in range(4000):
            u,v=random.random(),random.random()
            x=u*a[0]+v*b[0];y=u*a[1]+v*b[1]
            ds=sorted((max(abs(x-px),abs(y-py)),(px,py)) for px,py in pts)
            # nearest and ties-close second nearest
            n0,w0=ds[0]
            for d,w in ds[1:4]:
                if d-n0<0.02*math.sqrt(p) and w!=w0:
                    rel.add((w[0]-w0[0],w[1]-w0[1]))
        # keep only vectors up to sign counted with sign
        cnt[len(rel)]+=1
        ex.setdefault(len(rel),(p,lam))
print(sorted(cnt.items())); print(ex)
