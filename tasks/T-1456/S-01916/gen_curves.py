import json, math, random
def isprime(n):
    if n<2: return False
    for q in [2,3,5,7,11,13,17,19,23,29,31,37]:
        if n%q==0: return n==q
    d=n-1;s=0
    while d%2==0: d//=2;s+=1
    for a in [2,325,9375,28178,450775,9780504,1795265022]:
        if a%n==0: continue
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
    x1,y1=P;x2,y2=Q
    if x1==x2 and (y1+y2)%p==0: return None
    lam=((3*x1*x1+a)*pow(2*y1,-1,p) if P==Q else (y2-y1)*pow(x2-x1,-1,p))%p
    x3=(lam*lam-x1-x2)%p; return (x3,(lam*(x1-x3)-y1)%p)
def mul(k,P,p,a):
    R=None
    while k:
        if k&1: R=add(R,P,p,a)
        P=add(P,P,p,a); k>>=1
    return R
def neg(P,p): return None if P is None else (P[0],(-P[1])%p)
def find_point(p,a,b,rng):
    while True:
        x=rng.randrange(p); rhs=(pow(x,3,p)+a*x+b)%p
        if rhs==0: return (x,0)
        if pow(rhs,(p-1)//2,p)!=1: continue
        q=p-1;ss=0
        while q%2==0: q//=2;ss+=1
        z=2
        while pow(z,(p-1)//2,p)!=p-1: z+=1
        m=ss;c=pow(z,q,p);t=pow(rhs,q,p);y=pow(rhs,(q+1)//2,p)
        while t!=1:
            i=1;tt=t*t%p
            while tt!=1: tt=tt*tt%p;i+=1
            bb=pow(c,1<<(m-i-1),p);m=i;c=bb*bb%p;t=t*c%p;y=y*bb%p
        if y*y%p==rhs: return (x,y)
def count_order(p,a,b,rng):
    t=math.isqrt(4*p)+2
    s=math.isqrt(2*t)+1
    for trial in range(20):
        P=find_point(p,a,b,rng)
        baby={}; cur=None
        for j in range(s+1):
            baby.setdefault(cur,j); cur=add(cur,P,p,a)
        base=mul(p+1,P,p,a); step=mul(s,P,p,a)
        imax=(t//s)+2
        cur=base
        for _ in range(imax): cur=add(cur,neg(step,p),p,a)
        cands=[]
        for i in range(-imax,imax+1):
            if cur in baby:
                m=i*s-baby[cur]
                if abs(m)<=t: cands.append(p+1+m)
            cur=add(cur,step,p,a)
        P2=find_point(p,a,b,rng)
        good=[N for N in set(cands) if mul(N,P2,p,a) is None]
        if len(good)==1: return good[0]
    return None
rng=random.Random(1456)
out={36:[],40:[],44:[]}
for bits in (36,40,44):
    tries=0
    while len(out[bits])<3:
        tries+=1
        # p just below 2^(bits+1); cofactor 1 or 2 gives r of about bits bits
        p=(1<<(bits+1))-rng.randrange(1,1<<20)|1
        if not isprime(p): continue
        a=rng.randrange(1,100000); b=rng.randrange(1,100000)
        if (4*a**3+27*b*b)%p==0: continue
        N=count_order(p,a,b,rng)
        if N is None: continue
        if N%2==0 and isprime(N//2): r,cof=N//2,2
        elif isprime(N): r,cof=N,1
        else: continue
        if r.bit_length()!=bits: continue
        for _ in range(50):
            G=find_point(p,a,b,rng); P=mul(cof,G,p,a)
            if P is not None and mul(r,P,p,a) is None: break
        else: continue
        cv={"bits":bits,"p":p,"a":a,"b":b,"r":r,"cof":cof,"N":N,"P":[P[0],P[1]]}
        out[bits].append(cv); print(cv,flush=True)
    print(bits,"tries",tries)
json.dump(out,open('curves1456.json','w'),indent=1)
