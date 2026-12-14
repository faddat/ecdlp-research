import random, json, math, sys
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
def add(P,Q,a,p):
    if P is None: return Q
    if Q is None: return P
    x1,y1=P;x2,y2=Q
    if x1==x2:
        if (y1+y2)%p==0: return None
        l=(3*x1*x1+a)*pow(2*y1,-1,p)%p
    else: l=(y2-y1)*pow(x2-x1,-1,p)%p
    x3=(l*l-x1-x2)%p
    return (x3,(l*(x1-x3)-y1)%p)
def mul(k,P,a,p):
    R=None
    while k:
        if k&1: R=add(R,P,a,p)
        P=add(P,P,a,p); k>>=1
    return R
def neg(P,p): return None if P is None else (P[0],(-P[1])%p)
def gen(bits,rng):
    while True:
        p=rng.randrange(1<<(bits-1),1<<bits)|3
        if p%4!=3 or not is_prime(p): continue
        a=rng.randrange(p);b=rng.randrange(p)
        if (4*a**3+27*b*b)%p==0: continue
        while True:
            x=rng.randrange(p);z=(x**3+a*x+b)%p
            if pow(z,(p-1)//2,p)==1:
                P0=(x,pow(z,(p+1)//4,p));break
        sq=math.isqrt(p);lo=p+1-2*sq-2;W=4*sq+6
        m=math.isqrt(W)+1
        baby={}
        R=None
        for j in range(m+1):
            if R is not None: baby.setdefault(R[0],[]).append((j,R[1]))
            R=add(R,P0,a,p)
        S=mul(lo,P0,a,p); G=mul(m,P0,a,p)
        ks=[]
        for i in range(W//m+2):
            if S is None: ks.append(i*m)
            elif S[0] in baby:
                for j,y in baby[S[0]]:
                    # S + i m P0 = -(jP0) when y-coordinates opposite
                    if (S[1]+y)%p==0: ks.append(i*m+j)
                    # S == jP0 would need S - ... ignore
            S=add(S,G,a,p)
        # also S + kP0 = inf with S==+jP0 means S - jP0 ... handled by sign above
        cand=[lo+k for k in ks if lo+k>p+1-2*sq-1 and lo+k<p+1+2*sq+1]
        cand=sorted(set(cand))
        if len(cand)!=1: continue
        N=cand[0]
        if not is_prime(N) or mul(N,P0,a,p) is not None: continue
        return dict(p=p,a=a,b=b,r=N,P=list(P0))
if __name__=="__main__":
    rng=random.Random(934)
    out={}
    for bits in (28,32,36):
        cs=[]
        for c in range(4):
            cv=gen(bits,rng)
            cv["targets"]=[]
            for _ in range(10):
                n=rng.randrange(2,cv["r"]-1)
                Q=mul(n,tuple(cv["P"]),cv["a"],cv["p"])
                cv["targets"].append(dict(Q=list(Q),n_true=n))
            cs.append(cv)
        out[str(bits)]=cs
        print(bits,[ (c["p"].bit_length(),c["r"].bit_length()) for c in cs],flush=True)
    json.dump(out,open("curves.json","w"))
