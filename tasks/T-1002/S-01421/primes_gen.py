"""Deterministic prime sample for T-1002. Standard library only."""
import random
SMALL=[2,3,5,7,11,13,17,19,23,29,31,37,41]
def is_prime(n):
    if n<2:return False
    for p in SMALL:
        if n%p==0:return n==p
    d=n-1;s=0
    while d%2==0:d//=2;s+=1
    for a in SMALL:            # deterministic for n < 3.3e24
        x=pow(a,d,n)
        if x in(1,n-1):continue
        for _ in range(s-1):
            x=x*x%n
            if x==n-1:break
        else:return False
    return True
def small_primes(n):
    s=bytearray([1])*(n+1);s[:2]=b'\0\0'
    for i in range(2,int(n**.5)+1):
        if s[i]:s[i*i::i]=bytearray(len(s[i*i::i]))
    return [i for i in range(n+1) if s[i]]
SP=small_primes(2000)
def _rho(n):
    from math import gcd
    if n%2==0:return 2
    c=1
    while True:
        x=y=2;d=1
        while d==1:
            x=(x*x+c)%n;y=(y*y+c)%n;y=(y*y+c)%n
            d=gcd(abs(x-y),n)
        if d!=n:return d
        c+=1
def factor(n):
    f={}
    for p in SP:
        if p*p>n:break
        while n%p==0:f[p]=f.get(p,0)+1;n//=p
    st=[n] if n>1 else []
    while st:
        m=st.pop()
        if m==1:continue
        if is_prime(m):f[m]=f.get(m,0)+1;continue
        d=_rho(m);st+= [d,m//d]
    return dict(sorted(f.items()))
def pplus(n):
    return max(factor(n)) if n>1 else 1
BINS=[(16,19,100),(20,23,100),(24,27,100),(28,31,100),(32,35,100),(36,39,20),(40,44,20)]
def sample(seed=20261217):
    rng=random.Random(seed)
    out=[]
    for lo,hi,cnt in BINS:
        chosen=set();k=0
        # spread over every bit length of the bin
        lens=list(range(lo,hi+1))
        while len(chosen)<cnt:
            b=lens[k%len(lens)];k+=1
            while True:
                p=rng.randrange(1<<(b-1),1<<b)|1
                if is_prime(p) and p not in chosen:break
            chosen.add(p)
        out+= [{"r":p,"bits":p.bit_length(),"bin":f"{lo}-{hi}","set":"main"} for p in sorted(chosen)]
    # non-smooth r+-1 subset: r-1=2q (q prime, safe prime) and P+(r+1) > r^0.45
    for lo,hi,_ in BINS:
        chosen=set();k=0;lens=list(range(lo,hi+1))
        while len(chosen)<8:
            b=lens[k%len(lens)];k+=1
            while True:
                q=rng.randrange(1<<(b-2),1<<(b-1))|1
                p=2*q+1
                if p.bit_length()==b and is_prime(q) and is_prime(p) and p not in chosen and pplus(p+1)>p**0.45:break
            chosen.add(p)
        out+=[{"r":p,"bits":p.bit_length(),"bin":f"{lo}-{hi}","set":"safe_nonsmooth"} for p in sorted(chosen)]
    return out
if __name__=="__main__":
    import json,sys
    S=sample();json.dump(S,open("primes.json","w"))
    print(len(S),sum(1 for x in S if x["set"]=="main"))
