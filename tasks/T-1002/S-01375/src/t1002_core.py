"""T-1002 exact-Hasse-smoothness census utilities (author: deepseek-flash-41d22c)."""
import math, random, numpy as np

def isprime(n):
    if n<2: return False
    for p in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n%p==0: return n==p
    d=n-1; s=0
    while d%2==0: d//=2; s+=1
    for a in (2,325,9375,28178,450775,9780504,1795265022):
        a%=n
        if a==0: continue
        x=pow(a,d,n)
        if x in (1,n-1): continue
        for _ in range(s-1):
            x=x*x%n
            if x==n-1: break
        else: return False
    return True

def nextprime(n):
    n|=1
    while not isprime(n): n+=2
    return n

def primes_upto(n):
    s=bytearray(b'\x01')*(n+1); s[:2]=b'\x00\x00'
    for i in range(2,math.isqrt(n)+1):
        if s[i]: s[i*i:n+1:i]=b'\x00'*(((n-i*i)//i)+1)
    return [i for i in range(2,n+1) if s[i]]

def make_sample():
    rng=random.Random(20261217)
    bins=[(16,19,100),(20,23,100),(24,27,100),(28,31,100),(32,35,100),(36,39,20),(40,43,20),(44,44,20)]
    out=[]
    for lo_b,hi_b,count in bins:
        got=set(); attempts=0
        while len(got)<count:
            attempts+=1
            x=rng.randrange(1<<(lo_b-1),1<<hi_b)|1
            r=nextprime(x)
            if r < (1<<hi_b):
                got.add(r)
        arr=sorted(got)
        for r in arr:
            assert isprime(r) and lo_b<=r.bit_length()<=hi_b
            out.append(dict(r=int(r),bits=int(r.bit_length()),bin=f'{lo_b}-{hi_b}',bin_lo=lo_b,bin_hi=hi_b))
        print('bin',lo_b,hi_b,'count',len(arr),'attempts',attempts,flush=True)
    return out

def interval(r):
    T=math.isqrt(4*r)
    return r+1-T, r+1+T, T

def bmin(r,Bmax=5000,chunk=2_000_000,primes=None):
    if primes is None: primes=primes_upto(Bmax)
    lo,hi,T=interval(r)
    best=None; wits=[]; nres1=0
    for a in range(lo,hi+1,chunk):
        b=min(hi+1,a+chunk); L=b-a
        res=np.arange(a,b,dtype=np.uint64); largest=np.zeros(L,dtype=np.uint32)
        for p in primes:
            st=(-a)%p
            if st>=L: continue
            idx=np.arange(st,L,p,dtype=np.int64)
            while True:
                msk=(res[idx]%p)==0
                if not msk.any(): break
                idx2=idx[msk]; res[idx2]//=np.uint64(p); largest[idx2]=p; idx=idx2
        cand=np.flatnonzero(res==1); nres1+=len(cand)
        if len(cand):
            mn=int(largest[cand].min())
            if best is None or mn<best:
                best=mn; wits=[]
            if mn==best:
                for j in cand[largest[cand]==best]:
                    val=int(a+j); wits.append(val)
    if best is None or best>Bmax:
        raise RuntimeError('Bmax too small for r=%d (best=%s)'%(r,best))
    return dict(r=r,T=T,lo=lo,hi=hi,Bmin=int(best),witnesses=sorted(set(wits))[:20],n_Bmax_smooth=int(nres1),Bmax=Bmax)

def factor_trial(n,primes):
    out=[]; x=n
    for p in primes:
        if p*p>x: break
        while x%p==0: out.append(p); x//=p
    if x>1: out.append(int(x))
    return out
