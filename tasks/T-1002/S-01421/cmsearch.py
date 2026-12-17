"""Atkin-Morain-style CM search simulation: for each prime r walk fundamental discriminants -D (D>=7) in order (h, D),
solve t^2 + D v^2 = 4r (Cohen Alg. 1.5.3), test the two orders r+1-+t for B-smoothness (trial division by primes <= 997)."""
import json,math,sys
sys.path.insert(0,'.')
from primes_gen import small_primes,is_prime,factor
PR=small_primes(1000)
THRESH = [11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,79,89,97,127,199,307,503,997,1999,4001,9973,19997,39989,99991]
def squarefree(n):
    for p in PR:
        if p*p>n:break
        if n%(p*p)==0:return False
    return True
def load_discs(nd):
    L=[]
    for line in open('cn_raw.txt'):
        D,h=map(int,line.split())
        if D%4==3:
            ok=squarefree(D)
        else:
            m=D//4;ok=(m%4 in(1,2)) and squarefree(m)
        if ok:L.append((h,D))
    L.sort();return L[:nd]
def sqrt_mod(a,p):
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
        b=pow(c,1<<(m-i-1),p);x=x*b%p;c=b*b%p;t=t*c%p;m=i
    return x
def cornacchia4(D,r):
    """return (t,v) with t^2+D v^2=4r or None"""
    k=sqrt_mod(-D,r)
    if k is None:return None
    x0=k
    if (x0-D)%2!=0:x0=r-x0       # x0 ≡ D (mod 2)
    a=2*r;b=x0;l=math.isqrt(2*r)   # Cohen 1.5.3
    while b>l:a,b=b,a%b
    c=4*r-b*b
    if c%D:return None
    v2=c//D;v=math.isqrt(v2)
    if v*v!=v2:return None
    return b,v
def smooth_info(N, Bmax=99991):
    """(P+, sum e*sqrt q) if every prime factor of N is <= Bmax else None (exact factorisation)"""
    f = factor(N)
    if max(f) > Bmax: return None
    return max(f), sum(e*math.sqrt(p) for p, e in f.items())

def search(r,discs):
    first={B:None for B in THRESH};tried=0
    left=set(THRESH)
    for h,D in discs:
        tried+=1
        res=cornacchia4(D,r)
        if res is None:continue
        t,v=res
        if v==0:continue
        for s in(1,-1):
            N=r+1+s*t
            inf=smooth_info(N)
            if inf is None:continue
            pp,qc=inf
            for B in list(left):
                if pp<=B:
                    first[B]={"tried":tried,"h":h,"D":D,"t":t,"v":v,"N":N,"pplus":pp,"qc":qc};left.discard(B)
        if not left:break
    return first,tried
if __name__=="__main__":
    discs=load_discs(3000)
    print(len(discs),discs[:5],discs[-3:])
    P=json.load(open('primes.json'));out=[]
    import time;t0=time.time()
    for i,e in enumerate(P):
        f,tr=search(e['r'],discs)
        out.append({"r":e['r'],"bits":e['bits'],"bin":e['bin'],"set":e['set'],"tried_total":tr,"first":{str(k):v for k,v in f.items()}})
        if i%100==0:print(i,round(time.time()-t0,1),flush=True)
    json.dump({"discs":len(discs),"results":out},open('cm_results.json','w'))
    print('done',time.time()-t0)
