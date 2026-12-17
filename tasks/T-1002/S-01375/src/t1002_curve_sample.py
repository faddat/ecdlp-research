"""Random-curve orders over F_r via exact Hasse-interval BSGS (T-1002)."""
import math, random, time
from t1002_core import isprime

def padd(p,a,P,Q):
    if P is None: return Q
    if Q is None: return P
    x1,y1=P; x2,y2=Q
    if x1==x2:
        if (y1+y2)%p==0: return None
        lam=(3*x1*x1+a)*pow(2*y1,-1,p)%p
    else:
        lam=(y2-y1)*pow((x2-x1)%p,-1,p)%p
    x3=(lam*lam-x1-x2)%p
    return (x3,(lam*(x1-x3)-y1)%p)

def pmul(p,a,k,P):
    R=None
    while k:
        if k&1:R=padd(p,a,R,P)
        P=padd(p,a,P,P); k>>=1
    return R

def sqrt_mod(n,p):
    if n==0:return 0
    if p%4==3:return pow(n,(p+1)//4,p)
    q,s=p-1,0
    while q%2==0:q//=2;s+=1
    z=2
    while pow(z,(p-1)//2,p)!=p-1:z+=1
    m,c,t,r=s,pow(z,q,p),pow(n,q,p),pow(n,(q+1)//2,p)
    while t!=1:
        i,tt=0,t
        while tt!=1:tt=tt*tt%p;i+=1
        b=pow(c,1<<(m-i-1),p)
        m,c,t,r=i,b*b%p,t*b*b%p,r*b%p
    return r

def order_candidates(p,a,P):
    T=math.isqrt(4*p); lo=p+1-T; hi=p+1+T; width=hi-lo+1
    m=math.isqrt(width)+1
    baby={}; R=None
    for j in range(m):
        if R not in baby:baby[R]=j
        R=padd(p,a,R,P)
    Gm=pmul(p,a,m,P); cur=pmul(p,a,lo,P)
    sols=[]
    for i in range((width+m-1)//m+1):
        target=None if cur is None else (cur[0],(-cur[1])%p)
        if target in baby:
            k=lo+i*m+baby[target]
            if k<=hi and pmul(p,a,k,P) is None and k not in sols:sols.append(k)
        cur=padd(p,a,cur,Gm)
    return sols

def random_curve_order(p,rng):
    while True:
        a=rng.randrange(p); b=rng.randrange(p)
        if (4*a*a*a+27*b*b)%p==0:continue
        while True:
            x=rng.randrange(p); rhs=(x*x*x+a*x+b)%p
            if rhs and pow(rhs,(p-1)//2,p)==1:
                y=sqrt_mod(rhs,p); break
        sols=order_candidates(p,a,(x,y))
        if len(sols)==1:
            N=sols[0]
            assert abs(N-(p+1))<=2*math.isqrt(p)
            return dict(p=p,a=a,b=b,P=[x,y],N=N)
        # if the point misses cofactor and yields >1 candidate, retry a fresh point/curve

if __name__=='__main__':
    import random,time,json
    cs=json.load(open('dsflash-ed1c55/t1002_sample.json'))
    r44=[x['r'] for x in cs if x['bin']=='44-44'][:2]
    for r in r44:
        t=time.time(); rng=random.Random(42)
        for j in range(3):
            c=random_curve_order(r,rng); print('r',r,'N',c['N'],'bits',c['N'].bit_length(),'seconds',round(time.time()-t,3))
            print('N smooth5000?',max(__import__('functools').reduce(lambda a,b:a*b, [],1) if False else [1]))
