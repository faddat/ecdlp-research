#!/usr/bin/env python3
"""T-1832 curve/instance generator (fresh, agent g05). j=0 curves over
pseudo-Mersenne primes p=2^k-c, p=1 mod 3. All six CM traces per p give
orders of the sextic twists y^2=x^3+b; b found by random search per trace.
Deterministic seeds."""
import math,random,sys

def isprime(n):
    if n<2: return False
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n%q==0: return n==q
    d=n-1;s=0
    while d%2==0: d//=2;s+=1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x=pow(a,d,n)
        if x in (1,n-1): continue
        ok=False
        for _ in range(s-1):
            x=x*x%n
            if x==n-1: ok=True;break
        if not ok: return False
    return True

def tonelli(n,p):
    n%=p
    if n==0: return 0
    if p%4==3: y=pow(n,(p+1)//4,p); return y if y*y%p==n else None
    if pow(n,(p-1)//2,p)!=1: return None
    q=p-1;s=0
    while q%2==0: q//=2;s+=1
    z=2
    while pow(z,(p-1)//2,p)!=p-1: z+=1
    m=s;c=pow(z,q,p);t=pow(n,q,p);y=pow(n,(q+1)//2,p)
    while t!=1:
        i=0;tt=t
        while tt!=1: tt=tt*tt%p;i+=1
        b=pow(c,1<<(m-i-1),p)
        m=i;c=b*b%p;t=t*b*b%p;y=y*b%p
    return y

def add(P,Q,p):
    if P is None: return Q
    if Q is None: return P
    if P[0]==Q[0]:
        if (P[1]+Q[1])%p==0: return None
        m=3*P[0]*P[0]*pow(2*P[1],-1,p)%p
    else:
        m=(Q[1]-P[1])*pow(Q[0]-P[0],-1,p)%p
    x=(m*m-P[0]-Q[0])%p
    return (x,(m*(P[0]-x)-P[1])%p)
def mul(k,P,p):
    R=None;A=P
    while k:
        if k&1: R=add(R,A,p)
        A=add(A,A,p);k>>=1
    return R

def cornacchia(p):
    B=1
    w=2*math.isqrt(p)
    while B<=w:
        v=4*p-3*B*B
        if v>0:
            A=math.isqrt(v)
            if A*A==v and math.gcd(A,B)==1:
                return A,B
        B+=1
    return None

def rand_point(b,p,rnd):
    while True:
        x=rnd.randrange(p)
        y=tonelli((x*x%p*x+b)%p,p)
        if y is not None: return (x,y)

def gen_size(bits,ncurves,seed):
    rnd=random.Random(seed)
    out=[]
    c=3
    while len(out)<ncurves:
        p=(1<<bits)-c; c+=6   # keep p = 1 mod 3
        if p<=0: break
        if not isprime(p): continue
        fs=cornacchia(p)
        if not fs: continue
        A,B=fs
        ts=set()
        for cand in (A,-A,(A+3*B)//2 if (A+3*B)%2==0 else None,(-(A+3*B))//2 if (A+3*B)%2==0 else None,(A-3*B)//2 if (A-3*B)%2==0 else None,((3*B)-A)//2 if (3*B-A)%2==0 else None):
            if cand is None: continue
            t=cand%(p)
            ts.add(t)
        rnd.shuffle(list(ts))
        for t in sorted(ts):
            r=p+1-t
            if not isprime(r): continue
            if r<=p//2: continue           # force h=1 via Hasse
            if r==p: continue
            # find b whose curve has order r: random b, random point, check [r]P=O
            found=False
            for _ in range(60):
                b=rnd.randrange(1,p)
                P=rand_point(b,p,rnd)
                if mul(r,P,p) is None:
                    out.append(dict(bits=bits,p=p,b=b,r=r,P=list(P)))
                    found=True
                    break
            if found and len(out)>=ncurves: break
    return out

def main():
    allc=[];inst=[];gi=0
    for bits,nc,seed in ((36,20,361832),(40,20,401832),(44,20,441832)):
        cs=gen_size(bits,nc,seed)
        print('size',bits,'curves',len(cs),file=sys.stderr)
        if len(cs)<nc: sys.exit('insufficient curves for %d'%bits)
        for j,c in enumerate(cs):
            cid=bits*100+j
            allc.append('%d %d %d %d %d'%(cid,c['p'],c['b'],c['r'],c['P'][0],c['P'][1])) if False else allc.append('%d %d %d %d %d %d'%(cid,c['p'],c['b'],c['r'],c['P'][0],c['P'][1]))
        for j,c in enumerate(cs):
            for t in range(10):
                rnd3=random.Random(seed*100000+j*100+t)
                inst.append('%d %d'%(gi,rnd3.randrange(1,c['r'])))
                gi+=1
    open('curves.txt','w').write('\n'.join(allc)+'\n')
    open('inst.txt','w').write('\n'.join(inst)+'\n')
    print('curves',len(allc),'instances',len(inst),file=sys.stderr)
main()
