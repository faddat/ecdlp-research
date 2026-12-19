# Instance generator for T-1411: prime-order j=0 curves y^2=x^3+b over F_p, p = 7 mod 12.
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
def add(P,Q,p):
    if P is None: return Q
    if Q is None: return P
    if P[0]==Q[0]:
        if (P[1]+Q[1])%p==0: return None
        l=3*P[0]*P[0]*pow(2*P[1],-1,p)%p
    else: l=(Q[1]-P[1])*pow(Q[0]-P[0],-1,p)%p
    x=(l*l-P[0]-Q[0])%p; return (x,(l*(P[0]-x)-P[1])%p)
def mul(k,P,p):
    R=None
    while k:
        if k&1: R=add(R,P,p)
        P=add(P,P,p); k>>=1
    return R
def cornacchia_u3v(p):
    """p = u^2+3v^2 for p = 1 mod 3."""
    g=2
    while True:
        w=pow(g,(p-1)//3,p)
        if w!=1: break
        g+=1
    r0=(2*w+1)%p     # sqrt(-3)
    if r0<p//2+1: r0=p-r0
    a,b=p,r0; lim=math.isqrt(p)
    while b>lim: a,b=b,a%b
    u=b; rem=p-u*u
    assert rem%3==0
    v=math.isqrt(rem//3); assert u*u+3*v*v==p
    return u,v
def gen_curve(bits,rng):
    while True:
        p=rng.randrange(int(0.8*2**bits),2**bits)
        if p%12!=7 or not is_prime(p): continue
        u,v=cornacchia_u3v(p)
        cand=[]
        for T in {2*u,-2*u,u+3*v,-(u+3*v),u-3*v,-(u-3*v)}:
            N=p+1-T
            if is_prime(N) and N!=p: cand.append(N)
        if not cand: continue
        N=rng.choice(cand)
        for _ in range(400):
            b=rng.randrange(1,p)
            x=rng.randrange(1,p); y2=(x**3+b)%p; y=pow(y2,(p+1)//4,p)
            if y*y%p!=y2: continue
            P=(x,y)
            if mul(N,P,p) is None: return dict(p=p,b=b,r=N,P=P)
def cube_root_unity(m,rng):
    while True:
        g=rng.randrange(2,m); w=pow(g,(m-1)//3,m)
        if w!=1: return w
def make_instances(bits,ncurves,nq,seed):
    rng=random.Random(seed); out=[]
    for ci in range(ncurves):
        c=gen_curve(bits,rng); p,b,r,P=c['p'],c['b'],c['r'],c['P']
        beta=cube_root_unity(p,rng); phiP=(beta*P[0]%p,P[1])
        lam=cube_root_unity(r,rng)
        if mul(lam,P,p)!=phiP: lam=lam*lam%r
        assert mul(lam,P,p)==phiP and (lam*lam+lam+1)%r==0 and (beta*beta+beta+1)%p==0
        for qi in range(nq):
            k=rng.randrange(1,r); Q=mul(k,P,p)
            out.append(dict(bits=bits,curve=ci,p=p,b=b,r=r,P=list(P),Q=list(Q),beta=beta,lam=lam,k=k,seed=rng.randrange(1,2**62)))
    return out
if __name__=="__main__":
    ncurves,nq=int(sys.argv[1]),int(sys.argv[2]); allv=[]
    for bits in (40,44,48):
        allv+=make_instances(bits,ncurves,nq,777+bits)
    json.dump(allv,open("instances.json","w"))
    with open("instances.txt","w") as f:
        for i,d in enumerate(allv):
            f.write("%d %d %d %d %d %d %d %d %d %d %d\n"%(i,d['p'],d['b'],d['r'],d['P'][0],d['P'][1],d['Q'][0],d['Q'][1],d['beta'],d['lam'],d['seed']))
    print(len(allv),"instances")
