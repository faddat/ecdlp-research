# Instance generator for T-1430: random prime-order curves y^2=x^3+ax+b over F_p (general, a != 0), 40/44/48-bit p.
# Order by BSGS on the trace for a random point (unique t when the point has prime order > 4 sqrt p).
import random, math, json, sys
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
    if P[0]==Q[0]:
        if (P[1]+Q[1])%p==0: return None
        l=(3*P[0]*P[0]+a)*pow(2*P[1],-1,p)%p
    else: l=(Q[1]-P[1])*pow(Q[0]-P[0],-1,p)%p
    x=(l*l-P[0]-Q[0])%p; return (x,(l*(P[0]-x)-P[1])%p)
def neg(P,p): return None if P is None else (P[0],(-P[1])%p)
def mul(k,P,a,p):
    if k<0: return mul(-k,neg(P,p),a,p)
    R=None
    while k:
        if k&1: R=add(R,P,a,p)
        P=add(P,P,a,p); k>>=1
    return R
def trace_candidates(P,a,p):
    """all t in [-2sqrt p, 2sqrt p] with (p+1)P = tP, by BSGS."""
    B=2*math.isqrt(p)+2; m=math.isqrt(2*B)+1
    Qp=mul(p+1,P,a,p)
    baby={}; R=None
    for j in range(m+1):
        baby.setdefault(R,[]).append(j); R=add(R,P,a,p)
    # t = i*(2m+1)... use t = u + v*(2m+1)? simpler: t in [-B,B]: t = g*m' + j with j in [-m,m]
    step=2*m+1; G=mul(step,P,a,p); out=[]
    # Qp - tP = O  <=>  Qp = tP ; write t = c*step + j, j in [-m,m]; Qp - c*G = jP
    c0=-(B//step)-1; cur=add(Qp,neg(mul(c0,G,a,p) if c0>=0 else neg(mul(-c0,G,a,p),p),p),a,p) if False else None
    cur=add(Qp, neg(mul(abs(c0),G,a,p),p) if c0>=0 else mul(abs(c0),G,a,p), a, p)   # Qp - c0*G
    for c in range(c0,(B//step)+2):
        # cur = Qp - c*G ; need cur == jP, j in [-m,m]
        for j in baby.get(cur,[]): out.append(c*step+j)
        for j in baby.get(neg(cur,p),[]): out.append(c*step-j)
        cur=add(cur,neg(G,p),a,p)
    return sorted(set(t for t in out if abs(t)<=B))
def rand_point(a,b,p,rng):
    while True:
        x=rng.randrange(p); f=(x**3+a*x+b)%p
        if pow(f,(p-1)//2,p)!=1: continue
        # Tonelli-Shanks
        if p%4==3: y=pow(f,(p+1)//4,p)
        else:
            q=p-1;s=0
            while q%2==0: q//=2;s+=1
            z=2
            while pow(z,(p-1)//2,p)!=p-1: z+=1
            M,c,t,R=s,pow(z,q,p),pow(f,q,p),pow(f,(q+1)//2,p)
            while t!=1:
                i=0;tt=t
                while tt!=1: tt=tt*tt%p;i+=1
                bb=pow(c,1<<(M-i-1),p); M=i;c=bb*bb%p;t=t*c%p;R=R*bb%p
            y=R
        if y*y%p==f and y!=0: return (x,y)
def gen_curve(bits,rng):
    while True:
        p=rng.randrange(int(0.8*2**bits),2**bits)|1
        if not is_prime(p): continue
        a=rng.randrange(1,p); b=rng.randrange(1,p)
        if (4*a**3+27*b*b)%p==0: continue
        P=rand_point(a,b,p,rng)
        for t in trace_candidates(P,a,p):
            N=p+1-t
            if is_prime(N) and N!=p and mul(N,P,a,p) is None:
                return dict(p=p,a=a,b=b,r=N,P=P)
def make(bits,ncurves,nq,seed):
    rng=random.Random(seed); out=[]
    for ci in range(ncurves):
        c=gen_curve(bits,rng)
        for qi in range(nq):
            k=rng.randrange(1,c['r']); Q=mul(k,c['P'],c['a'],c['p'])
            out.append(dict(bits=bits,p=c['p'],a=c['a'],b=c['b'],r=c['r'],P=list(c['P']),Q=list(Q),k=k,seed=rng.randrange(1,2**62)))
    return out
if __name__=="__main__":
    ncurves,nq=int(sys.argv[1]),int(sys.argv[2]); allv=[]
    for bits in (40,44,48): allv+=make(bits,ncurves,nq,4242+bits)
    json.dump(allv,open("instances.json","w"),separators=(',',':'))
    with open("instances.txt","w") as f:
        for i,d in enumerate(allv):
            f.write("%d %d %d %d %d %d %d %d %d %d\n"%(i,d['p'],d['a'],d['r'],d['P'][0],d['P'][1],d['Q'][0],d['Q'][1],d['seed'],d['b']))
    print(len(allv),"instances")
