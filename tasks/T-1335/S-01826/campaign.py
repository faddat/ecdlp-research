import json, math, random, sys, time
from fractions import Fraction
from lll import lll
from cop import s3coeffs, build
from gen_curves_lib import add, mul, sqrtmod
def ceil_pow(p,d):
    x=int(round(p**d)); 
    while x**1<p**d: x+=1
    return x
def detint(M):
    # Bareiss determinant over Z
    n=len(M); M=[r[:] for r in M]; sign=1; prev=1
    for k in range(n-1):
        if M[k][k]==0:
            for i in range(k+1,n):
                if M[i][k]!=0: M[k],M[i]=M[i],M[k]; sign=-sign;break
            else: return 0
        for i in range(k+1,n):
            for j in range(k+1,n):
                M[i][j]=(M[i][j]*M[k][k]-M[i][k]*M[k][j])//prev
        prev=M[k][k]
    return sign*M[n-1][n-1]
def sylv(f,g):
    # f,g lists of coeffs high->low (ints)
    m=len(f)-1;n=len(g)-1;N=m+n
    M=[]
    for i in range(n): M.append([0]*i+f+[0]*(N-m-1-i))
    for i in range(m): M.append([0]*i+g+[0]*(N-n-1-i))
    return detint(M)
def evalx1(h,t):
    # h: dict (i,j)->c ; returns list over j of coefficient in x2 (low->high) after substituting x1=t
    deg=max(j for (i,j) in h)
    cs=[0]*(deg+1)
    for (i,j),c in h.items(): cs[j]+=c*t**i
    return cs
def interp(xs,ys):
    # Lagrange -> Fraction coefficients (low->high)
    n=len(xs); coeffs=[Fraction(0)]*n
    for i in range(n):
        num=[Fraction(1)]; den=Fraction(1)
        for j in range(n):
            if j==i: continue
            num=[ (num[k-1] if k>0 else 0) - xs[j]*(num[k] if k<len(num) else 0) for k in range(len(num)+1)]
            den*=(xs[i]-xs[j])
        for k in range(n): coeffs[k]+=Fraction(ys[i])*num[k]/den
    return coeffs
def solve_pair(h1,h2,X):
    d1=max(j for (i,j) in h1);d2=max(j for (i,j) in h2)
    dx=max(i for (i,j) in h1)*d2+max(i for (i,j) in h2)*d1
    xs=list(range(-(dx//2)-1,dx-(dx//2)+1))[:dx+1]
    ys=[]
    for t in xs:
        f=evalx1(h1,t)[::-1];g=evalx1(h2,t)[::-1]
        # formal degrees d1,d2 (pad)
        f=[0]*(d1+1-len(f))+f; g=[0]*(d2+1-len(g))+g
        ys.append(sylv(f,g))
    if all(y==0 for y in ys): return None   # resultant identically zero => dependent
    co=interp(xs,ys); den=1
    for c in co: den=den*c.denominator//math.gcd(den,c.denominator)
    ico=[int(c*den) for c in co]
    roots=[t for t in range(-X,X+1) if sum(c*t**k for k,c in enumerate(ico))==0]
    sols=[]
    for t in roots:
        f=evalx1(h1,t);g=evalx1(h2,t)
        for u in range(-X,X+1):
            if sum(c*u**k for k,c in enumerate(f))==0 and sum(c*u**k for k,c in enumerate(g))==0: sols.append((t,u))
    return sols
def run(curve,delta,m,n,trial,seed):
    p,A,B,r,P=curve["p"],curve["A"],curve["B"],curve["r"],tuple(curve["P"])
    rng=random.Random(f"{seed}-{curve['bits']}-{delta}-{m}-{trial}")
    X=ceil_pow(p,delta)
    def small_point():
        while True:
            x=rng.randrange(1,X); y=sqrtmod(x**3+A*x+B,p)
            if y is not None and y!=0: return (x,y if rng.random()<.5 else p-y)
    while True:
        P1=small_point();P2=small_point();Q=add(P1,P2,A,p)
        if Q is not None and P1[0]!=P2[0]: break
    xq=Q[0]; f=s3coeffs(A,B,xq,p)
    assert (sum(c*pow(P1[0],i,p)*pow(P2[0],j,p) for (i,j),c in f.items()))%p==0
    S,rows=build(f,p,m,n,X,X); idx={s:t for t,s in enumerate(S)}
    t0=time.time(); R=lll(rows); tl=time.time()-t0
    bound=p**m/math.isqrt(len(S)); 
    polys=[]; vanish=0; hg=0
    for v in R:
        nrm2=sum(a*a for a in v)
        h={}
        for t,(i,j) in enumerate(S):
            if v[t]: h[(i,j)]=v[t]//(X**i*X**j)
        val=sum(c*P1[0]**i*P2[0]**j for (i,j),c in h.items())
        if val==0 and h: vanish+=1
        if nrm2*len(S)<p**(2*m) and h: hg+=1; polys.append(h)
    rec=False; indep=False; sols=None
    pairs=[(a,b) for a in range(min(4,len(polys))) for b in range(a+1,len(polys))][:12]
    for a,b in pairs:
        s=solve_pair(polys[a],polys[b],X)
        if s is None: continue
        indep=True; sols=s
        for (u,w) in s:
            if (u,w) in ((P1[0],P2[0]),(P2[0],P1[0])): rec=True
        if rec: break
    # verify exact recovery via curve points when found
    ok_pts=False
    if rec:
        for (u,w) in sols:
            y1=sqrtmod(u**3+A*u+B,p);y2=sqrtmod(w**3+A*w+B,p)
            if y1 is None or y2 is None: continue
            for s1 in (y1,p-y1):
                for s2 in (y2,p-y2):
                    S2=add((u%p,s1),(w%p,s2),A,p)
                    if S2 is not None and S2[0]==xq: ok_pts=True
    return {"bits":curve["bits"],"delta":delta,"m":m,"n":n,"dim":len(S),"trial":trial,"X":X,"x1":P1[0],"x2":P2[0],"lll_s":round(tl,2),
            "hg_vectors":hg,"vanishing_vectors":vanish,"independent_pair":indep,"recovered":bool(rec and ok_pts)}
if __name__=="__main__":
    curves=json.load(open("curves.json")); ci=int(sys.argv[1]);m=int(sys.argv[2]);n=int(sys.argv[3]);inst=int(sys.argv[4])
    for delta in (0.12,0.16,0.20,0.25,0.30,0.35):
        for t in range(inst):
            print(json.dumps(run(curves[ci],delta,m,n,t,1)),flush=True)
