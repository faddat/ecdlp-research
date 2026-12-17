import math
from fractions import Fraction

def dot(u,v): return sum(a*b for a,b in zip(u,v))

def gso(B):
    n=len(B); d=len(B[0]); bstar=[]; mu=[[Fraction(0)]*n for _ in range(n)]; norms=[]
    for i in range(n):
        vi=[Fraction(x) for x in B[i]]
        for j in range(i):
            num=sum(Fraction(B[i][t])*bstar[j][t] for t in range(d))
            m=num/norms[j]
            mu[i][j]=m
            vi=[vi[t]-m*bstar[j][t] for t in range(d)]
        bstar.append(vi); norms.append(sum(x*x for x in vi))
    return bstar,mu,norms

def nearest_int(fr):
    # floor(fr + 1/2), works for negative too via floor division
    return (2*fr.numerator + fr.denominator)//(2*fr.denominator)

def lll(B, delta=Fraction(3,4)):
    B=[list(map(int,row)) for row in B]
    n=len(B); d=len(B[0]); k=1
    while k<n:
        _,mu,norms=gso(B)
        for j in range(k-1,-1,-1):
            q=nearest_int(mu[k][j])
            if q:
                B[k]=[B[k][t]-q*B[j][t] for t in range(d)]
                _,mu,norms=gso(B)
        if norms[k] >= (delta - mu[k][k-1]*mu[k][k-1])*norms[k-1]:
            k+=1
        else:
            B[k],B[k-1]=B[k-1],B[k]
            k=max(k-1,1)
    return B

def svp_enum(B):
    """Exact shortest nonzero vector length squared for integer row basis B.
    Returns (best_sq_int, coeff_vector) with len(coeff)==len(B)."""
    B=[list(map(int,row)) for row in B]; n=len(B); d=len(B[0])
    _,mu,norms=gso(B)
    best=min(dot(b,b) for b in B)
    bestcoef=None
    coef=[0]*n
    # initially adopt one basis vector as incumbent (so enumeration always has a nonzero bound)
    bi=min(range(n), key=lambda i: dot(B[i],B[i]))
    bestcoef=[1 if i==bi else 0 for i in range(n)]
    nodes=[0]

    def dfs(i, partial):
        nonlocal best, bestcoef
        nodes[0]+=1
        if i<0:
            if partial>0 and partial<best:
                best=partial; bestcoef=list(coef)
            return
        center=Fraction(0)
        for j in range(i+1,n):
            center += coef[j]*mu[j][i]
        center = -center
        rem=best-partial
        if rem<=0: return
        # |ci-center| < sqrt(rem / norm_i)
        R=math.sqrt(float(rem/norms[i]))
        cf=float(center)
        lo=math.floor(cf-R)-1; hi=math.ceil(cf+R)+1
        cand=list(range(lo,hi+1))
        cand.sort(key=lambda x: abs(float(Fraction(x)-center)))
        for ci in cand:
            diff=Fraction(ci)-center
            add=diff*diff*norms[i]
            if partial+add < best:
                coef[i]=ci
                dfs(i-1, partial+add)
        coef[i]=0

    dfs(n-1, Fraction(0))
    # reconstruct exact norm of bestcoef to double-check
    if bestcoef:
        v=[sum(bestcoef[i]*B[i][t] for i in range(n)) for t in range(d)]
        assert sum(x*x for x in v)==best, (sum(x*x for x in v),best)
    return int(best), bestcoef, nodes[0]

def modular_lattice_basis(d, r):
    """Basis (rows) of {c in Z^k : sum c_i d_i = 0 mod r}, covolume r."""
    k=len(d)
    inv=pow(d[-1] % r, r-2, r)
    B=[]
    for i in range(k-1):
        row=[0]*k; row[i]=1; row[-1]=(-d[i]*inv) % r; B.append(row)
    row=[0]*k; row[-1]=r; B.append(row)
    return B

def rho_of_lattice(B):
    # LLL then exact SVP over all integer vectors (criterion: exact shortest vector)
    R=lll(B)
    sq,coef,nodes=svp_enum(R)
    return math.sqrt(sq), R, sq, coef, nodes
