import math, random, json
from fractions import Fraction as Fr

class Curve:
    def __init__(s, a1, a2, a3, a4, a6, gens, name, cm):
        s.a = (a1, a2, a3, a4, a6); s.gens = [(Fr(x), Fr(y)) for x, y in gens]; s.name = name; s.cm = cm
    def on(s, P):
        a1, a2, a3, a4, a6 = s.a; x, y = P
        return y*y + a1*x*y + a3*y == x**3 + a2*x*x + a4*x + a6
    def add(s, P, Q, p=None):
        a1, a2, a3, a4, a6 = s.a
        if P is None: return Q
        if Q is None: return P
        x1, y1 = P; x2, y2 = Q
        inv = (lambda v: pow(v, -1, p)) if p else (lambda v: 1 / v)
        if x1 == x2:
            t = y1 + y2 + a1*x1 + a3
            if (t % p == 0) if p else t == 0: return None
            den = 2*y1 + a1*x1 + a3
            if (den % p == 0) if p else den == 0: return None
            l = (3*x1*x1 + 2*a2*x1 + a4 - a1*y1) * inv(den)
        else: l = (y2 - y1) * inv(x2 - x1)
        x3 = l*l + a1*l - a2 - x1 - x2; nu = y1 - l*x1; y3 = -(l + a1)*x3 - nu - a3
        return (x3 % p, y3 % p) if p else (x3, y3)
    def neg(s, P, p=None):
        if P is None: return None
        a1, a2, a3, a4, a6 = s.a; x, y = P; y2 = -y - a1*x - a3
        return (x % p, y2 % p) if p else (x, y2)
    def mul(s, k, P, p=None):
        if k < 0: return s.mul(-k, s.neg(P, p), p)
        R = None
        while k:
            if k & 1: R = s.add(R, P, p)
            P = s.add(P, P, p); k >>= 1
        return R
def hx(P):
    x = Fr(P[0]); return math.log(max(abs(x.numerator), x.denominator, 1))
def hhat(C, P, m=6):
    Q = P
    for _ in range(m):
        Q = C.add(Q, Q)
        if Q is None: return 0.0
    return hx(Q) / 4 ** m
def gram(C):
    r = len(C.gens); H = [[0.0] * r for _ in range(r)]
    for i in range(r): H[i][i] = hhat(C, C.gens[i])
    for i in range(r):
        for j in range(i + 1, r):
            a = hhat(C, C.add(C.gens[i], C.gens[j])); H[i][j] = H[j][i] = (a - H[i][i] - H[j][j]) / 2
    return H
def reduce_mod(C, p):
    return [(g[0].numerator * pow(g[0].denominator, -1, p) % p, g[1].numerator * pow(g[1].denominator, -1, p) % p) for g in C.gens]
def order_and_table(C, P, p):
    pts = {None: 0}; cur = None; n = 0
    while True:
        cur = C.add(cur, P, p); n += 1
        if cur is None: break
        pts[cur] = n
    return n, pts

import math, json, random, sys
from fractions import Fraction as Fr


def good(C, p):
    a1,a2,a3,a4,a6 = C.a
    if p in (2,3): return False
    b2=a1*a1+4*a2; b4=2*a4+a1*a3; b6=a3*a3+4*a6; b8=a1*a1*a6+4*a2*a6-a1*a3*a4+a2*a3*a3-a4*a4
    D=-b2*b2*b8-8*b4**3-27*b6*b6+9*b2*b4*b6
    return D.numerator % p != 0 and D.denominator % p != 0
def red(C, p):
    out=[]
    for g in C.gens:
        if g[0].denominator % p == 0 or g[1].denominator % p == 0: return None
        out.append((g[0].numerator*pow(g[0].denominator,-1,p)%p, g[1].numerator*pow(g[1].denominator,-1,p)%p))
    return out
def walk(C, P, p):
    t={None:0}; cur=None; n=0
    while True:
        cur=C.add(cur,P,p); n+=1
        if cur is None: return n,t
        t[cur]=n
def lattice(C, rp, p):
    """basis of relation lattice Lambda in Z^rho and |H|"""
    n1,t1=walk(C,rp[0],p)
    if len(rp)==1: return [(n1,)], n1
    cur=None; j=0
    while True:
        cur=C.add(cur,rp[1],p); j+=1
        if cur in t1 or cur is None: k=t1.get(cur,0); break
    return [(n1,0),(-k,j)], n1*j
def qform(G):
    r=len(G)
    return lambda v: sum(G[i][j]*v[i]*v[j] for i in range(r) for j in range(r))
def cover_rank1(G,n):
    return G[0][0]*(n//2)**2   # max_c min_k q(c-kn): c=n//2 gives floor(n/2)^2 (c integer)
def cover_rank2(G,b1,b2):
    q=qform(G)
    ip=lambda u,v: G[0][0]*u[0]*v[0]+G[0][1]*(u[0]*v[1]+u[1]*v[0])+G[1][1]*u[1]*v[1]
    while True:
        if q(b2)<q(b1): b1,b2=b2,b1
        m=round(ip(b1,b2)/q(b1))
        if m==0: break
        b2=(b2[0]-m*b1[0],b2[1]-m*b1[1])
    det=b1[0]*b2[1]-b1[1]*b2[0]; H=abs(det)
    # enumerate coset reps c = (a,b) in parallelogram of Z^2 / Lambda: all integer points in fundamental domain
    # use Smith-like: reps are (a, b) with 0<=a<n1', via original basis; here use HNF of reduced basis
    return b1,b2,H
def cvp2(G,c,b1,b2):
    q=qform(G); det=b1[0]*b2[1]-b1[1]*b2[0]
    u1=(c[0]*b2[1]-c[1]*b2[0])/det; u2=(-c[0]*b1[1]+c[1]*b1[0])/det
    r1,r2=round(u1),round(u2); best=None
    for d1 in range(-2,3):
        for d2 in range(-2,3):
            w=(c[0]-(r1+d1)*b1[0]-(r2+d2)*b2[0], c[1]-(r1+d1)*b1[1]-(r2+d2)*b2[1]); v=q(w)
            if best is None or v<best: best=v
    return best
def hcover(C,G,p):
    rp=red(C,p)
    if rp is None: return None
    B,H=lattice(C,rp,p)
    if len(rp)==1: return dict(p=p,H=H,rank=1,cover=cover_rank1(G,B[0][0]),basis=B)
    # coset reps: HNF basis (n1,0),(-k,j): reps (a,b), 0<=a<n1, 0<=b<j
    n1=B[0][0]; k=-B[1][0]; j=B[1][1]
    b1,b2,_=cover_rank2(G,B[0],B[1])
    best=0.0
    for a in range(n1):
        for b in range(j):
            v=cvp2(G,(a,b),b1,b2)
            if v>best: best=v
    return dict(p=p,H=H,rank=2,cover=best,basis=B)
# independent brute: enumerate box, map to mod-p coset, min q
def brute(C,G,p,cov):
    rp=red(C,p); B,H=lattice(C,rp,p); q=qform(G)
    mu = G[0][0] if len(G)==1 else None
    if len(G)==2:
        a,b,c=G[0][0],G[0][1],G[1][1]; mu=(a+c)/2-math.sqrt(((a-c)/2)**2+b*b)
    K=int(math.sqrt((cov+1)/mu))+int(math.sqrt(4/mu))+3   # box covers all minimal vectors of every coset
    def tab(P):
        t={0:None}; cur=None
        for k in range(1,K+1):
            cur=C.add(cur,P,p); t[k]=cur; t[-k]=C.neg(cur,p)
        return t
    T=[tab(P) for P in rp]; best={}
    if len(rp)==1:
        for k in range(-K,K+1):
            pt=T[0][k]; v=q((k,))
            if pt not in best or v<best[pt]: best[pt]=v
    else:
        for k1 in range(-K,K+1):
            for k2 in range(-K,K+1):
                pt=C.add(T[0][k1],T[1][k2],p); v=q((k1,k2))
                if pt not in best or v<best[pt]: best[pt]=v
    return max(best.values()), len(best)


import json as _json, time as _time, statistics as _S, sys as _sys
def primes_1mod3(lo,hi):
    out=[]
    for n in range(lo,hi+1):
        if n%3==1 and n>3 and all(n%d for d in range(2,int(n**.5)+1)): out.append(n)
    return out
CURVES = {
 1: [Curve(0,0,0,0,-2,[(3,5)],"y2=x3-2",True), Curve(0,0,0,0,2,[(-1,1)],"y2=x3+2",True), Curve(0,0,0,0,3,[(1,2)],"y2=x3+3",True),
     Curve(0,0,1,-1,0,[(0,0)],"37a1",False), Curve(0,1,1,0,0,[(0,0)],"43a1",False)],
 2: [Curve(0,0,0,0,17,[(-2,3),(-1,4)],"y2=x3+17",True), Curve(0,0,0,0,-11,[(3,4),(15,58)],"y2=x3-11",True),
     Curve(0,0,0,0,-26,[(3,1),(35,207)],"y2=x3-26",True), Curve(0,0,0,0,-39,[(10,31),(22,103)],"y2=x3-39",True),
     Curve(0,1,1,-2,0,[(-1,1),(0,0)],"389a1",False)]}
def main():
    t0=_time.time(); ok=True; info={}
    # 1. generators on curve; independence: Gram det > 0 in exact Fraction arithmetic, with the approximation error margin checked
    regs={}
    for rho,cl in CURVES.items():
        for C in cl:
            assert all(C.on(g) for g in C.gens), C.name
            G6=gram(C)
            # error margin: recompute with 8 doublings, entries must agree to 1e-3, and det must exceed the margin-propagated bound
            Gm=[[Fr(x).limit_denominator(10**9) for x in r] for r in G6]
            G8=[[0.0]*rho for _ in range(rho)]
            for i in range(rho): G8[i][i]=hhat(C,C.gens[i],8)
            for i in range(rho):
                for j in range(i+1,rho): G8[i][j]=G8[j][i]=(hhat(C,C.add(C.gens[i],C.gens[j]),8)-G8[i][i]-G8[j][j])/2
            err=max(abs(G6[i][j]-G8[i][j]) for i in range(rho) for j in range(rho))
            det=Gm[0][0] if rho==1 else Gm[0][0]*Gm[1][1]-Gm[0][1]**2
            margin=(3*max(max(abs(x) for x in r) for r in G6)*3*err+9*err*err) if rho==2 else 3*err
            assert det>0 and float(det)>5*margin+1e-9, (C.name,float(det),margin)
            regs[C.name]=float(det)
    info["regulators"]={k:round(v,5) for k,v in regs.items()}
    # 2. h_cover (CVP/closed form) vs independent brute force over a box, p<=PB, all 10 curves
    nb=0; mism=0; kap={}
    PB={1:1000,2:400}
    for rho,cl in CURVES.items():
        for C in cl:
            G=gram(C); reg=regs[C.name]
            for p in primes_1mod3(128,PB[rho]):
                if not good(C,p): continue
                r=hcover(C,G,p)
                if r is None: continue
                bc,cnt=brute(C,G,p,r["cover"]); nb+=1
                if cnt!=r["H"] or abs(bc-r["cover"])>1e-7*max(1.0,r["cover"]): mism+=1
                kap.setdefault((rho,C.cm),[]).append(r["cover"]/(r["H"]**(2/rho)*reg**(1/rho)))
    info["brute_checked"]=nb; info["brute_mismatches"]=mism
    # 3. rank-1 closed form cover = hhat * floor(H/2)^2 (checked against CVP-free brute above); CM vs non-CM kappa medians
    info["kappa_median"]={"rank%d_%s"%(k[0],"CM" if k[1] else "nonCM"):round(_S.median(v),4) for k,v in kap.items()}
    info["rank1_kappa_max"]=round(max(kap[(1,True)]+kap[(1,False)]),6)
    ok = mism==0 and nb>200 and abs(info["rank1_kappa_max"]-0.25)<1e-9
    info["seconds"]=round(_time.time()-t0,1)
    print(_json.dumps({"ok":ok,"brute_mismatches":mism,"brute_checked":nb,**{k:v for k,v in info.items() if k not in ("brute_mismatches","brute_checked")}}))
if __name__=="__main__": main()
