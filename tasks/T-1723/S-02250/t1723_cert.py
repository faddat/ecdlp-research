#!/usr/bin/env python3
"""T-1723 certified computation: sup-norm covering radius f(theta) of the unimodular
family A_theta = L^{-1} R_theta L over one period [0,60deg], equality case at 30deg,
and the integer consequence 3*M^2 <= r. stdlib only, deterministic."""
import math
from fractions import Fraction as F

SQ3 = math.sqrt(3.0)
I11, I12 = 1.0, -1.0/SQ3
I21, I22 = 0.0, 2.0/SQ3          # L^{-1} = [[1,-1/sqrt3],[0,2/sqrt3]]

def A_theta(theta):
    c,s = math.cos(theta), math.sin(theta)
    # B = R_theta * L, L=[[1,1/2],[0,sqrt3/2]]
    b11 = c*1.0 - s*0.0;        b12 = c*0.5 - s*SQ3/2
    b21 = s*1.0 + c*0.0;        b22 = s*0.5 + c*SQ3/2
    return (I11*b11+I12*b21, I11*b12+I12*b22, I21*b11+I22*b21, I21*b12+I22*b22)

def dA_theta(theta):
    c,s = math.cos(theta), math.sin(theta)
    db11 = -s;              db12 = -c*SQ3/2
    db21 = c;               db22 = s*SQ3/2 - 0.0
    # d/dtheta of L^{-1} B:
    return (I11*db11+I12*db21, I11*db12+I12*db22, I21*db11+I22*db21, I21*db12+I22*db22)

def gmax_grid(A, n=121):
    """lower bound of covering radius: max over grid z in F of min_{3x3 block} ||z-l||inf,
    plus rigorous cell-move upper slack."""
    v1=(A[0],A[2]); v2=(A[1],A[3])
    S=[]
    for m in (-1,0,1):
        for n2 in (-1,0,1):
            S.append((m*v1[0]+n2*v2[0], m*v1[1]+n2*v2[1]))
    worst=0.0
    for i in range(n+1):
        s=-0.5+i/n
        for j in range(n+1):
            t=-0.5+j/n
            zx=s*v1[0]+t*v2[0]; zy=s*v1[1]+t*v2[1]
            d=min(max(abs(zx-lx),abs(zy-ly)) for (lx,ly) in S)
            if d>worst: worst=d
    move=( (0.5/n)*max(abs(v1[0]),abs(v1[1])) + (0.5/n)*max(abs(v2[0]),abs(v2[1])) )
    return worst, move

def exact_f30():
    """exact covering radius of A_30 Z^2. A_30 = (1/sqrt3) * M0 with M0 integer;
    covering radius scales linearly => f30 = rho(M0)/sqrt3 with rho exact over Fractions."""
    # A_30 entries: cos=√3/2, sin=1/2 -> computed symbolically: A30 = (1/√3)[[1,-1],[1,2]]
    # verify numerically
    a=A_theta(math.pi/6)
    M0=[(F(1),F(-1)),(F(1),F(2))]
    scaled=[(abs(float(x))/ (1/SQ3)) for x in (a[0],a[1],a[2],a[3])]
    v1=(M0[0][0],M0[1][0]); v2=(M0[0][1],M0[1][1])
    S=[]
    for m in (-1,0,1):
        for n in (-1,0,1):
            S.append((m*v1[0]+n*v2[0], m*v1[1]+n*v2[1]))
    # candidate farthest points: F vertices + pairwise bisector-line intersections
    # bisector pieces for Linf live on: x=mid, y=mid, x-y=mid, x+y=mid (constants from site pairs)
    cands=[]
    corners=[(F(-1,2)*v1[0]+F(-1,2)*v2[0], F(-1,2)*v1[1]+F(-1,2)*v2[1]),
             (F(1,2)*v1[0]+F(-1,2)*v2[0], F(1,2)*v1[1]+F(-1,2)*v2[1]),
             (F(-1,2)*v1[0]+F(1,2)*v2[0], F(-1,2)*v1[1]+F(1,2)*v2[1]),
             (F(1,2)*v1[0]+F(1,2)*v2[0], F(1,2)*v1[1]+F(1,2)*v2[1])]
    cands+=corners
    lines=[]
    k=len(S)
    for i in range(k):
        for j in range(i+1,k):
            p=S[i]; q=S[j]
            lines.append((F(1),F(0),(p[0]+q[0])/2))    # x = mid
            lines.append((F(0),F(1),(p[1]+q[1])/2))    # y = mid
            lines.append((F(1),F(-1),(p[0]-p[1]+q[0]-q[1])/2))  # x-y = mid
            lines.append((F(1),F(1),(p[0]+p[1]+q[0]+q[1])/2))   # x+y = mid
    for i in range(len(lines)):
        for j in range(i+1,len(lines)):
            a1,b1,c1=lines[i]; a2,b2,c2=lines[j]
            det=a1*b2-a2*b1
            if det==0: continue
            x=(c1*b2-c2*b1)/det; y=(a1*c2-a2*c1)/det
            cands.append((x,y))
    best=F(0)
    for (x,y) in cands:
        d=min(max(abs(x-lx),abs(y-ly)) for (lx,ly) in S)
        if d>best: best=d
    # corners of F: g value uses same formula; also clamp: farthest point must lie in F;
    # all candidates accepted (overestimate risk none: max over superset of F points could
    # exceed true; so we also intersect: keep only candidates in F)
    def inF(p):
        # solve p = s v1 + t v2, need |s|,|t| <= 1/2
        det = v1[0]*v2[1]-v1[1]*v2[0]
        if det==0: return False
        ss=(p[0]*v2[1]-p[1]*v2[0])/det
        tt=(v1[0]*p[1]-v1[1]*p[0])/det
        return -F(1,2)<=ss<=F(1,2) and -F(1,2)<=tt<=F(1,2)
    bestF=F(0)
    for (x,y) in cands:
        if not inF((x,y)): continue
        d=min(max(abs(x-lx),abs(y-ly)) for (lx,ly) in S)
        if d>bestF: bestF=d
    return bestF, best, scaled

def main():
    f30_exact, f30_cand, scaled = exact_f30()
    print("A_30 entries / (1/sqrt3):", [float(x) for x in scaled], "(expected [1,-1,1,2])")
    print("exact covering radius rho(M0) =", f30_exact, "=", float(f30_exact))
    print("f(30deg) = rho/sqrt(3) = 1/sqrt(3) *", float(f30_exact))
    print("candidate max (unclamped to F) =", float(f30_cand))
    # certified full-period sweep
    Nint=480                     # 0.125 deg intervals
    dth=math.pi/3/Nint
    # Lipschitz constant bound: max over theta of ||dA/dtheta||_{inf->inf}
    B=0.0
    for i in range(Nint*4+1):
        th=math.pi/3*i/(Nint*4)
        d=dA_theta(th)
        r1=abs(d[0])+abs(d[1]); r2=abs(d[2])+abs(d[3])
        B=max(B,r1,r2)
    print("Lipschitz bound B =",round(B,4))
    enc=0.0; worst_theta=None
    for i in range(Nint):
        th=math.pi/3*(i+0.5)/Nint
        gm,move=gmax_grid(A_theta(th))
        e=gm+move+B*dth
        if e>enc: enc=e; worst_theta=th
    print("certified enclosure: f(theta) <=", round(enc,7), "over [0,60deg]")
    print("1/sqrt(3)            =", round(1/math.sqrt(3),7))
    print("residual gap         =", round(enc-1/math.sqrt(3),7))
    print("worst interval midpoint (deg):", round(worst_theta*180/math.pi,3))
    # numerical monotonicity on [0,30deg] with the same grid
    prev=None; mono=True
    for i in range(Nint//2+1):
        gm,_=gmax_grid(A_theta(math.pi/3*i/Nint))
        if prev is not None and gm < prev - 1e-9: mono=False
        prev=gm
    print("grid-max non-decreasing on [0,30deg]:",mono)

if __name__=="__main__":
    main()
