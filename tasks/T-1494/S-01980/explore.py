import itertools, math, sys, random
def is_prime(n): return n>1 and all(n%q for q in range(2,int(n**.5)+1))
def add(P,Q,a,p):
    if P is None: return Q
    if Q is None: return P
    if P[0]==Q[0]:
        if (P[1]+Q[1])%p==0: return None
        l=(3*P[0]*P[0]+a)*pow(2*P[1],-1,p)%p
    else: l=(Q[1]-P[1])*pow(Q[0]-P[0],-1,p)%p
    x=(l*l-P[0]-Q[0])%p; return (x,(l*(P[0]-x)-P[1])%p)
def count(p,a,b): return 1+sum(1 for x in range(p) for y in range(p) if (y*y-(x**3+a*x+b))%p==0)
def curve_data(p,a,b,r):
    pts=[(x,y) for x in range(p) for y in range(p) if (y*y-(x**3+a*x+b))%p==0]
    P=pts[0]
    for Pt in pts:
        R=None; ok=True
        for n in range(1,r+1):
            R=add(R,Pt,a,p)
        if R is None: P=Pt; break
    xs=[]; R=None; seq=[]
    for n in range(1,(r-1)//2+1):
        R=add(R,P,a,p); seq.append((R[0],n))
    return seq
def minimal_t(p,seq,N):
    """exact minimal #terms of f in F_p[x] (exponents 0..p-2 on nonzero x) agreeing with n on >=N of the pts"""
    pts=[(x,n%p) for x,n in seq]
    h=len(pts); exps=range(p-1)
    cols={s:[pow(x,s,p) for x,_ in pts] for s in exps}
    g=[n for _,n in pts]
    for t in range(1,h+1):
        best=0
        for S in itertools.combinations(exps,t):
            for R in itertools.combinations(range(h),t):
                # solve M_R c = g_R mod p by Gaussian elimination
                M=[[cols[s][i] for s in S]+[g[i]] for i in R]
                ok=True
                for c in range(t):
                    piv=None
                    for rr in range(c,t):
                        if M[rr][c]%p: piv=rr;break
                    if piv is None: ok=False;break
                    M[c],M[piv]=M[piv],M[c]; iv=pow(M[c][c],-1,p)
                    M[c]=[v*iv%p for v in M[c]]
                    for rr in range(t):
                        if rr!=c and M[rr][c]:
                            f=M[rr][c]; M[rr]=[(v-f*w)%p for v,w in zip(M[rr],M[c])]
                if not ok: continue
                coef=[M[i][t] for i in range(t)]
                agree=sum(1 for i in range(h) if sum(coef[j]*cols[S[j]][i] for j in range(t))%p==g[i])
                if agree>best:
                    best=agree
                    if best>=N: return t
    return None
if __name__=="__main__":
    # p=13, b with order 7 ; p=19 with order 13
    for (p,a,b) in ((13,0,None),(19,0,None)):
        for bb in range(1,p):
            r=count(p,0,bb)
            if is_prime(r) and r!=p:
                seq=curve_data(p,0,bb,r); h=len(seq)
                print("p",p,"b",bb,"r",r,"h",h,[ (f,minimal_t(p,seq,max(1,int(f*h)))) for f in (.25,.5,.75,1.0)],flush=True)
                break
