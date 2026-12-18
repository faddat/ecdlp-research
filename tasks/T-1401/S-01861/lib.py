import math, numpy as np, random, subprocess, os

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

def logsf_chi2(x, df):
    """log of P(chi2_df >= x), via regularized upper incomplete gamma Q(df/2, x/2), log-space."""
    a=df/2.0; z=x/2.0
    if z<=0: return 0.0
    lg=math.lgamma(a)
    if z < a+1:   # series for P, then Q=1-P
        s=1.0/a; t=s; k=0
        while abs(t)>1e-17*abs(s):
            k+=1; t*=z/(a+k); s+=t
        P=math.exp(-z+a*math.log(z)-lg+math.log(s))
        return math.log1p(-P) if P<1 else -745.0
    # continued fraction (Lentz) for Q
    tiny=1e-300
    b=z+1-a; c=1/tiny; d=1/b; h=d
    for i in range(1,100000):
        an=-i*(i-a); b+=2
        d=an*d+b; d=tiny if abs(d)<tiny else d
        c=b+an/c; c=tiny if abs(c)<tiny else c
        d=1/d; de=d*c; h*=de
        if abs(de-1)<1e-15: break
    return -z+a*math.log(z)-lg+math.log(h)

def chi2_table(tab):
    tab=np.asarray(tab,dtype=np.float64)
    tab=tab[tab.sum(1)>0][:,tab.sum(0)>0]
    n=tab.sum(); r=tab.sum(1,keepdims=True); c=tab.sum(0,keepdims=True)
    e=r*c/n
    stat=((tab-e)**2/e).sum(); df=(tab.shape[0]-1)*(tab.shape[1]-1)
    return stat,df,logsf_chi2(stat,df)

def count_points(p,a,b):
    xs=np.arange(p,dtype=np.int64)
    f=(xs*xs%p*xs+a*xs+b)%p
    qr=np.zeros(p,dtype=np.int8)   # +1 for nonzero QR, -1 non-residue, 0 zero
    ys=np.arange(1,(p-1)//2+1,dtype=np.int64)
    sq=ys*ys%p
    qr[sq]=1
    qr[1:][qr[1:]==0]=-1
    leg=qr[f].astype(np.int64)
    return p+1+int(leg.sum())

def sqrt_table(p):
    ys=np.arange(p,dtype=np.int64); t=np.full(p,-1,dtype=np.int64); t[ys*ys%p]=ys; return t
