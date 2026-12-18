#!/usr/bin/env python3
"""T-1492: exact Lagrange interpolation coefficient spectrum for j=0 log_P and controls.
Interpolation takes S = {x([n]P): 1<=n<=h}, h=(r-1)/2, with value iota(n)=min(n,r-n)=n
(the canonical sign/least representative).  Random control is a random injection
S -> Z_r (a bijection onto a uniform h-subset of {0,...,r-1}); the j!=0 control
uses its own same-size P-multiples and exact n values."""
import random,json,time

def isprime(n):
    if n<2:return False
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n%q==0:return n==q
    d=n-1;s=0
    while d%2==0:d//=2;s+=1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x=pow(a,d,n)
        if x in (1,n-1):continue
        for _ in range(s-1):
            x=x*x%n
            if x==n-1:break
        else:return False
    return True

def add(P,Q,p,a):
    if P is None:return Q
    if Q is None:return P
    x1,y1=P;x2,y2=Q
    if x1==x2:
        if (y1+y2)%p==0:return None
        m=(3*x1*x1+a)*pow(2*y1,-1,p)%p
    else:m=(y2-y1)*pow(x2-x1,-1,p)%p
    x3=(m*m-x1-x2)%p
    return (x3,(m*(x1-x3)-y1)%p)
def mul(k,P,p,a):
    R=None
    while k:
        if k&1:R=add(R,P,p,a)
        P=add(P,P,p,a);k>>=1
    return R
def order_curve(p,a,b):
    cnt=1
    for x in range(p):
        y2=(x*x%p*x+a*x+b)%p
        if y2==0:cnt+=1
        elif pow(y2,(p-1)//2,p)==1:cnt+=2
    return cnt
def find_point(p,a,b):
    for x in range(p):
        y2=(x*x%p*x+a*x+b)%p
        if y2==0:return (x,0)
        if pow(y2,(p-1)//2,p)==1:
            for y in range(p):
                if y*y%p==y2:return(x,y)
    raise RuntimeError

def interp(xs,ys,p):
    """Newton interpolation -> monomial coefficients length h."""
    h=len(xs); dd=list(ys)
    for j in range(1,h):
        for i in range(h-1,j-1,-1):
            dd[i]=(dd[i]-dd[i-1])*pow((xs[i]-xs[i-j])%p,p-2,p)%p
    # Horner in Newton basis: poly = dd[h-1]; for i h-2..0: poly=(X-xs[i])*poly+dd[i]
    poly=[dd[h-1]]
    for i in range(h-2,-1,-1):
        new=[0]*(len(poly)+1)
        for k,c in enumerate(poly):
            new[k]=(new[k]-c*xs[i])%p
            new[k+1]=(new[k+1]+c)%p
        new[0]=(new[0]+dd[i])%p
        poly=new
    # trim (do not remove interior zeros) and pad to h
    d=h-1
    while d>=0 and poly[d]%p==0:d-=1
    coeff=[(poly[i] if i<len(poly) else 0)%p for i in range(h)]
    return coeff,d

def spectrum(coeff,h,p):
    nz=[i for i,c in enumerate(coeff) if c%p]
    cls=[sum(1 for i in nz if i%3==k) for k in range(3)]
    d=h-1
    while d>=0 and coeff[d]%p==0:d-=1
    zero_all=h-len(nz); zero_within_deg=(d+1)-sum(1 for i in nz if i<=d)
    return {'degree':d,'nonzero':len(nz),'zero_coeffs_h':zero_all,'zero_coeffs_degspan':zero_within_deg,
            'mod3_counts':cls,'first_nonzero':(nz[0] if nz else None),'last_nonzero':(nz[-1] if nz else None)}

J0=[(61,2,61),(67,2,73),(73,13,67),(79,3,97),(97,5,79),(103,5,97),(109,11,127),(127,3,127)]
CTRL=[(61,2,7,61),(67,1,54,73),(73,1,29,67),(79,1,6,97),(97,7,6,79),(103,1,53,97),(109,2,4,127),(127,1,63,127)]

def xlist(P,p,a,r):
    h=(r-1)//2; xs=[]; X=P
    for n in range(1,h+1):
        xs.append(X[0]%p); X=add(X,P,p,a)
    assert len(set(xs))==h
    return xs

def main():
    t0=time.time(); rows=[]
    for i,((p,b,r),(p2,a2,b2,r2)) in enumerate(zip(J0,CTRL)):
        assert p==p2 and r==r2
        assert isprime(p) and isprime(r) and p%3==1
        assert order_curve(p,0,b)==r and order_curve(p,a2,b2)==r2
        P=find_point(p,0,b); P2=find_point(p,a2,b2)
        assert mul(r,P,p,0) is None and mul(r2,P2,p,a2) is None
        h=(r-1)//2; xs=xlist(P,p,0,r); xs2=xlist(P2,p,a2,r2)
        vals=list(range(1,h+1))
        co,deg=interp(xs,vals,p); sp=spectrum(co,h,p)
        co2,deg2=interp(xs2,vals,p); sp2=spectrum(co2,h,p)
        # 4 deterministic random injections S -> Z_r (uniform h-subset, random order)
        rnds=[]
        for sidx in range(4):
            rr=random.Random(1492000+i*10+sidx)
            vv=rr.sample(range(r),h)
            cc,dd=interp(xs,vv,p); rnds.append(spectrum(cc,h,p))
        row={'i':i,'p':p,'b':b,'a':0,'r':r,'P':list(P),'h':h,'j0':sp,'control_jneq':{'a':a2,'b':b2,'P':list(P2),**sp2},
             'random':rnds,'nz_bits_j0':sum(1 for c in co if c),'nz_bits_ctrl':sum(1 for c in co2 if c)}
        rows.append(row); print('j0',p,r,sp,'jneq',sp2,'rnd',rnds[0],flush=True)
    out={'rows':rows,'seconds':round(time.time()-t0,1)}
    json.dump(out,open('t1492_results.json','w'),separators=(',',':'))
    print('done',round(time.time()-t0,1))
if __name__=='__main__': main()
