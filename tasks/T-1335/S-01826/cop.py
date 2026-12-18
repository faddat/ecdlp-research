import math, random, time
from lll import lll
def s3coeffs(A,B,xq,p):
    # S3(x1,x2,xq) as dict {(i,j):c} mod p
    c={}
    def a(i,j,v): c[(i,j)]=(c.get((i,j),0)+v)%p
    x3=xq
    a(2,0,x3*x3);a(0,2,x3*x3);a(1,1,-2*x3*x3)
    a(2,1,-2*x3);a(1,2,-2*x3);a(1,0,-2*A*x3);a(0,1,-2*A*x3);a(0,0,-4*B*x3)
    a(2,2,1);a(1,1,-2*A);a(0,0,A*A);a(1,0,-4*B);a(0,1,-4*B)
    return c
def pmul(f,g,p):
    # exact integer product of integer lifts (coefficients in [0,p)); no reduction: f^k must vanish mod p^k at roots
    h={}
    for (i,j),u in f.items():
        for (k,l),v in g.items():
            h[(i+k,j+l)]=h.get((i+k,j+l),0)+u*v
    return h
def build(f,p,m,n,X1,X2):
    S=[(i,j) for i in range(n) for j in range(n)]
    pw=[{(0,0):1}]
    for k in range(m): pw.append(pmul(pw[-1],f,p))
    idx={s:t for t,s in enumerate(S)}
    rows=[]
    for (i,j) in S:
        k=min(m,min(i,j)//2); a,b=i-2*k,j-2*k
        v=[0]*len(S)
        for (u,w),c in pw[k].items():
            v[idx[(a+u,b+w)]]=c*p**(m-k)*X1**(a+u)*X2**(b+w)
        rows.append(v)
    return S,rows
if __name__=="__main__":
    import sys
    m=int(sys.argv[1]);n=int(sys.argv[2]);bits=int(sys.argv[3])
    p=(1<<bits)-5
    while True:
        p+=2
        if all(p%q for q in range(3,int(p**.5)+1,2)): break
    rng=random.Random(1);A=rng.randrange(p);B=rng.randrange(p);xq=rng.randrange(p)
    f=s3coeffs(A,B,xq,p);X=2**4
    S,rows=build(f,p,m,n,X,X)
    t=time.time();R=lll(rows);print(len(S),round(time.time()-t,1))
