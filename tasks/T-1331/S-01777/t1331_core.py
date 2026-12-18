from itertools import product

CURVES={5:(5,3,2,1,1), 7:(5,2,1,0,1), 11:(7,1,6,1,1), 13:(7,0,3,1,2)}

def add(P,Q,p,a):
    if P is None: return Q
    if Q is None: return P
    x1,y1=P;x2,y2=Q
    if x1==x2:
        if (y1+y2)%p==0: return None
        m=(3*x1*x1+a)*pow(2*y1,-1,p)%p
    else: m=(y2-y1)*pow(x2-x1,-1,p)%p
    x3=(m*m-x1-x2)%p
    return (x3,(m*(x1-x3)-y1)%p)
def mul(k,P,p,a):
    R=None
    while k:
        if k&1: R=add(R,P,p,a)
        P=add(P,P,p,a); k>>=1
    return R
def points(r,data):
    p,a,b,px,py=data; P=(px,py); out=[None]; X=P
    for s in range(1,r):
        out.append(X); X=add(X,P,p,a)
    assert out[r-1] is not None and add(out[r-1],P,p,a) is None
    return out

def rank(rows,p):
    M=[row[:] for row in rows]; m=len(M); n=len(M[0]) if m else 0; rr=0
    for c in range(n):
        piv=next((i for i in range(rr,m) if M[i][c]%p),None)
        if piv is None: continue
        M[rr],M[piv]=M[piv],M[rr]
        inv=pow(M[rr][c],p-2,p)
        M[rr]=[(v*inv)%p for v in M[rr]]
        for i in range(m):
            if i!=rr and M[i][c]%p:
                f=M[i][c]; M[i]=[(M[i][j]-f*M[rr][j])%p for j in range(n)]
        rr+=1
        if rr==m: break
    return rr

def evalmat(points,D,p):
    # rows for s=1..r-1, columns monomials (i,j) i+j<=D
    exps=[(i,j) for i in range(D+1) for j in range(D+1-i)]
    rows=[]
    for (x,y) in points[1:]:
        rows.append([pow(x,i,p)*pow(y,j,p)%p for i,j in exps])
    return exps,rows

