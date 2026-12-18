#!/usr/bin/env python3
"""T-1350 stdlib verifier: for every accepted mask in T-1315/T-1337 (D=1..4),
recompute acceptance, then verify an explicit coefficient witness c with
(Mc)_s = 0 exactly for s in mask and !=0 outside.  Every accepted mask has such
a witness, so the subset-mask enumeration is exactly realized."""
import json,base64,zlib

CURVES={5:(5,3,2,1,1),7:(5,2,1,0,1),11:(7,1,6,1,1),13:(7,0,3,1,2)}
def add(P,Q,p,a):
    if P is None:return Q
    if Q is None:return P
    x1,y1=P;x2,y2=Q
    if x1==x2:
        if (y1+y2)%p==0:return None
        m=(3*x1*x1+a)*pow(2*y1,-1,p)%p
    else:m=(y2-y1)*pow(x2-x1,-1,p)%p
    x3=(m*m-x1-x2)%p
    return x3,(m*(x1-x3)-y1)%p
def points(r):
    p,a,b,px,py=CURVES[r]; P=(px,py); out=[None]; X=P
    for s in range(1,r): out.append(X); X=add(X,P,p,a)
    return out
def rank(rows,p):
    A=[row[:] for row in rows]; m=len(A); n=len(A[0]) if m else 0; rk=0
    for c in range(n):
        q=None
        for i in range(rk,m):
            if A[i][c]%p: q=i;break
        if q is None: continue
        A[rk],A[q]=A[q],A[rk]; inv=pow(A[rk][c],p-2,p); A[rk]=[(v*inv)%p for v in A[rk]]
        for i in range(m):
            if i!=rk and A[i][c]%p:
                f=A[i][c]; A[i]=[(A[i][j]-f*A[rk][j])%p for j in range(n)]
        rk+=1
        if rk==m:break
    return rk
def rref(A,p):
    A=[row[:] for row in A]; n=len(A); K=len(A[0]) if n else 0; piv=[]; row=0
    for c in range(K):
        q=None
        for i in range(row,n):
            if A[i][c]%p: q=i;break
        if q is None:continue
        A[row],A[q]=A[q],A[row]; inv=pow(A[row][c],p-2,p); A[row]=[(v*inv)%p for v in A[row]]
        for i in range(n):
            if i!=row and A[i][c]%p:
                f=A[i][c]; A[i]=[(A[i][j]-f*A[row][j])%p for j in range(K)]
        piv.append(c); row+=1
    return A,piv
def nullbasis(Ms,p,K):
    A,piv=rref(Ms,p); ps=set(piv); free=[c for c in range(K) if c not in ps]; B=[]
    for fc in free:
        v=[0]*K; v[fc]=1
        for i,pc in enumerate(piv): v[pc]=(-A[i][fc])%p
        B.append(v)
    return B
def matrix(r,D):
    p=CURVES[r][0]; pts=points(r); ex=[(i,j) for i in range(D+1) for j in range(D+1-i)]
    M=[[pow(x,i,p)*pow(y,j,p)%p for i,j in ex] for (x,y) in pts[1:]]
    return p,M,len(ex)
def main():
    C=json.load(open('t1350_results_compact.json'))
    masks=[int(x) for x in zlib.decompress(base64.b64decode(C['masks_b64'])).split(b',')]
    wb=zlib.decompress(base64.b64decode(C['witness_b64']))
    assert len(masks)==C['total_masks']
    pos=0; mi=0; total=0; bad=[]
    for cell in C['cells']:
        r,D=cell['r'],cell['D']; cnt=cell['count']; p,M,K=matrix(r,D); k=rank(M,p); n=r-1
        acc=[]
        for mask in range(1<<n):
            rows=[M[i] for i in range(n) if mask>>i&1]; rk=rank(rows,p)
            if rk>=k:continue
            ok=True
            for t in range(n):
                if mask>>t&1:continue
                if rank(rows+[M[t]],p)==rk: ok=False;break
            if ok:acc.append(mask)
        seg=masks[mi:mi+cnt]; mi+=cnt
        assert sorted(seg)==acc and len(seg)==len(acc)
        for mask in seg:
            S=[i for i in range(n) if mask>>i&1]
            B=nullbasis([M[i] for i in S],p,K); d=len(B); y=list(wb[pos:pos+d]); pos+=d
            assert len(y)==d and d>0
            c=[sum(y[j]*B[j][kk] for j in range(d))%p for kk in range(K)]
            assert all(sum(M[i][kk]*c[kk] for kk in range(K))%p==0 for i in S)
            assert all(sum(M[i][kk]*c[kk] for kk in range(K))%p!=0 for i in range(n) if not(mask>>i&1))
            total+=1
    assert pos==len(wb) and mi==len(masks)
    print(json.dumps({'ok':True,'accepted_masks':total,'realizable':total,'nonrealizable':0,'cells':len(C['cells'])},separators=(',',':')))
if __name__=='__main__': main()
