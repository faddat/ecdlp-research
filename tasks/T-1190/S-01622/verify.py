import json
p=12620201406972129989; a=12219958521592574080; b=1278488562713691084; r=3155050351689503713
P=(6671379121773678327,5722309271444333696); Q=(11179451187766664815,1355459523490938014)
k=2573776841459847497
def add(A,B):
    if A is None: return B
    if B is None: return A
    if A[0]==B[0]:
        if (A[1]+B[1])%p==0: return None
        l=(3*A[0]*A[0]+a)*pow(2*A[1],-1,p)%p
    else: l=(B[1]-A[1])*pow(B[0]-A[0],-1,p)%p
    x=(l*l-A[0]-B[0])%p
    return (x,(l*(A[0]-x)-A[1])%p)
def mul(n,X):
    R=None
    while n:
        if n&1:R=add(R,X)
        X=add(X,X);n>>=1
    return R
on=lambda X:(X[1]**2-(X[0]**3+a*X[0]+b))%p==0
ok=on(P) and on(Q) and mul(r,P) is None and 0<k<r and mul(k,P)==Q
print(json.dumps({"ok":bool(ok),"instance":"I-006","k":str(k)}))
