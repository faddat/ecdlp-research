import sys
from functools import lru_cache
from math import comb, e, sqrt
sys.setrecursionlimit(10000)
@lru_cache(None)
def U(t,d,m):
    if t==0 or d==0: return 1
    return U(t-1,d,m+1)+m*U(t-1,d-1,m+1)
ok=True
for T in range(0,40):
    for m in range(0,6):
        ok&= 2*U(T,1,m)+T==2+2*T*m+T*T
        for d in range(0,7):
            ok&= U(T,d,m)<=sum(comb(T,R)*(m+T)**R for R in range(d+1))
for t in range(0,30): ok&= U(t+2,1,0)==comb(t+2,2)+1
# lower bound on T: smallest T with U(T,M,0)>=eps*r^M must satisfy T>=sqrt(M r/e)(eps/(M+1))^(1/(2M))
for M in (1,2,3,4):
    for r in (101,1009,10007):
        for eps in (0.1,0.5,0.9):
            T=M+1
            while U(T,M,0)<eps*r**M: T+=1
            lb=sqrt(M*r/e)*(eps/(M+1))**(1/(2*M))
            ok&= T>=lb
            print(M,r,eps,"Tmin",T,"bound %.1f"%lb)
print({"ok":bool(ok)})
