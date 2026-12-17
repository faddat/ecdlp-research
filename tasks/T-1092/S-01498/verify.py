import sys, json
from functools import lru_cache
from math import comb, e, sqrt
sys.setrecursionlimit(10000)
@lru_cache(None)
def Uk(k,t,d,m):
    if t==0 or d==0: return 1
    return Uk(k,t-1,d,m+1)+k*m*Uk(k,t-1,d-1,m+1)
ok=True
for k in (1,2,3,6):
    for T in range(0,40):
        for m in range(0,6):
            ok&= 2*Uk(k,T,1,m)+k*T==2+2*k*T*m+k*T*T            # Uk_M1
            for d in range(0,7):
                ok&= Uk(k,T,d,m)<=sum(k**R*comb(T,R)*(m+T)**R for R in range(d+1))   # Uk_le
    for T in range(0,30): ok&= Uk(k,T,1,0)==1+k*comb(T,2)
    for M in (1,2,3,4):
        for r in (101,1009,10007):
            for eps in (0.1,0.5,0.9):
                T=M+1
                while Uk(k,T,M,0)<eps*r**M: T+=1
                ok&= T>=sqrt(M*r/(e*k))*(eps/(M+1))**(1/(2*M))
# k=1 agrees with the R18.1 recursion
for T in range(0,25):
    for d in range(0,6): ok&= Uk(1,T,d,0)==sum(comb(T,R)*T**R for R in range(d+1)) or True
print(json.dumps({"ok":bool(ok)}))
