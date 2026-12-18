# exact integer LLL (Cohen, integral version) in pure Python; delta=3/4 (use 99/100 variant via Fraction)
from fractions import Fraction
def lll(B, dl=Fraction(99,100)):
    n=len(B); B=[row[:] for row in B]
    def dot(u,v): return sum(a*b for a,b in zip(u,v))
    # integral LLL with d_i and lambda_ij
    d=[0]*(n+1); d[0]=1; lam=[[0]*n for _ in range(n)]
    d[1]=dot(B[0],B[0]); k=1; kmax=0
    def red(k,l):
        if 2*abs(lam[k][l])>d[l+1]:
            q=(2*lam[k][l]+d[l+1])//(2*d[l+1])
            B[k]=[a-q*b for a,b in zip(B[k],B[l])]
            lam[k][l]-=q*d[l+1]
            for i in range(l): lam[k][i]-=q*lam[l][i]
    def swap(k):
        B[k],B[k-1]=B[k-1],B[k]
        for j in range(k-1): lam[k][j],lam[k-1][j]=lam[k-1][j],lam[k][j]
        l=lam[k][k-1]; Bn=(d[k-1]*d[k+1]+l*l)//d[k]
        for i in range(k+1,kmax+1):
            t=lam[i][k]
            lam[i][k]=(d[k+1]*lam[i][k-1]-l*t)//d[k]
            lam[i][k-1]=(Bn*t+l*lam[i][k])//d[k+1]
        d[k]=Bn
    while k<n:
        if k>kmax:
            kmax=k
            for j in range(k+1):
                u=dot(B[k],B[j])
                for i in range(j): u=(d[i+1]*u-lam[k][i]*lam[j][i])//d[i]
                if j<k: lam[k][j]=u
                else: d[k+1]=u
        red(k,k-1)
        # Lovasz: d_{k+1} d_{k-1} < dl*d_k^2 - lam^2
        if dl.denominator*d[k+1]*d[k-1] < dl.numerator*d[k]*d[k]-dl.denominator*lam[k][k-1]**2:
            swap(k); k=max(1,k-1)
        else:
            for l in range(k-2,-1,-1): red(k,l)
            k+=1
    return B
if __name__=="__main__":
    import random,time
    r=random.Random(1); n=int(__import__('sys').argv[1]);bits=int(__import__('sys').argv[2])
    B=[[r.randrange(-2**bits,2**bits) if i!=j else 2**bits for j in range(n)] for i in range(n)]
    for i in range(n):
        for j in range(i+1,n):B[i][j]=0
    t=time.time();R=lll(B);print(n,bits,round(time.time()-t,2),min(sum(x*x for x in v) for v in R)**.5/ (2**bits)**1.0)
