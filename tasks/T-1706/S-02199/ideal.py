# free-jump idealisation (fresh script): random-hash jump index on the canonical class, random-different-jump escape, lags 2..4 smallest first, trails of length L from random starts
import random
M=(1<<61)+1
def isprime(n):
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
while not (M%4==1 and isprime(M)): M+=2
g=2
while True:
    iu=pow(g,(M-1)//4,M)
    if iu*iu%M==M-1: break
    g+=1
mask=(1<<64)-1
def hidx(c,J):
    z=(c*0x9E3779B97F4A7C15)&mask; z^=z>>31; z=(z*0xBF58476D1CE4E5B9)&mask; z^=z>>29
    return z%J
def canon(v,A):
    if A==1: return v
    if A==2: return min(v,M-v)
    return min(v,M-v,v*iu%M,(M-v*iu)%M)
def run(A,J,steps,seed,L=400):
    rng=random.Random(seed); S=[rng.randrange(1,M) for _ in range(J)]
    ev=[0]*6; n=0
    while n<steps:
        c=canon(rng.randrange(1,M),A); h=[0]*6; esc=False
        for _ in range(L):
            j=hidx(c,J)
            if esc: j=(j+1+rng.randrange(J-1))%J; esc=False
            c=canon((c+S[j])%M,A); n+=1
            hit=0
            for LL in (2,3,4):
                if h[LL-1]==c: hit=LL; break
            if hit: ev[hit]+=1; esc=True
            h=[c]+h[:5]
    return ev,n
for A,J in ((2,16),(4,8),(4,16),(2,32),(4,32),(4,64)):
    N=A*J; ev,n=run(A,J,1500000,A*100+J)
    print("A",A,"N",N,"lag2*N/adds",round(ev[2]*N/n,3),"lag3*N^2/(2adds)",round(ev[3]*N*N/(2*n),3),"lag4*N^2/adds",round(ev[4]*N*N/n,3),"(N-2)/N",round((N-2)/N,3), ev)
