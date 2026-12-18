#!/usr/bin/env python3
"""Exhaustive prime-order j=0 curve check, p<=2000, p=1 mod3, b=1..p-1.
Exact point count: #E(Fp)=p+1+sum_x chi(x^3+b), chi(0)=0, chi=+1 square, -1 nonsquare.
Pure stdlib, deterministic."""
import json, math, time

def isprime(n):
    if n<2:return False
    if n%2==0:return n==2
    d=3
    while d*d<=n:
        if n%d==0:return False
        d+=2
    return True

def main():
    t0=time.time(); P=2000
    per=[]; rows=[]; all_curves=0; all_prime=0; nonsq_prime=0; sq_prime=[]; exceptions=[]
    for p in range(5,P+1):
        if p%3!=1 or not isprime(p): continue
        chi=[-1]*p; chi[0]=0
        for y in range(1,p): chi[(y*y)%p]=1
        cnt=[0]*p
        for x in range(p): cnt[(x*x%p)*x%p]+=1
        us=[u for u in range(p) if cnt[u]]
        # cnt[u] is 1 for u=0 and 3 for the (p-1)/3 nonzero cubes
        nprime=0; nnonsq=0
        for b in range(1,p):
            s=0
            for u in us:
                j=u+b
                if j>=p:j-=p
                s+=cnt[u]*chi[j]
            N=p+1+s
            if N>3 and isprime(N):
                nprime+=1; leg=chi[b]
                if leg==-1: nnonsq+=1
                else: sq_prime.append([p,b,N])
                rows.append([p,b,N,leg])
        all_curves+=p-1; all_prime+=nprime; nonsq_prime+=nnonsq
        per.append([p,p-1,nprime])
    out={"limit":P,"p_eq":1,"all_curves":all_curves,"prime_order_curves":all_prime,
         "prime_order_nonsquare_b":nonsq_prime,"square_b_prime_order_exceptions":sq_prime,
         "per_p":[["p","curves","prime_order_curves"]]+per,"rows":[["p","b","N","legendre_b"]]+rows,
         "seconds":round(time.time()-t0,2)}
    json.dump(out,open('T1594_exact.json','w'),separators=(',',':'))
    print({k:out[k] for k in ['limit','all_curves','prime_order_curves','prime_order_nonsquare_b','seconds']})
    print('exceptions',sq_prime[:20],len(sq_prime))

if __name__=='__main__': main()
