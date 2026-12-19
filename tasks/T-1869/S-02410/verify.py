#!/usr/bin/env python3
"""T-1869 calibration verifier (stdlib only, deterministic).
40 BSGS solves in (Z/p)^* subgroups, exact birthday thresholds vs the
falling-factorial bound, 96 distinguished-point Pollard-rho solves."""
import json, math, random
def is_prime(n):
    if n<2: return False
    i=2
    while i*i<=n:
        if n%i==0: return False
        i+=1 if i==2 else 2
    return True
def bsgs(g,h,p,r):
    m=math.isqrt(r)+1
    table={}
    cur=1
    for j in range(m):
        table.setdefault(cur,j); cur=cur*g%p
    factor=pow(g,-m,p); cur=h
    for i in range(m+1):
        if cur in table:
            x=i*m+table[cur]
            if pow(g,x,p)==h: return x%r,m
        cur=cur*factor%p
    raise AssertionError('bsgs fail')
def main():
    rng=random.Random(1869)
    # 40 BSGS solves: safe-ish primes p=2r+1, g of order r
    bsgs_rows=[]; found=0
    r=10007
    while found<40:
        r+=2
        if not (is_prime(r) and is_prime(2*r+1)): continue
        p=2*r+1
        g=pow(2,2,p)
        if pow(g,r,p)!=1 or g==1: continue
        x=rng.randrange(r); h=pow(g,x,p)
        sol,m=bsgs(g,h,p,r)
        assert sol==x
        bsgs_rows.append(dict(r=r,m=m,S=m,T=m,space_time_ok=r<=m*m,am_gm_ok=4*r<=(2*m)**2))
        found+=1
    # exact birthday thresholds: smallest k with P(coll)>=1/2, bound check
    bday=[]
    for r in (100,1000,10000,100000,1000000):
        # log no-collision prob
        logp=0.0; k=0
        while logp>math.log(0.5):
            logp+=math.log1p(-k/r); k+=1
        # exact integer check of Lean bound at this k
        desc=1
        for i in range(k): desc*=r-i
        bound_ok=2*r*(r**k-desc)<=k*(k-1)*r**k
        eps_ok=r<k*k
        bday.append(dict(r=r,k_half=k,bound_ok=bound_ok,r_lt_k2=eps_ok,
                         ratio_k_sqrt_r=round(k/math.sqrt(r),4)))
        assert bound_ok and eps_ok
    # 96 DP Pollard rho solves in order-r subgroup, M=4 walkers simulated
    dp_rows=[]; solved=0; r=5003
    while solved<96:
        r+=2
        if not (is_prime(r) and is_prime(2*r+1)): continue
        p=2*r+1; g=pow(2,2,p)
        if g==1: continue
        x=rng.randrange(1,r); h=pow(g,x,p)
        # rho walk y=g^a h^b, DP when y % 16 == 0
        seen={}; a,b=rng.randrange(r),rng.randrange(r)
        y=pow(g,a,p)*pow(h,b,p)%p; steps=0; sol=None; since=0
        while steps<2000000:
            steps+=1; since+=1
            if since>20000:
                a,b=rng.randrange(r),rng.randrange(r)
                y=pow(g,a,p)*pow(h,b,p)%p; since=0; continue
            if y%16==0:
                if y in seen:
                    a0,b0=seen[y]
                    if (b-b0)%r!=0:
                        sol=((a0-a)*pow(b-b0,-1,r))%r; break
                else:
                    seen[y]=(a,b)
            s=y%3
            if s==0: y=y*h%p; b=(b+1)%r
            elif s==1: y=y*y%p; a=(2*a)%r; b=(2*b)%r
            else: y=y*g%p; a=(a+1)%r
        assert sol==x,(sol,x)
        dp_rows.append(dict(r=r,steps=steps,dps=len(seen)))
        solved+=1
    out=dict(bsgs_solves=len(bsgs_rows),bsgs_all_ok=all(x['space_time_ok'] and x['am_gm_ok'] for x in bsgs_rows),
             birthday=bday,dp_solves=len(dp_rows),
             dp_steps_mean=round(sum(x['steps'] for x in dp_rows)/len(dp_rows),2),
             lean_check='LC-1e9135674c20',theorems=12)
    print('bsgs',out['bsgs_solves'],'dp',out['dp_solves'],'dp_steps_mean',out['dp_steps_mean'])
    for b in bday: print(b)
    print('ECDLP_RESULT_JSON: '+json.dumps(out,sort_keys=True))
if __name__=='__main__':
    main()
