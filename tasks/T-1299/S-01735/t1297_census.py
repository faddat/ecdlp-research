#!/usr/bin/env python3
"""T-1297 finite census: j=0 curves over p=2^k-c, k=20..44, odd c in [1,63].
Pure stdlib.  No asymptotic or density claim.
"""
import json, math, time

KMIN,KMAX,CMAX=20,44,63

def is_prime(n):
    if n<2: return False
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n==q: return True
        if n%q==0: return False
    d,s=n-1,0
    while d%2==0: d//=2; s+=1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        if a%n==0: continue
        x=pow(a,d,n)
        if x in (1,n-1): continue
        for _ in range(s-1):
            x=x*x%n
            if x==n-1: break
        else: return False
    return True

def legendre(a,p):
    a%=p
    if a==0:return 0
    return 1 if pow(a,(p-1)//2,p)==1 else -1

def sqrt_mod(a,p):
    a%=p
    if a==0:return 0
    if legendre(a,p)!=1:return None
    if p%4==3:return pow(a,(p+1)//4,p)
    q,s=p-1,0
    while q%2==0:q//=2;s+=1
    z=2
    while legendre(z,p)!=-1:z+=1
    m=s;c=pow(z,q,p);t=pow(a,q,p);r=pow(a,(q+1)//2,p)
    while t!=1:
        i=1;tt=t*t%p
        while tt!=1:tt=tt*tt%p;i+=1
        b=pow(c,1<<(m-i-1),p)
        r=r*b%p;t=t*b*b%p;c=b*b%p;m=i
    return r

def cornacchia_3(p):
    r0=sqrt_mod((-3)%p,p); assert r0 is not None
    if r0%2==0:r0=p-r0
    a,b=2*p,r0;lim=math.isqrt(4*p)
    while b>lim:a,b=b,a%b
    rem=4*p-b*b;assert rem>=0 and rem%3==0
    v=math.isqrt(rem//3);assert b*b+3*v*v==4*p
    return b,v

def six_candidate_orders(p):
    t0,v0=cornacchia_3(p)
    traces=[t0,-t0,(t0+3*v0)//2,-(t0+3*v0)//2,(t0-3*v0)//2,-(t0-3*v0)//2]
    orders=[p+1-t for t in traces]
    assert len(set(orders))==6
    return t0,v0,traces,orders

def ec_add(P,Q,p):
    if P is None:return Q
    if Q is None:return P
    x1,y1=P;x2,y2=Q
    if x1==x2:
        if (y1+y2)%p==0:return None
        m=(3*x1*x1)*pow((2*y1)%p,-1,p)%p
    else:m=(y2-y1)*pow((x2-x1)%p,-1,p)%p
    x3=(m*m-x1-x2)%p
    return (x3,(m*(x1-x3)-y1)%p)

def ec_mul(k,P,p):
    R=None;Q=P
    while k:
        if k&1:R=ec_add(R,Q,p)
        Q=ec_add(Q,Q,p);k>>=1
    return R

def find_b_point(p,N):
    """Deterministic: first (b, small x) with point P and [N]P=O."""
    for b in range(1,1000):
        for x in range(1,100):
            y=sqrt_mod((x*x%p*x+b)%p,p)
            if y is not None and y!=0:
                P=(x,y)
                if ec_mul(N,P,p) is None: return b,P
    raise RuntimeError((p,N))

def factor(n):
    f={};d=2
    while d*d<=n:
        while n%d==0:
            f[d]=f.get(d,0)+1;n//=d
        d=3 if d==2 else d+2
    if n>1:f[n]=f.get(n,0)+1
    return f

def order_of(pmod,r):
    n=r-1;f=factor(n);o=n
    for q in f:
        while o%q==0 and pow(pmod,o//q,r)==1:o//=q
    return o

def main():
    tstart=time.time()
    p_candidates=[(k,c,(1<<k)-c) for k in range(KMIN,KMAX+1) for c in range(1,CMAX+1,2)]
    eligible_primes=[]; prime_order_rows=[]
    for k,c,p in p_candidates:
        if p%3!=1 or not is_prime(p): continue
        t0,v0,traces,orders=six_candidate_orders(p)
        eligible_primes.append({'k':k,'c':c,'p':p,'t0':t0,'v0':v0,'orders':orders})
        for t,N in zip(traces,orders):
            if is_prime(N):
                b,P=find_b_point(p,N)
                kap=order_of(p%N,N)
                prime_order_rows.append({'k':k,'c':c,'p':p,'t':t,'r':N,'b':b,'P':list(P),
                    'kappa':kap,'t0':t0,'v0':v0,'r_minus_1_factors':factor(N-1)})
    # extra: count p prime (even if p mod3 !=1)
    all_prime_p=[p for k,c,p in p_candidates if is_prime(p)]
    rows=prime_order_rows
    row_sorted=sorted(rows,key=lambda z:abs(z['t']))
    summary={
      'range':{'k_min':KMIN,'k_max':KMAX,'c_odd_min':1,'c_odd_max':CMAX,'c_order':'odd c in [1,63]'},
      'candidate_p_count':len(p_candidates),
      'all_prime_p_count':len(all_prime_p),
      'eligible_prime_p_count':len(eligible_primes),
      'eligible_p_mod3_1':True,
      'twist_orders_checked':len(eligible_primes)*6,
      'prime_order_classes':len(rows),
      'distinct_p_with_prime_order':len({r['p'] for r in rows}),
      't_eq_1_anomalous_count':sum(1 for r in rows if r['t']==1),
      'min_abs_t':min(abs(r['t']) for r in rows),
      'abs_t_le_500':sum(1 for r in rows if abs(r['t'])<=500),
      'abs_t_le_1000':sum(1 for r in rows if abs(r['t'])<=1000),
      'abs_t_le_5000':sum(1 for r in rows if abs(r['t'])<=5000),
      'kappa_below_20':sum(1 for r in rows if r['kappa']<20),
      'kappa_below_30':sum(1 for r in rows if r['kappa']<30),
      'min_kappa':min(r['kappa'] for r in rows),
      'prime_order_rows':rows,
      'eligible_primes':eligible_primes,
      'runtime_s':round(time.time()-tstart,3),
    }
    json.dump(summary,open('t1297_results.json','w'),indent=1)
    print(json.dumps({k:summary[k] for k in summary if k not in ('prime_order_rows','eligible_primes')},indent=1))
    print('min |t| row',row_sorted[0])
if __name__=='__main__':main()
