#!/usr/bin/env python3
"""T-1703 verifier (stdlib only).  Checks, from scratch where stated:
 A. shipped table (C engine mcov.c, all primes r=1 mod 3, r<=100000, both cube roots lam) -> invariants
 B. independent Python recomputation of M(r) for all admissible primes r<=R_FULL and a spread sample up to 1e5
 C. sharpness family r=3m^2+1: exact integer proof that coset of (m,0) has no representative of max-norm < m
 D. lemma (any unit u,v; equilateral triangle side 1; z in medial triangle): numeric random re-check
Prints a JSON line last."""
import base64, zlib, math, random, hashlib, json, sys, time
t0=time.time()
def isprime(n):
    if n<2: return False
    if n%2==0: return n==2
    d=3
    while d*d<=n:
        if n%d==0: return False
        d+=2
    return True
def roots(p):
    g=2
    while True:
        l=pow(g,(p-1)//3,p)
        if l!=1: return sorted((l,(p-1-l)%p))
        g+=1
def Mpy(p,lam,K=3):
    # reduced basis of {(a,b): a+b*lam=0 mod p}
    a=(p,0); b=((p-lam)%p,1)
    while True:
        na=a[0]**2+a[1]**2; nb=b[0]**2+b[1]**2
        if nb<na: a,b=b,a; na=nb
        q=round((a[0]*b[0]+a[1]*b[1])/na)
        if q==0: break
        b=(b[0]-q*a[0],b[1]-q*a[1])
    det=a[0]*b[1]-a[1]*b[0]
    best=-1; bn=0
    for n in range(0,(p-1)//2+1):
        s0=round(n*b[1]/det); t0=round(-n*a[1]/det)
        mn=10**18
        for i in range(-K,K+1):
            sx=(s0+i)
            for j in range(-K,K+1):
                tj=t0+j
                x=n-(sx*a[0]+tj*b[0]); y=-(sx*a[1]+tj*b[1])
                m=max(abs(x),abs(y))
                if m<mn: mn=m
        if mn>best: best=mn; bn=n
    return best,bn
raw=zlib.decompress(base64.b64decode(open('data.b64').read())).decode().split("\n")
rows=[tuple(map(int,l.split())) for l in raw]
S3=math.sqrt(3)
res={}
res['table_rows']=len(rows)
res['table_md5']=hashlib.md5("\n".join(raw).encode()).hexdigest()
# A invariants
primes_tab=sorted({r[0] for r in rows})
res['table_primes']=len(primes_tab); res['table_max_prime']=primes_tab[-1]
allp=[p for p in range(7,100001) if p%3==1 and isprime(p)]
res['table_covers_all_admissible_primes']= primes_tab==allp
ok_upper=all(3*r[2]*r[2] < r[0] for r in rows)         # M^2 < r/3 strictly (prime r)
ok_lower=all(2*r[2]+1 >= math.sqrt(r[0]) - 1e-9 for r in rows)  # M >= (sqrt r - 1)/2  <=> 2M+1>=sqrt r
res['M2_lt_r_over_3_all_rows']=ok_upper
res['M_ge_packing_bound_all_rows']=ok_lower
worst=max(rows,key=lambda r:r[2]/math.sqrt(r[0]))
res['worst_r']=worst[0]; res['worst_lam']=worst[1]; res['worst_M']=worst[2]
res['worst_ratio_x1e9']=round(worst[2]/math.sqrt(worst[0])*1e9)
res['one_over_sqrt3_x1e9']=round(1e9/S3)
# floor identity M <= floor(sqrt(r/3)), equality count
fl=lambda r: math.isqrt(r//3) if True else 0
eq=sum(1 for r in rows if r[2]==math.isqrt(r[0]//3)); res['rows_M_equals_floor_sqrt_r_over_3']=eq
res['rows_M_exceeds_floor']=sum(1 for r in rows if r[2]>math.isqrt(r[0]//3))
res['min_gap_to_packing_x1e6']=round(1e6*min(r[2]-(math.sqrt(r[0])-1)/2 for r in rows))
# B recomputation
tab={}
for r in rows: tab[(r[0],r[1])]=(r[2],r[3])
R_FULL=3200
cnt=0;bad=0
for p in allp:
    if p>R_FULL: break
    for lam in roots(p):
        m,n=Mpy(p,lam)
        if tab[(p,lam)][0]!=m: bad+=1
        cnt+=1
res['recomputed_full_rows']=cnt; res['recompute_mismatch_full']=bad
big=[p for p in allp if p>R_FULL]
random.seed(1703)
sample=set(random.sample(big,10))
sample|={r[0] for r in sorted(rows,key=lambda r:-r[2]/math.sqrt(r[0]))[:2]}
sample|={r[0] for r in rows if r[0]>R_FULL and r[0]<30000 and r[0]==3*math.isqrt(r[0]//3)**2+1}
cnt2=0;bad2=0
for p in sorted(sample):
    if time.time()-t0>85: break
    for lam in roots(p):
        m,n=Mpy(p,lam,2)
        if tab[(p,lam)][0]!=m: bad2+=1
        cnt2+=1
res['recomputed_sample_rows']=cnt2; res['recompute_mismatch_sample']=bad2
# C sharpness family, exact integer arithmetic
famok=True; fam=0
for m in range(2,400):
    r=3*m*m+1
    # lattice basis (1+m,2m), (-2m,1-m); det must be r; search (s,t) window big enough
    assert (1+m)*(1-m)+4*m*m==r
    found=False
    for s in range(-3,4):
        for t in range(-3,4):
            X=(1+m)*s-2*m*t; Y=2*m*s+(1-m)*t
            if 0<X<2*m and -m<Y<m: found=True
    if found: famok=False
    fam+=1
res['family_3m2_plus_1_checked']=fam; res['family_no_rep_below_m']=famok
# family: also confirm table has M = m for prime r=3m^2+1
fr=[r for r in rows if r[0]==3*math.isqrt(r[0]//3)**2+1 and r[0]>3]
res['family_prime_rows']=len(fr)
res['family_prime_rows_M_equals_m']=all(r[2]==math.isqrt(r[0]//3) for r in fr)
# D lemma random check (float, tolerance)
rng=random.Random(5)
A=(0.0,0.0);B=(1.0,0.0);C=(0.5,S3/2)
viol=0;N=0;maxf=0
for _ in range(200000):
    a=rng.uniform(0,2*math.pi);b=rng.uniform(0,2*math.pi)
    u=(math.cos(a),math.sin(a));v=(math.cos(b),math.sin(b))
    l=[rng.random() for _ in range(3)]
    # medial triangle: all lambda<=1/2: rejection
    s=sum(l); l=[x/s for x in l]
    if max(l)>0.5: continue
    z=(l[0]*A[0]+l[1]*B[0]+l[2]*C[0], l[0]*A[1]+l[1]*B[1]+l[2]*C[1])
    f=min(max(abs((z[0]-w[0])*u[0]+(z[1]-w[1])*u[1]),abs((z[0]-w[0])*v[0]+(z[1]-w[1])*v[1])) for w in (A,B,C))
    N+=1; maxf=max(maxf,f)
    if f>0.5+1e-12: viol+=1
res['lemma_trials']=N; res['lemma_violations']=viol; res['lemma_max_f_x1e6']=round(maxf*1e6)
res['ok']= bool(res['table_covers_all_admissible_primes'] and ok_upper and ok_lower and res['rows_M_exceeds_floor']==0
  and bad==0 and bad2==0 and famok and res['family_prime_rows_M_equals_m'] and viol==0 and cnt>0 and cnt2>0)
res['seconds_lt_120']= (time.time()-t0)<120
print(json.dumps(res,sort_keys=True))
