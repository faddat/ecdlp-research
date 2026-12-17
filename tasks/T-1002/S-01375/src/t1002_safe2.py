import json, math, random, time
from pathlib import Path
from t1002_core import isprime,nextprime,primes_upto,factor_trial,bmin
small=primes_upto(210000)
def large_factor_witness(n,t):
    """Return (True, residual) if n has a prime factor > t, else (False,1).
    Trial-divides all primes <= t; any residual >1 must have every prime factor > t."""
    x=n
    for p in small:
        if p>t: break
        while x%p==0: x//=p
    return x>1, x
bins=[(16,19),(20,23),(24,27),(28,31),(32,35),(36,39),(40,43),(44,44)]
rng=random.Random(20261218); out=[]; t0=time.time()
for lo,hi in bins:
    need=4; got=0; tries=0
    while got<need:
        tries+=1
        q=nextprime(rng.randrange(1<<(lo-2),1<<(hi-1))|1)
        r=2*q+1
        if r.bit_length()<lo or r.bit_length()>hi: continue
        if not isprime(q) or not isprime(r): continue
        t=math.floor(r**0.4)
        ok,res=large_factor_witness(r+1,t)
        if not ok: continue
        fac=factor_trial(r+1, primes_upto(math.isqrt(r+1)+1))
        assert math.prod(fac)==r+1 and max(fac)>t
        e=dict(prime_type='safe_nonsmooth_subset',r=r,bits=r.bit_length(),bin=f'{lo}-{hi}',q=q,r_plus_1_factorization=fac,Pplus_rplus1=max(fac),threshold=float(r**0.4))
        out.append(e); got+=1
        print('SAFE',lo,hi,r,'P+',max(fac),'tries',tries,'elapsed',round(time.time()-t0,1),flush=True)
    Path('dsflash-ed1c55/t1002_safe_subset.json').write_text(json.dumps(out))
    print('bin done',lo,hi,'tries',tries,'elapsed',round(time.time()-t0,1),flush=True)
print('extra count',len(out))
primes=primes_upto(5000)
for e in out:
    d=bmin(e['r'],Bmax=5000,primes=primes); e.update(d)
    for w in d['witnesses']:
        fac=factor_trial(w,primes); assert max(fac)==d['Bmin'] and math.prod(fac)==w
Path('dsflash-ed1c55/t1002_safe_subset.json').write_text(json.dumps(out))
print('DONE',len(out),'B range',min(e['Bmin'] for e in out),max(e['Bmin'] for e in out),'time',round(time.time()-t0,1))
