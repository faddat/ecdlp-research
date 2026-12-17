import json,time,random,sys
from pathlib import Path
from t1002_core import primes_upto
from t1002_curve_sample import random_curve_order
base=Path('dsflash-ed1c55')
C=json.loads((base/'t1002_census.json').read_text())
P=primes_upto(5000)
def smooth5000(N):
    x=N
    for p in P:
        if p*p>x: break
        while x%p==0: x//=p
    return x==1
out=[]; t0=time.time(); total=0; smooth=0
for i,rec in enumerate(C):
    r=rec['r']; rng=random.Random(0x51A2BEEF ^ r)
    vals=[]; ns=[]
    for j in range(20):
        c=random_curve_order(r,rng); N=c['N']; ns.append(N)
        s=smooth5000(N); vals.append(bool(s)); total+=1; smooth+=s
    out.append(dict(r=r,bits=rec['bits'],bin=rec['bin'],n_smooth=sum(vals),n=len(vals),orders=ns))
    if (i+1)%20==0:
        print('progress',i+1,'curves',total,'smooth',smooth,'elapsed',round(time.time()-t0,1),flush=True)
        (base/'t1002_curve_samples.json').write_text(json.dumps(out))
(base/'t1002_curve_samples.json').write_text(json.dumps(out))
print('DONE curves',total,'smooth',smooth,'rate',smooth/total,'seconds',round(time.time()-t0,2))
