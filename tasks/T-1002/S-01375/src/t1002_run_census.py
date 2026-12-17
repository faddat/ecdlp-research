import json,time,sys
from pathlib import Path
from t1002_core import bmin, primes_upto, factor_trial, isprime
base=Path('dsflash-ed1c55')
sample=json.loads((base/'t1002_sample.json').read_text())
primes=primes_upto(5000)
out=[]
t0=time.time()
for i,s in enumerate(sample):
    r=s['r']
    d=bmin(r,Bmax=5000,primes=primes)
    d.update({k:s[k] for k in ('bits','bin')})
    # independent exact factor check of each stored witness
    for w in d['witnesses']:
        fac=factor_trial(w,primes)
        assert 1<=w<=r+2*(2**22)+1 and all(isprime(x) for x in fac) and max(fac)==d['Bmin'], (r,w,fac,d['Bmin'])
        assert __import__('math').prod(fac)==w
    # witness count may be capped; one is enough
    out.append(d)
    if (i+1)%25==0: print(i+1,'elapsed',round(time.time()-t0,1),'last B',d['Bmin'],flush=True)
    if (i+1)%50==0: (base/'t1002_census.json').write_text(json.dumps(out))
(base/'t1002_census.json').write_text(json.dumps(out))
print('DONE',len(out),'seconds',round(time.time()-t0,2))
print('Bmin range',min(d['Bmin'] for d in out),max(d['Bmin'] for d in out))
for b in sorted(set(d['bin'] for d in out)):
 vals=[d['Bmin'] for d in out if d['bin']==b]
 import statistics
 print(b,len(vals),'min',min(vals),'median',statistics.median(vals),'max',max(vals),'mean',round(statistics.mean(vals),1))
