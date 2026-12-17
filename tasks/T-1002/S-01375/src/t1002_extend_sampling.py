import json,time,random
from pathlib import Path
from t1002_curve_sample import random_curve_order
from t1002_core import primes_upto
base=Path('dsflash-ed1c55'); S=json.loads((base/'t1002_curve_samples.json').read_text())
t0=time.time(); changed=0; total=0
for rec in S:
    if rec['bits']>=36:
        r=rec['r']; rng=random.Random(0x51A2BEEF ^ r); orders=[]
        for j in range(100): orders.append(random_curve_order(r,rng)['N'])
        rec['orders']=orders; rec['n']=100; changed+=1; total+=100
        if changed%15==0: print('changed',changed,'elapsed',round(time.time()-t0,1),flush=True)
(base/'t1002_curve_samples.json').write_text(json.dumps(S))
print('DONE changed',changed,'new curves',total,'seconds',round(time.time()-t0,1))
