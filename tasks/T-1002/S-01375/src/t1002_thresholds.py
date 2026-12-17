import json,math,time,numpy as np
from pathlib import Path
from t1002_core import primes_upto,interval,isprime
base=Path('dsflash-ed1c55')
C=json.loads((base/'t1002_census.json').read_text()); primes=primes_upto(5000); ts=[50,100,200,500,1000,2000,5000]; tset=set(ts)
def counts(r,chunk=2_000_000):
    lo,hi,T=interval(r); cnt={t:0 for t in ts}
    for a in range(lo,hi+1,chunk):
        b=min(hi+1,a+chunk); L=b-a; res=np.arange(a,b,dtype=np.uint64)
        ti=0
        for p in primes:
            st=(-a)%p
            if st<L:
                idx=np.arange(st,L,p,dtype=np.int64)
                while True:
                    msk=(res[idx]%np.uint64(p))==0
                    if not msk.any(): break
                    idx2=idx[msk]; res[idx2]//=np.uint64(p); idx=idx2
            while ti<len(ts) and p>=ts[ti]:
                cnt[ts[ti]]+=int(np.count_nonzero(res==1)); ti+=1
        while ti<len(ts):
            cnt[ts[ti]]+=int(np.count_nonzero(res==1)); ti+=1
    return cnt
out=[]; t0=time.time()
for i,rec in enumerate(C):
    cnt=counts(rec['r'])
    assert cnt[5000]==rec['n_Bmax_smooth'], (rec['r'],cnt[5000],rec['n_Bmax_smooth'])
    out.append(cnt)
    if (i+1)%50==0: print(i+1,round(time.time()-t0,1),flush=True); (base/'t1002_threshold_counts.json').write_text(json.dumps(out))
(base/'t1002_threshold_counts.json').write_text(json.dumps(out))
print('DONE',len(out),round(time.time()-t0,2))
