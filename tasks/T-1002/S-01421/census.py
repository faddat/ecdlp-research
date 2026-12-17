"""Exact Hasse-interval census (numpy, analysis only). For each prime r: window [r+1-m, r+1+m], m=isqrt(4r).
Sieves every integer of the window by all primes <= PMAX, tracking P+ and sum e*sqrt(q)."""
import json,sys,time,math
import numpy as np
sys.path.insert(0,'.')
from primes_gen import small_primes
PMAX=100000
PR=small_primes(PMAX)
THRESH = [11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,79,89,97,127,199,307,503,997,1999,4001,9973,19997,39989,99991]
def window(r,want_arrays=False):
    m=math.isqrt(4*r);lo=r+1-m;hi=r+1+m
    W=hi-lo+1
    arr=np.arange(lo,hi+1,dtype=np.int64)
    maxp=np.zeros(W,dtype=np.int32)
    qc=np.zeros(W,dtype=np.float64)
    for p in PR:
        st=(-lo)%p
        maxp[st::p]=p
        pk=p
        sq=math.sqrt(p)
        while pk<=hi:
            st=(-lo)%pk
            if st>=W:break
            arr[st::pk]//=p
            qc[st::pk]+=sq
            pk*=p
    smooth=(arr==1)
    return lo,hi,W,smooth,maxp,qc
def run(r):
    lo,hi,W,smooth,maxp,qc=window(r)
    mp=np.where(smooth,maxp,10**9)
    bmin=int(mp.min())
    idx=np.where(mp==bmin)[0]
    # winner: cheapest query cost among minimal-B orders
    j=idx[np.argmin(qc[idx])]
    out={"r":r,"W":int(W),"bmin":bmin if bmin<10**9 else None,"n_at_bmin":int(len(idx)),
         "winner":int(lo+j),"winner_qc":float(qc[j])}
    out["unif"]={str(B):int((mp<=B).sum()) for B in THRESH}
    # per-threshold mean/min query cost among B-smooth orders (uniform)
    out["qc_mean"]={};out["qc_min"]={}
    for B in THRESH:
        msk=mp<=B
        if msk.any():
            out["qc_mean"][str(B)]=float(qc[msk].mean());out["qc_min"][str(B)]=float(qc[msk].min())
    return out,(lo,smooth,maxp,qc,mp)
if __name__=="__main__":
    P=json.load(open("primes.json"));res=[];t0=time.time()
    for i,e in enumerate(P):
        o,_=run(e["r"]);o.update({k:e[k] for k in("bits","bin","set")});res.append(o)
        if i%50==0:print(i,e["r"],o["bmin"],round(time.time()-t0,1),flush=True)
    json.dump(res,open("census.json","w"))
    print("done",time.time()-t0)
