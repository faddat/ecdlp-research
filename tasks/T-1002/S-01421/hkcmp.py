import json,sys,math,random
import numpy as np
sys.path.insert(0,'.')
import census
P={e['r']:e for e in json.load(open('primes.json'))}
rows=[]
for line in open('hk_out.txt'):
    a=list(map(int,line.split()));r=a[0];h=np.array(a[1:],dtype=np.float64)
    m=math.isqrt(4*r);assert len(h)==m+1,(r,len(h),m)
    lo,hi,W,smooth,maxp,qc=census.window(r)
    # window index i <-> N=lo+i ; t=r+1-N ; |t| index
    t=np.abs(r+1-(lo+np.arange(W)))
    w=h[t]/ (12.0*r)           # weights in sixths -> probabilities summing to 1
    assert abs(w.sum()-1)<1e-9
    mp=np.where(smooth,maxp,10**9)
    o={"r":r,"bits":P[r]['bits'],"bin":P[r]['bin']}
    o["p_unif"]={};o["p_hk"]={};o["q_hk"]={};o["q_unif"]={}
    for B in census.THRESH:
        m_=mp<=B
        pu=float(m_.mean());ph=float(w[m_].sum())
        o["p_unif"][str(B)]=pu;o["p_hk"][str(B)]=ph
        if m_.any():
            o["q_unif"][str(B)]=float(qc[m_].mean())
            if ph>0:o["q_hk"][str(B)]=float((w[m_]*qc[m_]).sum()/ph)
    rows.append(o)
json.dump(rows,open('hk_compare.json','w'))
# summary ratio p_hk/p_unif for several B, by bin with bootstrap CI over primes (pooled ratio of sums)
rng=random.Random(7)
print('n',len(rows))
for B in (23,41,97,997):
    for bn in sorted(set(o['bin'] for o in rows)):
        sel=[o for o in rows if o['bin']==bn]
        pu=[o['p_unif'][str(B)] for o in sel];ph=[o['p_hk'][str(B)] for o in sel]
        rat=sum(ph)/sum(pu)
        bs=[]
        for _ in range(2000):
            idx=[rng.randrange(len(sel)) for _ in sel]
            bs.append(sum(ph[i] for i in idx)/sum(pu[i] for i in idx))
        bs.sort();print(B,bn,len(sel),round(rat,3),round(bs[50],3),round(bs[1949],3))
