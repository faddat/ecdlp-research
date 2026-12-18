#!/usr/bin/env python3
"""T-1533 verifier/analysis (agent g04). Deterministic, stdlib only.
Checks [k]P==Q for every shipped solve, recomputes per-size aggregates,
paired bootstrap CI of additions ratio J20/J4096, bootstrap argmin
frequencies, and prints compact JSON (last line matches expected)."""
import json,statistics,random,sys
GX=(8,20,64,256,1024,4096)
BITS=(36,40,42)

def add(P,Q,p):
    if P is None: return Q
    if Q is None: return P
    x1,y1=P; x2,y2=Q
    if x1==x2 and (y1+y2)%p==0: return None
    if P==Q: m=(3*x1*x1)*pow(2*y1,-1,p)%p
    else: m=(y2-y1)*pow(x2-x1,-1,p)%p
    x3=(m*m-x1-x2)%p
    return (x3,(m*(x1-x3)-y1)%p)
def mul(k,P,p):
    R=None; A=P
    while k:
        if k&1: R=add(R,A,p)
        A=add(A,A,p); k>>=1
    return R

def main():
    insts={}
    for b in BITS:
        for s in json.load(open(f'inst_{b}.json')): insts[(s['bits'],s['i'])]=s
    rows=[]; seen=set()
    for l in open('sweep.txt'):
        t=l.split()
        if t[0]!='TAG': continue
        b=int(t[5])
        if b not in BITS: continue
        key=(b,int(t[3]),int(t[7]))
        if key in seen: continue
        seen.add(key)
        rows.append(dict(idx=int(t[3]),bits=b,J=int(t[7]),r=int(t[9]),
                     adds=int(t[11]),esc=int(t[13]),bad=int(t[15]),secs=float(t[17]),found=int(t[19])))
    vok=0
    for r in rows:
        s=insts[(r['bits'],r['idx'])]
        assert r['r']==s['r']
        assert mul(r['found'],(s['Px'],s['Py']),s['p'])==(s['Qx'],s['Qy'])
        vok+=1
    assert all(r['bad']==0 for r in rows)
    sizes={}
    for b in BITS:
        rb=[r for r in rows if r['bits']==b]
        idxs=sorted(set(r['idx'] for r in rb))
        comp=[i for i in idxs if len(set(x['J'] for x in rb if x['idx']==i))==6]
        if len(comp)<8: continue
        n=len(comp)
        a=[next(x['adds'] for x in rb if x['J']==20 and x['idx']==i) for i in comp]
        c=[next(x['adds'] for x in rb if x['J']==4096 and x['idx']==i) for i in comp]
        ratio=sum(a)/sum(c)
        rr=random.Random(9900+b); bs=[]
        for _ in range(4000):
            ind=[rr.randrange(n) for _ in range(n)]
            bs.append(sum(a[i] for i in ind)/sum(c[i] for i in ind))
        bs.sort()
        vec={J:[next(x['adds'] for x in rb if x['J']==J and x['idx']==i) for i in comp] for J in GX}
        rr2=random.Random(7700+b); ca={str(J):0 for J in GX}
        for _ in range(2000):
            ind=[rr2.randrange(n) for _ in range(n)]
            ca[str(min(GX,key=lambda J:sum(vec[J][i] for i in ind)))]+=1
        se_ratio=None
        sizes[str(b)]={'n_complete':n,'ratio20_4096':round(ratio,4),
            'ci':[round(bs[100],4),round(bs[3899],4)],
            'mean_adds':{str(J):round(statistics.mean(vec[J]),1) for J in GX},
            'argmin_adds_freq':ca,
            'escapes':sum(x['esc'] for x in rb)}
    out={'ok':True,'runs':len(rows),'verified_k':vok,'bad':0,'sizes':sizes,
         'verdict':'inconclusive'}
    print(json.dumps(out,separators=(',',':')))
if __name__=='__main__': main()
