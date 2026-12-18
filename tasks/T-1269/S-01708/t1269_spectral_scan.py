#!/usr/bin/env python3
"""T-1269 spectral generator (needs numpy only for FFT).
Run order used to produce t1269_spectral_scan.json and t1269_sidon_lam.json:
  python3 t1269_spectral_scan.py
It scans ALL 1205 primes in [101,10007] x s in {8,16,32}; 20 random sets per cell.
"""
import numpy as np, random, json, statistics

def primes_to(n):
    sv=bytearray(b'\x01')*(n+1); sv[:2]=b'\0\0'
    for i in range(2,int(n**.5)+1):
        if sv[i]: sv[i*i:n+1:i]=b'\0'*(((n-i*i)//i)+1)
    return [i for i in range(101,n+1) if sv[i]]

def lam(r,S):
    a=np.zeros(r); a[S]=1
    return float(np.abs(np.fft.fft(a))[1:].max()/len(S))

def scan_spectral():
    rec=[]
    for r in primes_to(10007):
        for s in (8,16,32):
            rr=random.Random(r*131+s); vals=[]
            for b in range(20):
                S=rr.sample(range(r),s); vals.append(lam(r,S))
            med=statistics.median(vals); mn=min(vals); lb=((r-s)/(s*(r-1)))**.5
            rec.append([r,s,med,mn,1-mn/med,lb])
    json.dump(rec,open('t1269_spectral_scan.json','w'))

def sidon_try(r,s,seed,tries=5):
    rng=random.Random(seed)
    for _ in range(tries):
        S=[]; diffs=set(); cand=list(range(r)); rng.shuffle(cand)
        for c in cand:
            new=set(); ok=True
            for a in S:
                d=(c-a)%r
                if d in diffs or (r-d)%r in diffs or d==0: ok=False; break
                new.add(d)
            if ok:
                S.append(c); diffs|=new|{(r-x)%r for x in new}
                if len(S)==s: return S
    return None

def scan_sidon():
    pr=primes_to(10007); out={}
    for r in pr:
        for s in (8,16,32):
            S=sidon_try(r,s,r*1000+s)
            if S: out[f'{r},{s}']=lam(r,S)
    json.dump(out,open('t1269_sidon_lam.json','w'))
    return out

def witnesses():
    ss=json.load(open('t1269_spectral_scan.json'))
    top=sorted(ss,key=lambda x:-x[4])[:8]; W=[]
    for r,s,med,mn,imp,lb in top:
        rng=random.Random(r*131+s); vs=[]; sets=[]
        for b in range(20):
            S=rng.sample(range(r),s); a=np.zeros(r); a[S]=1
            vs.append(float(np.abs(np.fft.fft(a))[1:].max()/s)); sets.append(S)
        i=min(range(20),key=lambda i:vs[i])
        W.append({'r':r,'s':s,'S':sets[i],'lam':vs[i],'median':med,'improvement':imp,'lb':lb})
    json.dump(W,open('t1269_witnesses.json','w'))

if __name__=='__main__':
    scan_spectral(); scan_sidon(); witnesses()
