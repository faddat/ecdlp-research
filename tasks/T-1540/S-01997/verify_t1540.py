#!/usr/bin/env python3
"""T-1540 stdlib verifier: curve/point certificates, 300 [k]P=Q checks,
1800 paired records, and summary consistency. Runtime well under 90 s."""
import json, math, statistics, random
from T1540_analyze import GX, SIZES

def is_prime(n):
    if n < 2: return False
    small=(2,3,5,7,11,13,17,19,23,29,31,37)
    for q in small:
        if n%q==0: return n==q
    d=n-1;s=0
    while d%2==0: s+=1; d//=2
    for a in small:
        if a>=n: continue
        x=pow(a,d,n)
        if x in (1,n-1): continue
        for _ in range(s-1):
            x=x*x%n
            if x==n-1: break
        else: return False
    return True

def add(P,Q,p):
    if P is None: return Q
    if Q is None: return P
    x1,y1=P;x2,y2=Q
    if x1==x2 and (y1+y2)%p==0: return None
    m=((3*x1*x1*pow(2*y1,-1,p)) if P==Q else (y2-y1)*pow(x2-x1,-1,p))%p
    x3=(m*m-x1-x2)%p
    return x3,(m*(x1-x3)-y1)%p

def mul(k,P,p):
    R=None
    while k:
        if k&1: R=add(R,P,p)
        P=add(P,P,p);k>>=1
    return R

def main():
    meta=json.load(open('t1540_meta.json'))
    inst=[list(map(int,l.split())) for l in open('t1540_instances.txt')]
    assert len(meta)==len(inst)==300
    assert all(z[0]==i for i,z in enumerate(inst))
    assert sum(1 for x in meta if x['bits']==40)==100 and sum(1 for x in meta if x['bits']==44)==100 and sum(1 for x in meta if x['bits']==48)==100
    # group the 60 base curves (20 per bit size)
    groups={}
    for i,z in enumerate(inst):
        groups.setdefault(meta[i]['base_curve'],[]).append((i,z))
    assert len(groups)==60
    for gid,gg in groups.items():
        assert len(gg)==5
        z=gg[0][1]; p,b,r=z[1],z[2],z[3]; P=(z[4],z[5]); beta,lam=z[8],z[9]
        assert meta[gg[0][0]]['bits']==p.bit_length()
        assert is_prime(p) and is_prime(r) and p%3==1
        assert (P[1]*P[1]-P[0]*P[0]*P[0]-b)%p==0
        assert (r-(p+1))**2 <= 4*p and mul(r,P,p) is None
        assert pow(beta,3,p)==1 and beta!=1 and (lam*lam+lam+1)%r==0
        assert mul(lam,P,p)==(beta*P[0]%p,P[1])
        for i,z2 in gg:
            assert z2[1:6]+z2[8:10]==z[1:6]+z[8:10]  # same base curve; only Q/seed vary
    for i,z in enumerate(inst):
        p=z[1]; P=(z[4],z[5]); Q=(z[6],z[7]); k=meta[i]['k']
        assert mul(k,P,p)==Q and (Q[1]*Q[1]-Q[0]*Q[0]*Q[0]-z[2])%p==0
    src=open('t1540_rho3j.c').read()
    assert 'seed*2+var+12345ULL' in src and 'seed*2+var+987654321ULL' in src and 'NJ*1000003ULL' not in src
    rows=[]
    for line in open('t1540_sweep.txt'):
        t=line.split(); rows.append(dict(idx=int(t[0]),var=int(t[1]),J=int(t[2]),db=int(t[4]),r=int(t[5]),adds=int(t[6]),esc=int(t[7]),resc=int(t[8]),bad=int(t[10]),secs=float(t[11]),found=int(t[12])))
    assert len(rows)==1800 and len({(r['idx'],r['J']) for r in rows})==1800
    for i in range(300):
        rs=[r for r in rows if r['idx']==i]
        assert sorted(r['J'] for r in rs)==list(GX)
        for r in rs:
            assert r['var']==0 and r['r']==inst[i][3] and r['found']==meta[i]['k'] and r['bad']==0 and r['esc']==0 and r['resc']==0
    # summary consistency
    S=json.load(open('T1540_summary.json'))
    for b in SIZES:
        ix=[i for i,m in enumerate(meta) if m['bits']==b]
        for J in GX:
            rs=[r for r in rows if r['idx'] in ix and r['J']==J]
            ad=statistics.mean(r['adds'] for r in rs)
            q=S['rows'][f'{b}|{J}']
            assert q['mean_adds']==round(ad,1)
            assert q['mean_adds_over_sqrt_r']==round(statistics.mean(r['adds']/math.sqrt(r['r']) for r in rs),4)
            assert q['mean_secs']==round(statistics.mean(r['secs'] for r in rs),4)
        assert S['Jstar_adds'][str(b)]==min(GX,key=lambda J:S['rows'][f'{b}|{J}']['mean_adds'])
    assert S['one_octave_verdict']=='unresolved' and S['one_octave_span_ratio']==16
    assert S['one_octave_bootstrap_frequency']<0.05
    for b in SIZES:
        assert 64 in S['argmin_adds_95_set'][str(b)]
        assert S[f'best_vs_64_{b}']['ci'][0] < 1 < S[f'best_vs_64_{b}']['ci'][1]
    assert S['pooled_ratio_20_4096_norm']['ci'][0] > 1.05
    print(json.dumps({'ok':True,'instances':300,'runs':1800,'base_curves':60,'verified_k':300,'Jstar_adds':S['Jstar_adds'],'one_octave_verdict':S['one_octave_verdict']},separators=(',',':')))
if __name__=='__main__': main()
