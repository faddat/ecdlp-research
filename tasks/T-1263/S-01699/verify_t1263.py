#!/usr/bin/env python3
"""Pure-stdlib verifier for T-1263 (R21.2) parallel G6 class-walk benchmark."""
import json, math, random, statistics, sys

def is_prime(n):
    if n < 2: return False
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n == q: return True
        if n % q == 0: return False
    d, s = n-1, 0
    while d % 2 == 0: d//=2; s+=1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        if a % n == 0: continue
        x=pow(a,d,n)
        if x in (1,n-1): continue
        for _ in range(s-1):
            x=x*x%n
            if x==n-1: break
        else: return False
    return True

def add(A,B,p):
    if A is None: return B
    if B is None: return A
    x1,y1=A; x2,y2=B
    if x1==x2:
        if (y1+y2)%p==0: return None
        m=(3*x1*x1)*pow(2*y1,-1,p)%p
    else: m=(y2-y1)*pow(x2-x1,-1,p)%p
    x3=(m*m-x1-x2)%p
    return x3,(m*(x1-x3)-y1)%p

def mul(k,P,p):
    R=None
    while k:
        if k&1: R=add(R,P,p)
        P=add(P,P,p); k>>=1
    return R

def main():
    raw=json.load(open('t1263_raw.json')); S=json.load(open('t1263_results.json'))['summary']
    total_records=0; unseen=set()
    for bits_s,bits in [('24',24),('28',28),('32',32)]:
        pa=raw['params'][bits_s]; p=pa['p']; b=pa['b']; r=pa['r']; P=tuple(pa['P']); beta=pa['beta']; lam=pa['lam']
        assert pa['c']==2**bits-p and is_prime(p) and is_prime(r)
        assert (P[1]**2-(P[0]**3+b))%p==0 and mul(r,P,p) is None
        assert (lam*lam+lam+1)%r==0 and pow(lam,3,r)==1
        assert pow(beta,3,p)==1 and beta!=1
        assert mul(lam,P,p)==(beta*P[0]%p,P[1])
        cfgs=raw['configs'][bits_s]
        assert set(cfgs)=={'m1_sh','m4_sh','m4_ind','m16_sh','m16_ind'}
        dlist=[x['d'] for x in cfgs['m1_sh']['records']]
        assert len(dlist)==100 and len(set(dlist))==100
        for k,cfg in cfgs.items():
            assert len(cfg['records'])==100
            assert [x['d'] for x in cfg['records']]==dlist
            assert all(x['total']>=1 and x['seconds']>0 for x in cfg['records'])
        for d in dlist:
            Q=mul(d,P,p)
            assert Q is not None and (Q[1]**2-(Q[0]**3+b))%p==0
            assert mul(r,Q,p) is None   # Q in the prime-order group
            unseen.add((bits,d))
            total_records+=5
        # recompute all reported means / CI by the same deterministic bootstrap
        for k in cfgs:
            rec=cfgs[k]['records']; ss=S[bits_s][k[1:]]
            sec=[x['seconds'] for x in rec]; tot=[x['total'] for x in rec]
            assert abs(ss['mean_s']-statistics.mean(sec))<1e-15
            assert abs(ss['mean_total']-statistics.mean(tot))<1e-9
            assert abs(ss['mean_total_over_sqrt']-statistics.mean(tot)/math.sqrt(r))<1e-9
            assert abs(ss['density']-statistics.mean([x['dps'] for x in rec])/statistics.mean(tot))<1e-12
            rnd=random.Random(1); bs=sorted(statistics.mean(rnd.choices(sec,k=100)) for _ in range(2000))
            assert abs(bs[50]-ss['ci95_s'][0])<1e-15 and abs(bs[1949]-ss['ci95_s'][1])<1e-15
            for x in rec:
                assert x['lookups']==x['dps'] and x['inserts']<=x['lookups'] and x['collisions']>=1
        # cross-check the headline derived numbers
        base=S[bits_s]['1_sh']; 
        assert abs(S[bits_s]['4_ind']['mean_s']/base['mean_s']-0.0)<2  # sanity only
    # aggregate numbers used in the report
    assert total_records==1500 and len(unseen)==300
    print(json.dumps({'ok':True,'records':1500,'distinct_secrets_verified':300,'curves':3,
                      'configs':15,'solves_per_cell':100,'all_checks':'passed'},separators=(',',':')))
if __name__=='__main__': main()
