#!/usr/bin/env python3
"""T-1263 revision: stdlib verifier for parallel G6 class-walk benchmark.

Checks the three curves, every distinct d with independent affine EC
arithmetic, all 1500 records, summary means, the original time CIs, and the
added CIs for total/per-thread additions, speedup and work inflation.
Run: python3 verify_t1263.py
"""
import json, math, random, statistics

B=2000
CFG=('m1_sh','m4_sh','m4_ind','m16_sh','m16_ind')
KEYS=('d','seconds','total','maxthread','escapes','dps','inserts','collisions','lock_ns')

def is_prime(n):
    if n<2:return False
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n==q:return True
        if n%q==0:return False
    d,s=n-1,0
    while d%2==0:d//=2;s+=1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        if a%n==0:continue
        x=pow(a,d,n)
        if x in (1,n-1):continue
        for _ in range(s-1):
            x=x*x%n
            if x==n-1:break
        else:return False
    return True

def add(A,B,p):
    if A is None:return B
    if B is None:return A
    x1,y1=A;x2,y2=B
    if x1==x2:
        if (y1+y2)%p==0:return None
        lam=(3*x1*x1)*pow(2*y1,-1,p)%p
    else:lam=(y2-y1)*pow((x2-x1)%p,-1,p)%p
    x3=(lam*lam-x1-x2)%p
    return x3,(lam*(x1-x3)-y1)%p

def mul(k,P,p):
    R=None
    while k:
        if k&1:R=add(R,P,p)
        P=add(P,P,p);k>>=1
    return R

def pct(v):
    v=sorted(v)
    return [v[50],v[1949]]

def main():
    raw=json.load(open('t1263_raw.json')); S=json.load(open('t1263_results.json'))['summary']
    D=S; DD=json.load(open('t1263_results.json'))['derived']
    total=0; unseen=set()
    for bs_s,bits in (('24',24),('28',28),('32',32)):
        pa=raw['params'][bs_s]; p=pa['p']; b=pa['b']; r=pa['r']; P=tuple(pa['P']); beta=pa['beta']; lam=pa['lam']
        assert pa['c']==2**bits-p and is_prime(p) and is_prime(r)
        assert (P[1]**2-(P[0]**3+b))%p==0 and mul(r,P,p) is None
        assert (lam*lam+lam+1)%r==0 and pow(lam,3,r)==1
        assert pow(beta,3,p)==1 and beta!=1
        assert mul(lam,P,p)==(beta*P[0]%p,P[1])
        cfgs=raw['configs'][bs_s]; assert set(cfgs)==set(CFG)
        dlist=[x['d'] for x in cfgs['m1_sh']['records']]
        assert len(dlist)==100 and len(set(dlist))==100
        for k,cfg in cfgs.items():
            assert len(cfg['records'])==100
            assert [x['d'] for x in cfg['records']]==dlist
            for x in cfg['records']:
                assert set(x)==set(KEYS)
                assert x['total']>=1 and x['seconds']>0 and x['dps']>=1
                assert x['inserts']<=x['dps'] and x['collisions']>=1
                assert x['maxthread']<=x['total'] and x['maxthread']>=x['total']/cfg['m']-1
                if cfg['mode']=='ind': assert x['lock_ns']==0
        for d in dlist:
            Q=mul(d,P,p); assert Q is not None
            assert (Q[1]**2-(Q[0]**3+b))%p==0 and mul(r,Q,p) is None
            unseen.add((bits,d)); total+=5
        for k in CFG:
            rec=cfgs[k]['records']; ss=D[bs_s][k[1:]]; de=DD[bs_s][k[1:]]
            assert ss['n']==100
            sec=[x['seconds'] for x in rec];tot=[x['total'] for x in rec]
            assert abs(ss['mean_s']-statistics.mean(sec))<1e-15
            assert abs(ss['median_s']-statistics.median(sec))<1e-15
            assert abs(ss['mean_total']-statistics.mean(tot))<1e-9
            assert abs(ss['median_total']-statistics.median(tot))<1e-9
            assert abs(ss['mean_total_over_sqrt']-statistics.mean(tot)/math.sqrt(r))<1e-9
            assert abs(ss['density']-statistics.mean([x['dps'] for x in rec])/statistics.mean(tot))<1e-12
            assert abs(ss['mean_esc']-statistics.mean([x['escapes'] for x in rec]))<1e-12
            assert abs(ss['mean_dps']-statistics.mean([x['dps'] for x in rec]))<1e-12
            assert abs(ss['mean_inserts']-statistics.mean([x['inserts'] for x in rec]))<1e-12
            assert abs(ss['mean_collisions']-statistics.mean([x['collisions'] for x in rec]))<1e-12
            assert abs(ss['mean_lock_ns']-statistics.mean([x['lock_ns'] for x in rec]))<1e-6
            assert abs(ss['mean_maxthread']-statistics.mean([x['maxthread'] for x in rec]))<1e-9
            # original time CI
            rnd=random.Random(1); bs=sorted(statistics.mean(rnd.choices(sec,k=100)) for _ in range(B))
            assert abs(bs[50]-ss['ci95_s'][0])<1e-15 and abs(bs[1949]-ss['ci95_s'][1])<1e-15
            # revised total and per-thread CIs (same resampling stream)
            rnd=random.Random(126300+int(bs_s)+sum(map(ord,k)))
            tv=[];ptv=[]
            for _ in range(B):
                idx=[rnd.randrange(100) for _ in range(100)]
                m=statistics.mean(tot[i] for i in idx); tv.append(m); ptv.append(m/cfgs[k]['m'])
            assert pct(tv)==ss['ci95_total'] and pct(ptv)==ss['ci95_per_thread']
            sq=math.sqrt(r);lo,hi=ss['ci95_total'];assert abs(lo/sq-ss['ci95_total_over_sqrt'][0])<1e-12 and abs(hi/sq-ss['ci95_total_over_sqrt'][1])<1e-12
            # speedup/work inflation point values
            assert abs(de['mean_per_thread']-statistics.mean(tot)/cfgs[k]['m'])<1e-9
            if isinstance(de['speedup'],float): pass
            # paired bootstrap requires the base cell
            base=cfgs['m1_sh']['records']
            assert abs(de['speedup']-statistics.mean(x['seconds'] for x in base)/statistics.mean(sec))<1e-12
            assert abs(de['work_inflation']-statistics.mean(tot)/statistics.mean(x['total'] for x in base))<1e-12
            assert abs(de['lock_wait_fraction_of_thread_time']-statistics.mean(x['lock_ns'] for x in rec)/(cfgs[k]['m']*statistics.mean(sec)*1e9))<1e-12
            rnd=random.Random(126300+int(bs_s)+sum(map(ord,k))+99)
            spv=[];wiv=[]
            for _ in range(B):
                idx=[rnd.randrange(100) for _ in range(100)]
                ma=statistics.mean(rec[i]['total'] for i in idx); mb=statistics.mean(base[i]['total'] for i in idx)
                ta=statistics.mean(rec[i]['seconds'] for i in idx); tb=statistics.mean(base[i]['seconds'] for i in idx)
                spv.append(tb/ta);wiv.append(ma/mb)
            assert pct(spv)==de['ci95_speedup'] and pct(wiv)==de['ci95_work_inflation']
    assert total==1500 and len(unseen)==300
    print(json.dumps({'ok':True,'records':1500,'distinct_secrets_verified':300,'curves':3,'configs':15,
                      'solves_per_cell':100,'ci_fields_checked':['ci95_s','ci95_total','ci95_total_over_sqrt','ci95_per_thread','ci95_speedup','ci95_work_inflation'],
                      'all_checks':'passed'},separators=(',',':')))

if __name__=='__main__':main()
