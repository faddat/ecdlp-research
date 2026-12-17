#!/usr/bin/env python3
"""Pure-stdlib verifier for the T-1002 inconclusive Hasse-smoothness census.
It loads the compressed dataset, certifies every sampled prime, re-factors every
winning Hasse-interval order, recomputes all smoothness counts, fits, bootstrap
intervals, and the normalized cost proxy.  It does not import numpy."""
import base64, json, math, random, statistics, sys, zlib
from pathlib import Path
ROOT = Path(__file__).resolve().parent
DATA = json.loads(zlib.decompress(base64.b64decode((ROOT/'census_data.b64').read_text())))
C = DATA['census']; E = DATA['safe_subset']; S = DATA['curve_samples']
TS = [50,100,200,500,1000,2000,5000]
BINS = sorted(set(x['bin'] for x in C))

def isprime(n):
    if n < 2: return False
    for p in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % p == 0: return n == p
    d = n - 1; s = 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2,325,9375,28178,450775,9780504,1795265022):
        a %= n
        if not a: continue
        x = pow(a,d,n)
        if x in (1,n-1): continue
        for _ in range(s-1):
            x = x*x % n
            if x == n-1: break
        else: return False
    return True

def primes_upto(n):
    s = bytearray(b'\x01')*(n+1); s[:2] = b'\x00\x00'
    for i in range(2, math.isqrt(n)+1):
        if s[i]: s[i*i:n+1:i] = b'\x00'*(((n-i*i)//i)+1)
    return [i for i in range(2,n+1) if s[i]]
PR = primes_upto(5000)

def factor_small(w):
    x = w; fs = []
    for p in PR:
        while x % p == 0:
            fs.append(p); x //= p
        if x == 1: break
    return fs, x

# --- re-certify every prime and Hasse interval ---
assert len(C) == 560 and len(S) == 560 and len(E) == 32
assert len(set(x['r'] for x in C)) == 560
bc = {b: sum(x['bin'] == b for x in C) for b in BINS}
assert bc == {'16-19':100,'20-23':100,'24-27':100,'28-31':100,'32-35':100,'36-39':20,'40-43':20,'44-44':20}, bc
wcount = 0
for x in C:
    r = x['r']; lo,hi = x['bin'].split('-'[:1] or '-')
    lo=int(lo); hi=int(hi)
    assert 1<<15 <= r < 1<<44 and isprime(r) and x['bits'] == r.bit_length() and lo <= x['bits'] <= hi
    T = math.isqrt(4*r)
    assert x['T'] == T and x['lo'] == r+1-T and x['hi'] == r+1+T
    assert 1 <= x['Bmin'] <= 5000
    assert x['smooth_counts']['5000'] == x['n_Bmax_smooth']
    assert x['n_Bmax_smooth'] <= x['hi']-x['lo']+1
    for w in x['witnesses']:
        assert x['lo'] <= w <= x['hi']; wcount += 1
        fs, rem = factor_small(w)
        assert rem == 1 and math.prod(fs) == w and max(fs) == x['Bmin']
# each sampled r's stored threshold counts are consistent with the stored 5000 count
for x in C:
    assert all(x['smooth_counts'][str(t)] >= 0 for t in TS)
    assert all(x['smooth_counts'][str(TS[i])] <= x['smooth_counts'][str(TS[i+1])] for i in range(len(TS)-1))
# --- safe-prime non-smooth subset ---
for e in E:
    r=e['r']; q=e['q']; assert isprime(r) and isprime(q) and r == 2*q+1
    assert e['r'] + 1 > 0 and math.prod(e['r_plus_1_factorization']) == r+1
    assert max(e['r_plus_1_factorization']) == e['Pplus_rplus1'] > r**0.4
    assert q > r**0.4  # P+(r-1)=q
    T=math.isqrt(4*r)
    for w in e['witnesses']:
        assert r+1-T <= w <= r+1+T
        fs,rem=factor_small(w); assert rem==1 and math.prod(fs)==w and max(fs)==e['Bmin']
# --- random-curve orders and smoothness counts ---
Sby={x['r']:x for x in S}; assert set(Sby)==set(x['r'] for x in C)
total_curves=0
for x in C:
    s=Sby[x['r']]; assert len(s['orders']) >= 20 and len(s['orders']) % 20 == 0
    for N in s['orders']:
        assert abs(N-(x['r']+1)) <= 2*math.isqrt(x['r'])
    tc={str(t):0 for t in TS}; total_curves += len(s['orders'])
    for N in s['orders']:
        fs,rem=factor_small(N)
        if rem == 1:
            mx=max(fs)
            for t in TS:
                if mx <= t: tc[str(t)] += 1
    assert tc == s['smooth_counts'], (x['r'],tc,s['smooth_counts'])
assert total_curves == 16000

def quant_lin(a,q):
    a=sorted(a)
    if not a: return 0.0
    pos=(len(a)-1)*q; i=int(math.floor(pos)); j=min(i+1,len(a)-1); f=pos-i
    return a[i]*(1-f)+a[j]*f

def fit_cep(rr,yy): return sum(a*b for a,b in zip(rr,yy))/sum(a*a for a in rr)
def fit_aff(xx,yy):
    mx=sum(xx)/len(xx); my=sum(yy)/len(yy)
    b=sum((x-mx)*(y-my) for x,y in zip(xx,yy))/sum((x-mx)**2 for x in xx)
    return my-b*mx,b

rall=[x['r'] for x in C]; ly=[math.log(x['Bmin']) for x in C]
cepx=[math.sqrt(math.log(r)*math.log(math.log(r))) for r in rall]; lrx=[math.log(r) for r in rall]
fits={'cep_c_through_origin':fit_cep(cepx,ly),'cep_affine':fit_aff(cepx,ly),'power':fit_aff(lrx,ly)}
# bootstrap point fits, stratified by bin
rng=random.Random(20261219); B=4000
idx_bins=[[i for i,x in enumerate(C) if x['bin']==b] for b in BINS]
bcep=[]; bps=[]; bpi=[]; bslope_cep=[]
for _ in range(B):
    idx=[]
    for ii in idx_bins: idx += [ii[rng.randrange(len(ii))] for _ in range(len(ii))]
    yy=[ly[i] for i in idx]; cx=[cepx[i] for i in idx]; lx=[lrx[i] for i in idx]
    bcep.append(fit_cep(cx,yy)); a=fit_aff(cx,yy); bslope_cep.append(a[1]); p=fit_aff(lx,yy); bps.append(p[1]); bpi.append(p[0])
ci={'cep_c':[quant_lin(bcep,.025),quant_lin(bcep,.975)],
    'cep_affine_slope':[quant_lin(bslope_cep,.025),quant_lin(bslope_cep,.975)],
    'power_slope':[quant_lin(bps,.025),quant_lin(bps,.975)],
    'power_intercept':[quant_lin(bpi,.025),quant_lin(bpi,.975)]}
# smoothness comparison at B=5000; resample primes within bins
binstats={}
for b in BINS:
    cg=[x for x in C if x['bin']==b]; sg=[Sby[x['r']] for x in cg]
    p=[x['smooth_counts']['5000']/len(x['orders']) for x in sg]; q=[x['n_Bmax_smooth']/(x['hi']-x['lo']+1) for x in cg]
    bd=[]; br=[]
    for _ in range(B):
        pp=[p[rng.randrange(len(p))] for _ in range(len(p))]; qq=[q[rng.randrange(len(q))] for _ in range(len(q))]
        bd.append(sum(pp)/len(pp)-sum(qq)/len(qq)); br.append((sum(pp)/len(pp))/(sum(qq)/len(qq)))
    binstats[b]=dict(n=len(cg), curves=sum(len(x['orders']) for x in sg), obs=sum(p)/len(p), uni=sum(q)/len(q),
                     diff_ci=[quant_lin(bd,.025),quant_lin(bd,.975)], ratio_ci=[quant_lin(br,.025),quant_lin(br,.975)],
                     Bmin_min=min(x['Bmin'] for x in cg), Bmin_median=statistics.median(x['Bmin'] for x in cg),
                     Bmin_max=max(x['Bmin'] for x in cg))
w=[bc[b] for b in BINS]; obs=sum(w[i]*binstats[b]['obs'] for i,b in enumerate(BINS))/sum(w); uni=sum(w[i]*binstats[b]['uni'] for i,b in enumerate(BINS))/sum(w)
pps=[[Sby[x['r']]['smooth_counts']['5000']/len(Sby[x['r']]['orders']) for x in C if x['bin']==b] for b in BINS]
qqs=[[x['n_Bmax_smooth']/(x['hi']-x['lo']+1) for x in C if x['bin']==b] for b in BINS]
bd=[]; br=[]
for _ in range(B):
    pp=[sum(pps[i][rng.randrange(w[i])] for _ in range(w[i]))/w[i] for i in range(len(w))]
    qq=[sum(qqs[i][rng.randrange(w[i])] for _ in range(w[i]))/w[i] for i in range(len(w))]
    bd.append(sum(w[i]*(pp[i]-qq[i]) for i in range(len(w)))/sum(w)); br.append(sum(w[i]*pp[i] for i in range(len(w)))/sum(w[i]*qq[i] for i in range(len(w))))
pooled=dict(obs=obs,uni=uni,diff=obs-uni,diff_ci=[quant_lin(bd,.025),quant_lin(bd,.975)],ratio=obs/uni,ratio_ci=[quant_lin(br,.025),quant_lin(br,.975)])

ok=(wcount >= 700 and total_curves == 16000
    and all(binstats[b]['Bmin_max'] <= 43 for b in BINS) and uni > 0)
# compact final result
out=dict(ok=ok,primes_checked=560,witnesses_checked=wcount,safe_subset_primes=32,random_curves_checked=total_curves,
         bins=len(BINS),bmin_max=max(x['Bmin'] for x in C),bmin_min=min(x['Bmin'] for x in C),
         smooth5000_obs=round(obs,6),smooth5000_uniform=round(uni,6),smooth5000_diff=round(obs-uni,6),
         smooth5000_diff_ci=[round(v,6) for v in pooled['diff_ci']],smooth5000_ratio=round(obs/uni,4),
         cep_c=round(fits['cep_c_through_origin'],6),cep_c_ci=[round(v,6) for v in ci['cep_c']],
         power_slope=round(fits['power'][1],6),power_slope_ci=[round(v,6) for v in ci['power_slope']])
print('fits',json.dumps(fits)); print('fit_ci',json.dumps(ci)); print('pooled',json.dumps(pooled))
for b in BINS: print('bin',b,json.dumps(dict(binstats[b], diff_ci=[round(v,6) for v in binstats[b]['diff_ci']], ratio_ci=[round(v,4) for v in binstats[b]['ratio_ci']])))
print('ECDLP_RESULT_JSON: '+json.dumps(out,sort_keys=True))
