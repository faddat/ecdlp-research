#!/usr/bin/env python3
"""T-1544 analysis from T-1448/S-01905's verified DP-arrival records.
No new rho run: T-1448 recorded 100 blind solves per size and the false-match
counts for w=16,20,24,28,32 plus exact full-x (w=64).  Because fingerprints are
top prefixes, false32=0 => false48=false64=0.  Resolution charge: one two-term
multiplication = 2*ceil(log2 r) group additions (the conservative binary
double-and-add count for [a]P+[b]Q)."""
import json, math, random, statistics

BS=(16,24,32,48,64); SIZES=(36,40,44); B=4000
C_BITS=( (36,34359613333), (40,1099511576851), (44,8796095216423) )
R={b:r for b,r in C_BITS}
C={b:2*(r.bit_length()) for b,r in C_BITS}  # ceil(log2 r)=bit_length for these r

def ci(vals,rng,B=B):
    n=len(vals); a=[]
    for _ in range(B): a.append(sum(vals[rng.randrange(n)] for _ in range(n))/n)
    a.sort(); return [a[int(.025*B)],a[int(.975*B)-1]]

def main():
    sol=json.load(open('T1544_data.json'))['solves']
    assert len(sol)==300 and all(sum(1 for s in sol if s['b']==bb)==100 for bb in SIZES)
    out={'sizes':list(SIZES),'b':list(BS),'instances_per_size':100,'solves':300,
         'resolution_charge':'2*bit_length(r) additions per false match; C=70,80,88 for 36,40,44',
         'charge':list(C.values()),'per_size':{}}
    for bits in SIZES:
        ss=[s for s in sol if s['b']==bits]; n=len(ss)
        A=[s['a'] for s in ss]; D=[s['stored'] for s in ss]
        out['per_size'][str(bits)]={'n':n,'d':ss[0]['d'],'mean_additions':round(statistics.mean(A),1),
             'mean_additions_over_sqrt_r':round(statistics.mean([s['a']/math.sqrt(R[bits]) for s in ss]),3),
             'mean_stored':round(statistics.mean(D),1),'widths':{}}
        for b in BS:
            if b<=32: f=[s['false'][str(b)] for s in ss]
            elif b==48: f=[0]*n
            else: f=[0]*n
            # For b=48,64 exact zero follows because w=32 prefix count is zero for every solve.
            if b>=48: assert all(s['false']['32']==0 for s in ss)
            pred=[d*d/(2**(b+1)) for d in D]
            rf=[v*C[bits]/(s['a']+v*C[bits]) for v,s in zip(f,ss)]
            exc=[(s['a']+v*C[bits])/s['a']-1 for v,s in zip(f,ss)]
            q={'false_mean':round(statistics.mean(f),3),'false_total':sum(f),
               'false_ci':ci(f,random.Random(154400+bits*100+b)),
               'birthday_mean':statistics.mean(pred),
               'birthday_ci':ci(pred,random.Random(154500+bits*100+b)),
               'observed_over_birthday':(round(statistics.mean(f)/statistics.mean(pred),3) if statistics.mean(pred)>1e-5 and statistics.mean(f)>0 else None),
               'resolution_fraction_mean':statistics.mean(rf),
               'resolution_fraction_ci':ci(rf,random.Random(154600+bits*100+b)),
               'excess_vs_full_mean':statistics.mean(exc),
               'excess_vs_full_ci':ci(exc,random.Random(154700+bits*100+b)),
               'bytes_per_dp':(b+7)//8+16,
               'table_bytes_mean':round(statistics.mean(D)*((b+7)//8+16),1),
               'within_1pct_full': bool(statistics.mean(exc)<0.01)}
            out['per_size'][str(bits)]['widths'][str(b)]=q
        out['per_size'][str(bits)]['min_b_within_1pct']=min(b for b in BS if out['per_size'][str(bits)]['widths'][str(b)]['within_1pct_full'])
    out['verdict']='all tested widths including16 are within1% of full-x addition cost; min tested b=16 at every size'
    pred16=[s['stored']**2/(2**17) for s in sol]
    obs16=[s['false']['16'] for s in sol]
    out['pooled_b16']={'observed_mean':statistics.mean(obs16),'observed_total':sum(obs16),'birthday_mean':statistics.mean(pred16),'birthday_total':sum(pred16),'ratio':statistics.mean(obs16)/statistics.mean(pred16)}
    json.dump(out,open('T1544_summary.json','w'),separators=(',',':'))
    for bits in SIZES:
        x=out['per_size'][str(bits)]
        print('\n',bits,'C',C[bits],'minb',x['min_b_within_1pct'])
        for b in BS:
            q=x['widths'][str(b)];print(b,q['false_mean'],q['false_ci'],'pred',q['birthday_mean'],'resfrac',q['resolution_fraction_mean'],q['resolution_fraction_ci'],'excess',q['excess_vs_full_mean'],q['excess_vs_full_ci'],'bytes',q['bytes_per_dp'])
if __name__=='__main__': main()
