#!/usr/bin/env python3
"""T-1334 stdlib verifier: re-certify 12 curves and factor bases, regenerate all 360
controls from stored seeds, recompute exact integer E and S3 counts for every base,
recompute full FFT for the 12 F_H bases, verify every stored Fourier maximum by its
frequency witness, check all summary p-values/flags. <60 s, no numpy/compiler."""
import json,math,random,statistics,cmath,time
import t1334_measure as M

def main():
    t0=time.time();D=json.load(open('t1334_results.json'));R=D['curves']
    CC={(x['bits'],x['j0']):x for x in json.load(open('t1334_curves.json'))}
    for x in R:
        cc=CC[(x['bits'],x['j0'])];assert all(x[k]==cc[k] for k in ('p','a','b','r','M'));x['P']=cc['P']
    assert len(R)==12 and sum(x['j0'] for x in R)==6 and sum(not x['j0'] for x in R)==6
    assert sorted(x['bits'] for x in R)==[10,10,11,11,12,12,13,13,14,14,16,16]
    for c in R:
        p,a,b,r,P=c['p'],c['a'],c['b'],c['r'],tuple(c['P'])
        assert M.is_prime(p) and M.is_prime(r)
        assert (4*pow(a,3,p)+27*b*b)%p!=0
        assert (P[1]*P[1]-P[0]**3-a*P[0]-b)%p==0
        assert M.mul(r,P,a,p) is None
        s=math.isqrt(p);assert abs(p+1-r)<=2*s+2 and 4*s+2<r
        assert (p-1)%c['M']==0 and s//2<=c['M']<=2*s
        if c['j0']:assert a==0 and c['M']%3==0
        else:assert a!=0
        L=M.make_logs(c);assert L['S']==c['S'] and L['lam']==c['lam'] and L['g']==c['g'] and L['h']==c['h']
        assert len(set(c['S']))==c['N']==len(c['S']) and c['N']%2==0
        if c['j0']:assert c['N']%6==0
    # full stats for factor bases (12 FFTs); exact stats for every control plus witness
    nB=0;nE=0;nW=0
    for c in R:
        r=c['r'];blue=M.Bluestein(r)
        F=M.stats(c['S'],r,blue)
        for k,v in F.items():
            if isinstance(v,float):assert abs(v-c['F'][k])<=1e-9*max(1,abs(v))
            else:assert v==c['F'][k]
        nB+=1
        orbs=M.make_orbits(c['lam'],r) if c['j0'] else None
        for x in c['controls']:
            assert x['kind'] in ('plain','G2','G6') and x['kind'] in (( 'G6','G2','plain') if c['j0'] else ('G2','plain'))
            assert x['N']==c['N']
            S=M.make_control(x['kind'],r,c['N'],c['lam'],orbs,random.Random(x['seed']))
            assert len(set(S))==len(S)==c['N']
            # exact pair/triple counts
            c2,q,E=M.conv_exact(S,r);N=len(S);m3=N**3/r
            assert E==x['E']
            assert x['s3_max']==max(q) and x['s3_min']==min(q)
            assert x['s3_coverage']==sum(1 for z in q if z>0)
            assert abs(x['s3_ratio']-max(q)*r/N**3)<1e-8
            assert abs(x['s3_coverage_frac']-x['s3_coverage']/r)<1e-15
            assert abs(x['s3_L2_sq']-sum((z-m3)**2 for z in q))<1e-4
            assert x['L2_sq']==N*(r-N) and 0<=x['parseval_rel_err']<1e-7 and 0<=x['fft4_vs_E_rel_err']<1e-6
            assert abs(x['eta']-(E-3*N*N+3*N)/(N**4/r))<1e-9
            assert abs(x['E_over_random']-E*r/N**4)<1e-9
            # Fourier maximum witness: recompute the coefficient at the stored frequency
            t=x['M_inf_arg'];z=sum(complex(math.cos(-2*math.pi*t*s/r),math.sin(-2*math.pi*t*s/r)) for s in S)
            assert abs(abs(z)-x['M_inf'])<1e-6*max(1,x['M_inf']), (c['bits'],c['j0'],x['kind'],x['seed'],abs(z),x['M_inf'])
            assert abs(x['M_inf_norm']-x['M_inf']/math.sqrt(2*N*(1-N/r)*math.log((r-1)/2)))<1e-9
            nE+=1;nW+=1
    # recompute summary empirical p-values
    S=D['summary'];assert S['primary_metrics']==['eta','s3_ratio'] and S['tests']==24 and S['five_pct_excess_flags']==0
    mp=1.0
    for c,srow in zip(R,S['rows']):
        kind='G6' if c['j0'] else 'G2';C=[x for x in c['controls'] if x['kind']==kind]
        assert len(C)==24 and srow['primary_kind']==kind and srow['n_primary']==24
        for met in ['eta','s3_ratio']:
            vals=[x[met] for x in C];F=c['F'][met];p=(1+sum(v>=F for v in vals))/(len(vals)+1);med=statistics.median(vals)
            assert abs(p-srow[met]['p_upper'])<1e-15 and abs(med-srow[met]['ctrl_median'])<1e-12
            assert (srow[met]['ratio_to_median'] is None) or abs(F/med-srow[met]['ratio_to_median'])<1e-12
            assert srow[met]['five_pct_excess_flag']==False
            mp=min(mp,p)
    assert abs(mp-S['min_primary_p'])<1e-15 and S['verdict']=='refutes'
    print(json.dumps({'ok':True,'curves':12,'j0':6,'general':6,'factor_bases':12,
      'controls':nE,'exact_energy_and_S3_controls_recomputed':nE,'fourier_witnesses':nW,
      'full_fft_factor_bases':nB,'primary_tests':24,'five_pct_excess_flags':0,'min_primary_p':mp,
      },separators=(',',':')))
if __name__=='__main__':main()
