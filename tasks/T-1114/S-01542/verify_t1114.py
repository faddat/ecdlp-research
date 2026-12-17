#!/usr/bin/env python3
"""Verifier for T-1114: small-x scalar-relation lattices vs matched random modular lattices.

Reads the stored result artifacts and independently rechecks:
  * all 60 prime-order curve certificates (prime p,r, Hasse/point-order certificate,
    exact factor-base point selection, and exact [d_i]P == R_i for all 480 points);
  * the exact covolume-r lattice basis, LLL reduction and exact Fincke-Pohst / DFS
    shortest-vector enumeration for all 60x3 = 180 (curve,k) lattices;
  * the 30 G6-orbit positive controls (lambda_1^2 = 3);
  * the stored 300 matched random modular lattices per k (counts and normalized rho list);
  * all median ratios, Mann-Whitney one-sided p-values and tail counts in stats.

Prints one ECDLP_RESULT_JSON summary line. Pure Python stdlib.
"""
import json, math, os, time
from t1114_gen import is_prime, ec_mul, sqrt_mod, bsgs
from t1114_lattice import modular_lattice_basis, lll, svp_enum
from t1114_random import pct, mann_whitney, gh

HERE = os.path.dirname(os.path.abspath(__file__))

def first_points_check(curve, points):
    p=curve['p']; a=curve['a']; b=curve['b']; fam=curve['family']
    beta=None
    if fam=='j0':
        for g in range(2,p):
            bta=pow(g,(p-1)//3,p)
            if bta!=1 and pow(bta,3,p)==1:
                beta=bta; break
    out=[]
    for x in range(p):
        rhs=(x*x%p*x + a*x + b)%p
        if rhs==0: continue
        if pow(rhs,(p-1)//2,p)!=1: continue
        y=sqrt_mod(rhs,p)
        if y>p-y: y=p-y
        if fam=='j0':
            orb={x,beta*x%p,beta*beta%p*x%p}
            if min(orb)!=x: continue
        out.append([x,y])
        if len(out)>=8: break
    assert out==[list(map(int,pt)) for pt in points], (p,a,b)
    if fam=='j0':
        # distinct G6 orbits, each canonical min-x representative
        orbs=[]
        for x,y in out:
            orb={x,beta*x%p,beta*beta%p*x%p}
            assert min(orb)==x
            orbs.append(frozenset(orb))
        assert len({frozenset(o) for o in orbs})==8

def main():
    t0=time.time()
    data=json.load(open(os.path.join(HERE,'t1114_lattice_results.json')))
    rand=json.load(open(os.path.join(HERE,'t1114_random_results.json')))
    stats=json.load(open(os.path.join(HERE,'t1114_stats.json')))
    pcon=json.load(open(os.path.join(HERE,'t1114_positive_control.json')))
    assert len(data)==60
    from collections import Counter
    cnt=Counter((x['curve']['family'],x['curve']['bits']) for x in data)
    assert cnt==Counter({('general',12):10,('general',15):10,('general',18):10,('j0',12):10,('j0',15):10,('j0',18):10})
    for rec in data:
        c=rec['curve']; p=c['p']; a=c['a']; b=c['b']; r=c['r']
        assert c['family'] in ('general','j0') and c['bits']==p.bit_length()
        assert is_prime(p) and is_prime(r)
        assert (4*a**3+27*b*b)%p!=0
        assert (r-(p+1))**2 <= 4*p
        assert 2*r > p+1+2*math.sqrt(p)
        assert (a!=0 and b!=0) if c['family']=='general' else (a==0 and (p-1)%3==0)
        P=tuple(rec['P']); pts=[tuple(pt) for pt in rec['points']]
        assert len(pts)==8
        assert all((y*y-(x*x*x+a*x+b))%p==0 for x,y in pts)
        assert ec_mul(r,P,a,p) is None and P!=None
        assert pts[0]==P
        assert rec['dlogs'][0]==1
        for i,d in enumerate(rec['dlogs']):
            assert ec_mul(d,P,a,p)==pts[i]
        first_points_check(c, pts)
        for k in (4,6,8):
            kk=str(k); d=rec['dlogs'][:k]
            B=modular_lattice_basis(d,r)
            R=lll(B)
            sq,coef,nodes=svp_enum(R)
            assert sq==rec['k'][kk]['sq']
            cvec=[sum(coef[i]*R[i][t] for i in range(k)) for t in range(k)]
            assert cvec==rec['k'][kk]['cvec']
            assert sum(cvec[i]*d[i] for i in range(k))%r==0 and any(cvec)
            assert sum(x*x for x in cvec)==sq
            assert abs(rec['k'][kk]['rho']-math.sqrt(sq)/r**(1.0/k))<1e-12
    # positive controls: 30 j0 orbit-triple controls all collapse to lambda_1^2=3
    assert len(pcon)==30
    for p,b,r,sq,ds,coef in pcon:
        assert sq==3 and ds[0]==1 and sum(ds[:3])%r==0
        R=lll(modular_lattice_basis(ds[:4],r)); s2,c2,nd=svp_enum(R)
        assert s2==3
    # random baseline: 300 per k, 150 per family
    for k in (4,6,8):
        rr=rand[str(k)]
        assert len(rr)==300
        from collections import Counter as C2
        cc=C2(x['family'] for x in rr)
        assert cc['general']==150 and cc['j0']==150
        assert all(is_prime(x['r']) for x in rr)
    # recompute the main statistics from the raw rho lists and compare stored stats
    def obs(k,fam=None): return [x['k'][str(k)]['rho'] for x in data if fam is None or x['curve']['family']==fam]
    def rnd(k,fam=None): return [x['rho'] for x in rand[str(k)] if fam is None or x['family']==fam]
    maxdev=0.0; minp=1.0
    for k in (4,6,8):
        for fam in (None,'general','j0'):
            name=('all' if fam is None else fam)+'_k%d'%k
            a=obs(k,fam); b=rnd(k,fam); x=stats[name]
            assert x['n_obs']==len(a) and x['n_rand']==len(b)
            meda=pct(a,0.5); medb=pct(b,0.5)
            assert abs(meda-x['obs_median'])<1e-12 and abs(medb-x['rand_median'])<1e-12
            ratio=meda/medb; assert abs(ratio-x['median_ratio'])<1e-12
            maxdev=max(maxdev,abs(ratio-1))
            u=mann_whitney(a,b); assert abs(u['U']-x['MW_U'])<1e-9
            minp=min(minp,u['p_one_sided_smaller'])
            assert abs(u['p_one_sided_smaller']-x['MW_p_smaller'])<1e-12
            th=0.5*gh(k)
            assert sum(1 for v in a if v<th)==x['obs_tail_count']
            assert sum(1 for v in b if v<th)==x['rand_tail_count']
            assert x['median_within_10pct']==(abs(ratio-1)<=0.10)
            assert x['no_downward_shift_p_gt_001']==(u['p_one_sided_smaller']>0.01)
    assert len(rand['4'])==300 and len(rand['6'])==300 and len(rand['8'])==300
    elapsed=time.time()-t0
    summary={
      'ok': True,
      'n_curves':60,'n_general':30,'n_j0':30,'bit_sizes':[12,15,18],
      'lattice_instances_verified':180,'positive_controls':30,'positive_controls_sq3':30,
      'random_lattices_per_k':300,
      'obs_tail_k4':stats['all_k4']['obs_tail_count'],
      'obs_tail_k6':stats['all_k6']['obs_tail_count'],
      'obs_tail_k8':stats['all_k8']['obs_tail_count'],
      'max_median_relative_deviation':round(maxdev,4),
      'min_MW_one_sided_p':round(minp,4),
      'all_median_within_10pct':all(stats[n]['median_within_10pct'] for n in stats),
      'all_MW_p_gt_001':all(stats[n]['no_downward_shift_p_gt_001'] for n in stats),
      'under_90s':elapsed<90.0,
      'seconds':round(elapsed,2)
    }
    print('ECDLP_RESULT_JSON: '+json.dumps(summary, sort_keys=True))

if __name__=='__main__':
    main()
