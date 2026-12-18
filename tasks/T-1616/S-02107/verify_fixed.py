#!/usr/bin/env python3
"""T-1616 corrected verifier: runs original verify.py's independent checks,
certifies the 20 actual T-1566 curves from results_compact params, checks all
1200 k/nt rows, and recomputes all ratio and per-lag cycle CIs with a fixed
hierarchical cluster bootstrap (curves, then targets)."""
import json,math,random,subprocess,sys

# 1. Run the original verifier (3 small curves, port check, all 1200 k via ITS Q records).
r=subprocess.run([sys.executable,'verify.py'],capture_output=True,text=True,timeout=110)
assert r.returncode==0,(r.returncode,r.stderr[-500:])
line=[x for x in r.stdout.splitlines() if x.startswith('ECDLP_RESULT_JSON:')][-1]
assert json.loads(line.split(':',1)[1])=={'ok':True,'small_curves':3,'port_matches_c':2,'k_verified':1200,'solves':1200}

# Reuse is_prime/jmul definitions (not main) from the original verifier.
src=open('verify.py').read().split('\ndef main():')[0]
ns={}; exec(src,ns); is_prime=ns['is_prime']; jmul=ns['jmul']

R=json.load(open('results_compact.json')); h=R['header']; idx={k:i for i,k in enumerate(h)}
rows=R['rows']; P=R['params']; S=json.load(open('summary.json'))
assert len(rows)==1200 and len(P)==20

# 2. Certify all 20 actual curves. b is recovered from the on-curve equation.
for key,v in P.items():
    p,r_,Pnt,beta,lam=v['p'],v['r'],tuple(v['P']),v['beta'],v['lam']
    b=(Pnt[1]*Pnt[1]-Pnt[0]**3)%p
    assert is_prime(p) and is_prime(r_) and p%3==1 and b!=0,(key,'basic')
    assert pow(beta,3,p)==1 and beta!=1,(key,'beta')
    assert (lam*lam+lam+1)%r_==0 and lam!=0,(key,'lam')
    assert jmul(r_,Pnt,p,b) is None,(key,'rP')
    assert jmul(lam,Pnt,p,b)==(beta*Pnt[0]%p,Pnt[1]),(key,'phi')

# 3. All 1200 k, planted-scalar equality, verified flag and pairing.
from collections import defaultdict
G=defaultdict(list)
for x in rows: G[(x[0],x[1],x[2])].append(x)
assert len(G)==400 and all(len(v)==3 for v in G.values())
assert all(len({x[3] for x in v})==3 for v in G.values())
assert all(len({x[4] for x in v})==1 and len({x[5] for x in v})==1 for v in G.values())
assert all(x[7]==1 and x[8]==x[5] for x in rows)
for x in rows:
    v=P[f'{x[0]}_{x[1]}']; p,rr,Pnt=v['p'],v['r'],tuple(v['P'])
    assert 0 < x[8] < rr
    b=(Pnt[1]*Pnt[1]-Pnt[0]**3)%p
    assert jmul(x[8],Pnt,p,b)==jmul(x[5],Pnt,p,b)

# 4. Recompute adds/sqrt(r_i) with each record's own r.
def cell(bits): return [x for x in rows if x[0]==bits]
for bits in (44,48):
    allc=cell(bits); d={}
    for x in allc: d.setdefault((x[1],x[2]),{})[x[3]]=x
    keys=list(d); byc=[[k for k in keys if k[0]==c] for c in range(10)]
    for j in (256,1024,4096):
        V=[x for x in allc if x[3]==j]
        corr=sum(x[9]/math.sqrt(P[f'{bits}_{x[1]}']['r']) for x in V)/len(V)
        assert abs(corr-S[f'b{bits}_j{j}']['adds_sqrtr'])<1e-12
    # hierarchical cluster bootstrap, same fixed seeds as rebuild_bootstrap.py
    for j in (1024,4096):
      for base in (256,1024):
        if j==base: continue
        point=sum(d[k][j][9] for k in keys)/sum(d[k][base][9] for k in keys)
        seed=900000+bits*1000+j*10+base; rng=random.Random(seed); vv=[]
        for _ in range(3000):
            sm=[]
            for _ in range(10):
                c=rng.randrange(10); sm += [byc[c][rng.randrange(20)] for _ in range(20)]
            vv.append(sum(d[k][j][9] for k in sm)/sum(d[k][base][9] for k in sm))
        vv.sort(); o=S[f'b{bits}_j{j}_ratio_j{base}']
        assert abs(point-o['point'])<1e-12 and abs(vv[75]-o['lo'])<1e-12 and abs(vv[2924]-o['hi'])<1e-12
    for j in (256,1024,4096):
      for lag,ix in (('cycles',10),('cyc2',11),('cyc3',12),('cyc4',13)):
        point=sum(d[k][j][ix] for k in keys)/sum(d[k][j][9] for k in keys)*1e5
        rng=random.Random(800000+bits*1000+j*10+ix); vv=[]
        for _ in range(3000):
            sm=[]
            for _ in range(10):
                c=rng.randrange(10); sm += [byc[c][rng.randrange(20)] for _ in range(20)]
            vv.append(sum(d[k][j][ix] for k in sm)/sum(d[k][j][9] for k in sm)*1e5)
        vv.sort(); o=S[f'b{bits}_j{j}_{lag}_ci']
        assert abs(point-o['point'])<1e-12 and abs(vv[75]-o['lo'])<1e-10 and abs(vv[2924]-o['hi'])<1e-10
    # new reciprocal-direction intervals must equal reciprocals of the forward bootstrap
    a=S[f'b{bits}_j1024_ratio_j256']; b=S[f'b{bits}_j256_ratio_j1024']
    assert abs(b['point']-1/a['point'])<1e-12 and abs(b['lo']-1/a['hi'])<1e-12 and abs(b['hi']-1/a['lo'])<1e-12

print(json.dumps({'ok':True,'small_curves':3,'port_matches_c':2,'k_verified':1200,'solves':1200,'curves_certified':20,'bootstrap_recomputed':True}))
