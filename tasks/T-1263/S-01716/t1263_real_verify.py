#!/usr/bin/env python3
"""Stdlib verifier for the genuine-blind-EC T-1263 rerun.

Reads t1263_real_raw.b64 (gzip+base64 of the 1800 per-solve records), certifies
the three j=0 curves with fresh affine arithmetic, checks every recovered scalar
by [found]P == [d]P = Q, and recomputes the bootstrap summary in
t1263_real_summary.json (all CIs and paired ratio CIs)."""
import base64,gzip,json,math,random,statistics
B=5000; N=100
CFG=('m1_sh','m1_ind','m4_sh','m4_ind','m16_sh','m16_ind')
MS={c:int(c.split('_')[0][1:]) for c in CFG}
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
E=json.loads(gzip.decompress(base64.b64decode(open('t1263_real_raw.b64').read())).decode())
S=json.load(open('t1263_real_summary.json'))
# Curve certification
for bs,c in E['curves'].items():
 bits=int(bs);p=c['p'];r=c['r'];P=tuple(c['P']);beta=c['beta'];lam=c['lam']
 assert c['b']!=0 and is_prime(p) and is_prime(r) and p%3==1 and p.bit_length()==bits
 assert (P[1]*P[1]-P[0]**3-c['b'])%p==0 and mul(r,P,p) is None
 assert (lam*lam+lam+1)%r==0 and pow(beta,3,p)==1 and beta!=1
 assert mul(lam,P,p)==(beta*P[0]%p,P[1])
# Every one of the 1800 records, cache repeated (bits,d) pairs
seen={};counts={}
for r in E['records']:
 bits=r['bits'];cfg=r['config'];m=r['m'];d=int(r['d']);f=int(r['found'])
 assert r['verified'] and f==d and 1<=f<E['curves'][str(bits)]['r']
 assert r['elapsed_ns']>0 and r['total_steps']>0 and r['dp_count']>0
 assert r['max_worker_steps']<=r['total_steps'] and r['max_worker_steps']>=r['total_steps']/m-1
 if cfg.endswith('_ind'): assert r['total_wait_ns']==0
 key=(bits,d)
 if key not in seen:
  c=E['curves'][str(bits)];p=c['p'];P=tuple(c['P']);Q=mul(d,P,p)
  seen[key]= (mul(f,P,p)==Q)
 assert seen[key]
 counts[(bits,cfg)]=counts.get((bits,cfg),0)+1
assert len(E['records'])==1800 and len(seen)==300
for bits in E['bits']:
 assert all(counts.get((bits,cfg),0)==N for cfg in CFG)
 # same d/seed lists across all configs
 base=[(r['seed'],r['d']) for r in E['records'] if r['bits']==bits and r['config']=='m1_sh']
 for cfg in CFG:
  assert [(r['seed'],r['d']) for r in E['records'] if r['bits']==bits and r['config']==cfg]==base
# Recompute complete summary exactly (same code/seeds as t1263_real_analyze.py)
cur={24:16768657,28:268419667,32:4295002441}
def mean(v):return sum(v)/len(v)
def pct(v):v=sorted(v);return [v[int(0.025*B)],v[int(0.975*B)-1]]
summary={}
for b in E['bits']:
 sq=math.sqrt(cur[b]);summary[str(b)]={}
 for cfg in CFG:
  rs=[r for r in E['records'] if r['bits']==b and r['config']==cfg];v={k:[r[k] for r in rs] for k in ('elapsed_ns','total_steps','max_worker_steps','dp_count','total_wait_ns','restarts')}
  rng=random.Random(126300+b+sum(map(ord,cfg)))
  def boot(vals):
   bs=sorted(mean([vals[rng.randrange(N)] for _ in range(N)]) for _ in range(B));return [bs[int(.025*B)],bs[int(.975*B)-1]]
  out={}
  valsmap={'time_ms':[x/1e6 for x in v['elapsed_ns']],'total':v['total_steps'],'per_thread':[x/MS[cfg] for x in v['total_steps']],'max_worker':v['max_worker_steps'],'dp_count':v['dp_count'],'wait_ms':[x/1e6 for x in v['total_wait_ns']],'restarts':v['restarts']}
  for nm,vals in valsmap.items():out[nm]={'mean':mean(vals),'median':statistics.median(vals),'p90':sorted(vals)[int(math.ceil(.9*N))-1],'ci95':boot(vals)}
  out['density']=mean(v['dp_count'])/mean(v['total_steps']);out['lock_frac_of_m_wall']=out['wait_ms']['mean']/(MS[cfg]*out['time_ms']['mean']) if MS[cfg] else 0.0;out['verified']=True;out['n']=N
  summary[str(b)][cfg]=out
 # ratios vs m1_ind and m1_sh (same RNG streams as t1263_real_analyze.py)
 base_time=[r['elapsed_ns']/1e6 for r in E['records'] if r['bits']==b and r['config']=='m1_ind']; base_total=[r['total_steps'] for r in E['records'] if r['bits']==b and r['config']=='m1_ind']
 bsh=[r['elapsed_ns']/1e6 for r in E['records'] if r['bits']==b and r['config']=='m1_sh']; bt=[r['total_steps'] for r in E['records'] if r['bits']==b and r['config']=='m1_sh']
 for cfg in CFG:
  rs=[r for r in E['records'] if r['bits']==b and r['config']==cfg];t=[r['elapsed_ns']/1e6 for r in rs];tot=[r['total_steps'] for r in rs]
  rng=random.Random(777000+b+sum(map(ord,cfg)));sp=[];wi=[]
  for _ in range(B):
   idx=[rng.randrange(N) for _ in range(N)];sp.append(mean([base_time[i] for i in idx])/mean([t[i] for i in idx]));wi.append(mean([tot[i] for i in idx])/mean([base_total[i] for i in idx]))
  summary[str(b)][cfg]['speedup_vs_m1ind']={'mean':mean(base_time)/mean(t),'ci95':pct(sp)}
  summary[str(b)][cfg]['work_inflation_vs_m1ind']={'mean':mean(tot)/mean(base_total),'ci95':pct(wi)}
  rng=random.Random(888000+b+sum(map(ord,cfg)));sph=[];wih=[]
  for _ in range(B):
   idx=[rng.randrange(N) for _ in range(N)];sph.append(mean([bsh[i] for i in idx])/mean([t[i] for i in idx]));wih.append(mean([tot[i] for i in idx])/mean([bt[i] for i in idx]))
  summary[str(b)][cfg]['speedup_vs_m1sh']={'mean':mean(bsh)/mean(t),'ci95':pct(sph)}
  summary[str(b)][cfg]['work_inflation_vs_m1sh']={'mean':mean(tot)/mean(bt),'ci95':pct(wih)}
 # shared vs independent speedups (independent m / shared m)
 for m in (4,16):
  a=[r for r in E['records'] if r['bits']==b and r['config']==f'm{m}_sh'];c=[r for r in E['records'] if r['bits']==b and r['config']==f'm{m}_ind'];rng=random.Random(999000+b+m);sp=[]
  for _ in range(B):
   idx=[rng.randrange(N) for _ in range(N)];sp.append(mean([c[i]['elapsed_ns'] for i in idx])/mean([a[i]['elapsed_ns'] for i in idx]))
  summary[str(b)][f'speedup_ind_over_sh_m{m}']={'mean':mean([x['elapsed_ns'] for x in c])/mean([x['elapsed_ns'] for x in a]),'ci95':pct(sp)}
# We used the same generator as t1263_real_analyze.py; require exact match of means/CIs.
assert json.loads(json.dumps(summary))==S
print(json.dumps({'ok':True,'records':1800,'distinct_d_scalars':300,'curves_certified':3,'configs':6,'solves_per_cell':100,'summaries_recomputed':True},separators=(',',':')))
