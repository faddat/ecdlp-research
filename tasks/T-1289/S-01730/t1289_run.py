#!/usr/bin/env python3
"""T-1289 offline G6-orbit table attack: random-walk table, online consecutive walk.
Uses the certified curves of T-1264/T-1263; every success is checked by EC scalar mult."""
import json, math, random, sys, statistics, bisect
sys.path.insert(0,'.'); import T1264_prev_verify_t1264 as M

BITS=(24,28,32)
# S and T are fractions of b=sqrt(r/6); n=100 independent trials for every cell.
SF=[0.05,0.1,0.2,0.4]; TF=[0.05,0.1,0.2,0.4,1.0,2.0]; NTRIAL=100
BASE={24:math.sqrt(16768657/6),28:math.sqrt(268419667/6),32:math.sqrt(4295002441/6)}
BASELINE={24:2139.1,28:9031.3,32:32223.6} # T-1263 real-EC m1ind mean additions

def uk6(T): return 1+3*T*(T-1)

def G6(bits):
 c=M.CURVES[bits]; r=c['r']; lam=c['lam']
 return sorted(set([1,r-1,lam,(r-lam)%r,(lam*lam)%r,(r-(lam*lam)%r)%r]))

def canonx(x,bits):
 c=M.CURVES[bits]; p=c['p']; b=c['beta']
 return min(x,b*x%p,b*b%p*x%p)

def build(bits,maxS):
 c=M.CURVES[bits]; p=c['p']; r=c['r']; P=c['P']; R=random.Random(0x1289000+bits)
 # a random walk of S additions: precompute 256 random jumps (256 scalar mults once)
 jumps=[R.randrange(1,r) for _ in range(256)]
 DJ=[M.ec_mul(d,P,p) for d in jumps]
 a=R.randrange(1,r); H=M.ec_mul(a,P,p)
 A=[]; X=[]; seen=set(); i=0
 while len(A)<maxS:
  xi=canonx(H[0],bits)
  if xi not in seen:
   seen.add(xi); A.append(a); X.append(xi)
  a=(a+jumps[i%256])%r
  H=M.ec_add(H,DJ[i%256],p); i+=1
  if i>maxS*100: raise RuntimeError('walk did not find distinct classes')
 assert len(X)==maxS and len(set(X))==maxS
 return A,X

def run():
 out={'bits':list(BITS),'n_trials':NTRIAL,'sf':SF,'tf':TF,'baselines':BASELINE,'rows':[],
      'protocol':'offline table = G6 scalar-orbit closure of S random-walk exponents [a_i]P; online: choose uniform s, test exponents n+s+j for j=0..T-1 against table classes; all hits checked by [candidate]P=Q; no asymptotic claim'}
 for bits in BITS:
  r=M.CURVES[bits]['r']; p=M.CURVES[bits]['p']; P=M.CURVES[bits]['P']; Z=G6(bits)
  Ss=[max(1,round(f*BASE[bits])) for f in SF]; Ts=[max(1,round(f*BASE[bits])) for f in TF]
  maxS=max(Ss); A,X=build(bits,maxS)
  # X are canonical x classes; use scalar orbits as exact G6 membership sets
  print(bits,'Ss',Ss,'Ts',Ts,'maxS',maxS,flush=True)
  for S in Ss:
   prefix=A[:S]
   U=sorted({(z*a)%r for a in prefix for z in Z})
   Uset=set(U)
   # exact uniform-x coverage probability for a consecutive T-step interval by circular gaps
   gaps=[(U[(i+1)%len(U)]-U[i])%r for i in range(len(U))]
   assert all(g>0 for g in gaps)
   usable_upto=len(U)
   for T in Ts:
    fail=sum(max(0,g-T) for g in gaps); coverage=r-fail; pred=coverage/r
    # R22.1 finite bound using sbits=ceil(log2 S), Uk6(T): usually vacuous
    sb=(S-1).bit_length(); bound=min(r,(2**sb)*uk6(T)); bprob=bound/r
    # one common random n,s stream per cell; independent trials within cell
    R=random.Random(0x1289100+bits*1000003+S*101+T*17)
    succ=0; verified=0; sums=0
    for it in range(NTRIAL):
     n=1+R.randrange(r-1); s=R.randrange(r)
     x=(n+s)%r
     pos=bisect.bisect_left(U,x)
     if pos<len(U): u=U[pos]; dist=u-x
     else: u=U[0]; dist=U[0]+r-x
     if dist<T:
      j=dist; cand=(u-s-j)%r; Q=M.ec_mul(n,P,p)
      ok=(M.ec_mul(cand,P,p)==Q)
      succ+=1; sums+=1
      if not ok: print('BAD',bits,S,T,it,n,s,u,cand); raise SystemExit(1)
      verified+=1
    rate=succ/NTRIAL
    # nonparametric bootstrap 95% CI for a binomial proportion over trials (2000 resamples)
    br=random.Random(0x1289200+bits*999+s*3+T*7); bs=[]
    for _ in range(2000):
     cnt=sum(1 if br.random()<rate else 0 for _ in range(NTRIAL)); bs.append(cnt/NTRIAL)
    bs.sort(); ci=[bs[50],bs[1949]]
    row={'bits':bits,'S':S,'T':T,'successes':succ,'verified_successes':verified,'n':NTRIAL,'rate':rate,'ci95_bootstrap':ci,
         'U_size':len(U),'coverage_pred':pred,'poisson_pred':1-math.exp(-6*S*T/r),
         'r22_1_bound_prob':bprob,'r22_1_bound_n':bound,'sbits':sb,
         'online_additions':T,'offline_additions':S-1,'offline_scalar_mult':257,
         'baseline_additions':BASELINE[bits],'total_naive':S-1+T,
         'success_rate_over_baseline':rate}
    out['rows'].append(row)
    s=1
  print('done',bits,flush=True)
 json.dump(out,open('t1289_raw.json','w'),separators=(',',':'))
 print('rows',len(out['rows']))
if __name__=='__main__':run()
