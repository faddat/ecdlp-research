#!/usr/bin/env python3
import json,math
D=json.load(open('t1289_raw.json')); R=D['rows']; n=len(R)
inside=sum(r['ci95_bootstrap'][0]<=r['coverage_pred']<=r['ci95_bootstrap'][1] for r in R)
zs=[]
for r in R:
 p=r['coverage_pred']; sd=math.sqrt(max(p*(1-p),1e-18)/r['n']); zs.append((abs(r['rate']-p)/sd,r['bits'],r['S'],r['T']))
by={};
for b in D['bits']:
 q=[r for r in R if r['bits']==b]; by[str(b)]={
  'cells':len(q),'trials':sum(x['n'] for x in q),'successes':sum(x['successes'] for x in q),
  'max_rate':max(x['rate'] for x in q),'best_under_baseline':max([x for x in q if x['S']+x['T']<=x['baseline_additions']],key=lambda x:x['rate'])['rate'],
  'min_total_for_at_least_half':min([x['S']+x['T'] for x in q if x['rate']>=.5],default=None),
  'baseline':q[0]['baseline_additions']}
S={'ok':True,'rows':n,'cells':n,'trials_per_cell':100,'total_trials':sum(r['n'] for r in R),
 'total_successes':sum(r['successes'] for r in R),'verified_successes':sum(r['verified_successes'] for r in R),
 'by_bits':by,'coverage_ci_inside':inside,'cells_with_zero_success':sum(r['successes']==0 for r in R),
 'max_z':{'z':round(max(zs)[0],3),'bits':max(zs)[1],'S':max(zs)[2],'T':max(zs)[3]},
 'max_abs_rate_minus_coverage':round(max(abs(r['rate']-r['coverage_pred']) for r in R),5),
 'r22_bound_nontrivial_cells':sum(r['r22_1_bound_prob']<1 for r in R),
 'r22_bound_violations':sum(r['rate']>r['r22_1_bound_prob'] for r in R),
 'max_coverage_pred':max(r['coverage_pred'] for r in R),
 'protocol':D['protocol']}
print(json.dumps(S,separators=(',',':')))
