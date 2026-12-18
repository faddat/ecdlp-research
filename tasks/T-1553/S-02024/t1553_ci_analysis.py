#!/usr/bin/env python3
"""T-1553 revision: bootstrap 95% CIs for additions, capped waste, capped
trails, collision-delay and elapsed, and strict per-cell optimal c."""
import json,statistics,random
D=json.load(open('t1553_data.json')); H=D['row_header']; R=[dict(zip(H,r)) for r in D['rows']]
BS=(2,4,8,16,40,0); DP=(8,12); SIZES=(40,44); B=3000
def ci(vals,seed):
    n=len(vals); rr=random.Random(seed); o=[]
    for _ in range(B): o.append(sum(vals[rr.randrange(n)] for _ in range(n))/n)
    o.sort(); return [round(o[int(.025*B)],4),round(o[int(.975*B)-1],4)]
def metr(rs):
    dl=[(x['coll_trail_cur']+x['coll_trail_stored'])/2 for x in rs]
    return {'additions':[x['additions'] for x in rs],'capped_additions':[x['capped_additions'] for x in rs],
            'waste_frac':[x['capped_additions']/x['additions'] for x in rs], 'capped_trails':[x['capped_trails'] for x in rs],
            'delay':dl,'elapsed_s':[x['elapsed_ns']/1e9 for x in rs]}
out={'cells':{},'optimal':{}}
for bits in SIZES:
 for dp in DP:
  vals={}
  for c in BS:
   rs=[x for x in R if x['bits']==bits and x['dpbits']==dp and x['capmult']==c]; assert len(rs)==50
   m=metr(rs); vals[c]=m
   rec={}
   for k,v in m.items():
    rec[k+'_mean']=round(statistics.mean(v),4 if k=='waste_frac' or k=='elapsed_s' else 2)
    # round delay/additions absolute as float, fine
    rec[k+'_ci']=ci(v, 15530000+bits*100+dp*10+c+ (1 if k in ('capped_additions','capped_trails','delay','elapsed_s') else 0)*100000)
   out['cells'][f'{bits}|{dp}|{c}']=rec
  opt=min(BS,key=lambda c:statistics.mean(vals[c]['additions']))
  out['optimal'][f'{bits}|{dp}']={'c_argmin':opt,'mean':round(statistics.mean(vals[opt]['additions']),1),
      'within_1e-6_of_min':[c for c in BS if statistics.mean(vals[c]['additions'])<=statistics.mean(vals[opt]['additions'])+1e-6],
      'c_up':[c for c in BS if c>=8]}
json.dump(out,open('t1553_ci_summary.json','w'),separators=(',',':'))
print('written')
for key in out['optimal']: print(key,out['optimal'][key])
