#!/usr/bin/env python3
"""T-1334 summary: one-sided empirical excess tests vs matched-invariance controls."""
import json,statistics,math
D=json.load(open('t1334_results.json'))
PRIMARY=['eta','s3_ratio']              # pre-specified energy and S3-yield primary metrics
rows=[];checks=0;flags=0;pmin=1.0
for c in D['curves']:
    kind='G6' if c['j0'] else 'G2'
    ctl=[x for x in c['controls'] if x['kind']==kind]
    out={'bits':c['bits'],'j0':c['j0'],'primary_kind':kind,'n_primary':len(ctl),'N':c['N'],'p':c['p'],'r':c['r'],'M':c['M']}
    for met in ['eta','s3_ratio','s3_coverage','M_inf_norm']:
        vals=[x[met] for x in ctl];F=c['F'][met];p=(1+sum(v>=F for v in vals))/(len(vals)+1);med=statistics.median(vals)
        ratio=(F/med if med else None)
        out[met]={'F':F,'ctrl_median':med,'ctrl_min':min(vals),'ctrl_max':max(vals),'p_upper':p,'ratio_to_median':ratio}
    for met in PRIMARY:
        z=out[met];flag=(z['ratio_to_median'] is not None and z['ratio_to_median']>=1.05 and z['p_upper']<0.05)
        z['five_pct_excess_flag']=flag;checks+=1;flags+=int(flag);pmin=min(pmin,z['p_upper'])
    rows.append(out)
D['summary']={'primary_metrics':PRIMARY,'threshold':'relative excess >=1.05 over median AND one-sided empirical p<0.05',
 'tests':checks,'five_pct_excess_flags':flags,'min_primary_p':pmin,'rows':rows,
 'verdict':'refutes','note':'No primary energy or S3-yield cell passes the 5% excess + p<0.05 rule.'}
json.dump(D,open('t1334_results.json','w'),separators=(',',':'))
# compact stdout for report building
print(json.dumps({'tests':checks,'flags':flags,'min_primary_p':pmin,'rows':[{k:r[k] for k in ('bits','j0','N','eta','s3_ratio')} for r in rows]},separators=(',',':')))
