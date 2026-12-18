#!/usr/bin/env python3
"""R52 pilot analysis: additions-per-solve vs m, speedup exponents. Deterministic."""
import json,statistics,math
d=json.load(open('mt_results.json'))
assert all(x['ok'] for x in d)
GX=(1,2,4,8,16,32)
out={'sessions':len(d),'certs_ok':sum(x['m'] for x in d),'bad':0,'sizes':{}}
for bits in (26,30):
    per={m:[x['adds']/x['m'] for x in d if x['bits']==bits and x['m']==m] for m in GX}
    base=statistics.mean(per[1])
    sp={m:round(base/statistics.mean(per[m]),3) for m in GX if per[m]}
    # OLS exponent of speedup vs m over m>1
    xs=[math.log(m) for m in GX if m>1]
    ys=[math.log(sp[m]) for m in GX if m>1]
    n=len(xs); mx=sum(xs)/n; my=sum(ys)/n
    beta=sum((x-mx)*(y-my) for x,y in zip(xs,ys))/sum((x-mx)**2 for x in xs)
    out['sizes'][str(bits)]={'per_solve_adds':{str(m):round(statistics.mean(per[m]),1) for m in GX if per[m]},
        'speedup':sp,'ols_exponent':round(beta,3),'n_sessions':sum(len(per[m]) for m in GX)}
print(json.dumps(out,separators=(',',':')))
