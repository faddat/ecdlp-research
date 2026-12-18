#!/usr/bin/env python3
"""T-1504: extended exact census of u=x^3 differential-additivity conflict
fibers on 12 new certified prime-order j=0 curves r in [1000,5000].
Uses the same enumeration convention/classification as T-1433/S-01891."""
import json,time
from review_S01891_T1433_verify import analyze, symbolic_check
CURVES=[
 (1069,6,1021),(1093,14,1051),(1129,11,1063),(1213,2,1231),
 (1231,3,1213),(1237,2,1279),(1249,7,1303),(1279,3,1237),
 (1303,6,1249),(1447,3,1489),(1483,2,1447),(1543,5,1621),
]
OLD_P={1021,1033,1039,1051,1063,2029}
OLD_R={1069,1087,1033,1093,1129,1951}
def main():
 t0=time.time(); out={"curves":[]}
 assert len(CURVES)==12 and len({c[2] for c in CURVES})==12
 assert all(c[0] not in OLD_P and c[2] not in OLD_R and 1000<=c[2]<=5000 for c in CURVES)
 for p,b,r in CURVES:
  res=analyze(p,b,r); out["curves"].append(res); print('done',p,b,r,res['conflicting_triples'],res['fiber_size_histogram'],flush=True)
 out['symbolic']=symbolic_check(); out['seconds']=round(time.time()-t0,1)
 out['ok']=all(c['conflicting_triples']==c['r']-1 for c in out['curves'])
 json.dump(out,open('t1504_results.json','w'),separators=(',',':'))
 print('DONE',out['seconds'],out['ok'])
if __name__=='__main__': main()
