# T-1806 verifier: recomputes raw/fresh lag-2 rates, cascade fractions and
# window dependence from shipped per-instance rows (stdlib only), and checks
# the annotation arithmetic for S-02124 / S-02313 / S-02306.
import json, math, random
from collections import defaultdict
D=json.load(open('data.json')); WV=D['windows']
rows=[dict(zip(D['row_fields'],r)) for r in D['rows']]
assert all(r['found']==1 and r['verified']==1 and r['k_ok']==1 for r in rows)
cells=defaultdict(list)
for r in rows: cells[(r['A'],r['J'],r['emode'])].append(r)
def agg(rs,idxs=None):
    if idxs is not None: rs=[rs[i] for i in idxs]
    return (sum(r['additions'] for r in rs),sum(r['period2'] for r in rs),
            [sum(r['within'][q] for r in rs) for q in range(len(WV))],
            sum(r['escapes'] for r in rs))
out={'ok':True,'solves':len(rows),'verified':sum(r['verified'] for r in rows),'cells':{},'ratios':{}}
for (A,J,e),rs in sorted(cells.items()):
    adds,p2,within,esc=agg(rs)
    out['cells'][f"A{A}_J{J}_e{e}"]=dict(
        adds=adds,lag2=p2,A_eff_raw=round(1/(J*p2/adds),4),
        within_frac=[round(w/p2,4) for w in within],
        A_eff_fresh=[round(1/(J*(p2-w)/adds),4) for w in within],
        escape_rate=round(esc/adds,6))
for e in (0,1):
    for J in (64,256):
        def rate(A,q=None,idxs=None):
            adds,p2,within,esc=agg(cells[(A,J,e)],idxs)
            return ((p2-within[q]) if q is not None else p2)/adds
        # paired cluster bootstrap over curves for raw and fresh W=1,4,16
        cis=sorted(set(r['ci'] for r in cells[(2,J,e)]))
        by_ci={A:{ci:[i for i,r in enumerate(cells[(A,J,e)]) if r['ci']==ci] for ci in cis} for A in (2,6)}
        rng=random.Random(1806+J+e); boots=defaultdict(list)
        for _ in range(2000):
            sample=[rng.choice(cis) for _ in cis]
            idx={A:[i for ci in sample for i in by_ci[A][ci]] for A in (2,6)}
            for q in (None,0,3,7): boots[q].append(rate(2,q,idx[2])/rate(6,q,idx[6]))
        entry=dict(raw_ratio=round(rate(2)/rate(6),4),
                   fresh_ratios=[round(rate(2,q)/rate(6,q),4) for q in range(len(WV))],
                   window_pred=[round((rate(2,0)/rate(6,0))*((1-1/(2*J))/(1-1/(6*J)))**(W-1),4) for W in WV])
        for q,name in ((None,'raw'),(0,'freshW1'),(3,'freshW4'),(7,'freshW16')):
            b=sorted(boots[q]); entry[name+'_ci95']=[round(b[50],4),round(b[1950],4)]
        out['ratios'][f"e{e}_J{J}"]=entry
# annotation arithmetic (values transcribed from the cited submissions;
# this checks the derived quantities, the rows above check the law itself)
ann=D['annotations']
s13=ann['S-02313']
out['annot_S02313']=dict(
  chained={k:round(1-v['lag2_fresh']/v['lag2'],4) for k,v in s13.items()},
  fresh_ratio_J64=round((s13['neg_J64']['lag2_fresh']/s13['neg_J64']['adds'])/
                        (s13['g6_J64']['lag2_fresh']/s13['g6_J64']['adds']),4),
  fresh_ratio_J256=round((s13['neg_J256']['lag2_fresh']/s13['neg_J256']['adds'])/
                         (s13['g6_J256']['lag2_fresh']/s13['g6_J256']['adds']),4),
  raw_ratio_J64=round((s13['neg_J64']['lag2']/s13['neg_J64']['adds'])/
                      (s13['g6_J64']['lag2']/s13['g6_J64']['adds']),4),
  raw_ratio_J256=round((s13['neg_J256']['lag2']/s13['neg_J256']['adds'])/
                       (s13['g6_J256']['lag2']/s13['g6_J256']['adds']),4))
s21=ann['S-02124']
out['annot_S02124']=dict(A_eff_raw={str(J):round(v['adds']/(int(J)*v['period2']),4) for J,v in s21.items()})
s06=ann['S-02306']
out['annot_S02306']=dict(ratios={J:round(s06['neg'][J]/s06['g6'][J],4) for J in s06['neg']})
print(json.dumps(out,indent=1))
print("ECDLP_RESULT_JSON: "+json.dumps(out))
