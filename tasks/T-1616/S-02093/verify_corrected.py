#!/usr/bin/env python3
"""Corrected stdlib verifier for the T-1616 resubmission.  Runs the original
independent checks (small curves, Python port, all [k]P=Q), then recomputes the
corrected adds/sqrt(r) normalization from results_compact.json using each
record's own curve r."""
import json,math,subprocess,sys

out=subprocess.run([sys.executable,'verify.py'],capture_output=True,text=True,timeout=110)
assert out.returncode==0,(out.returncode,out.stderr[-500:])
line=[l for l in out.stdout.splitlines() if l.startswith('ECDLP_RESULT_JSON:')][-1]
base=json.loads(line.split(':',1)[1])
assert base=={'ok':True,'small_curves':3,'port_matches_c':2,'k_verified':1200,'solves':1200},base

R=json.load(open('results_compact.json')); h=R['header']; idx={k:i for i,k in enumerate(h)}
rows=R['rows']; P=R['params']; assert len(rows)==1200
from collections import defaultdict
g=defaultdict(list)
for x in rows:
    g[(x[0],x[1],x[2])].append(x)
assert len(g)==400 and all(len(v)==3 for v in g.values())
assert all(len({v[3] for v in vv})==3 for vv in g.values())
assert all(len({v[4] for v in vv})==1 for vv in g.values())  # same seed across J
assert all(len({v[5] for v in vv})==1 for vv in g.values())  # same planted nt
assert all(x[7]==1 for x in rows) and all(x[8]==x[5] for x in rows)
assert all(v[3] for vv in g.values() for v in vv)

S=json.load(open('summary.json'))
for b in (44,48):
    for j in (256,1024,4096):
        V=[x for x in rows if x[0]==b and x[3]==j]
        corr=sum(x[9]/math.sqrt(P[f'{b}_{x[1]}']['r']) for x in V)/len(V)
        assert abs(corr-S[f'b{b}_j{j}']['adds_sqrtr'])<1e-12,(b,j,corr,S[f'b{b}_j{j}']['adds_sqrtr'])
        # also recompute the unaffected cycle-rate/DP summary cells from rows
        cc=S[f'b{b}_j{j}']
        assert abs(cc['cyc1e5']-sum(x[10] for x in V)/sum(x[9] for x in V)*1e5)<1e-9
        assert abs(cc['c2_1e5']-sum(x[11] for x in V)/sum(x[9] for x in V)*1e5)<1e-9
        assert abs(cc['c3_1e5']-sum(x[12] for x in V)/sum(x[9] for x in V)*1e5)<1e-9
        assert abs(cc['c4_1e5']-sum(x[13] for x in V)/sum(x[9] for x in V)*1e5)<1e-9
        assert cc['capped']==sum(x[16] for x in V)
        assert abs(cc['dp']-sum(x[15] for x in V)/len(V))<1e-9
        assert abs(cc['useless']-sum(x[17] for x in V)/len(V))<1e-9
print(json.dumps({'ok':True,'small_curves':3,'port_matches_c':2,'k_verified':1200,'solves':1200,'adds_sqrtr_recomputed':True}))
