#!/usr/bin/env python3
"""Deterministic stdlib verifier for T-1289: re-runs the full 72-cell offline G6
table experiment, compares raw output exactly, and checks aggregate assertions."""
import json,contextlib,io
ORIG=json.load(open('t1289_raw.json'))
import T1264_prev_verify_t1264 as M
M.certify_curves()
import t1289_run
with contextlib.redirect_stdout(io.StringIO()):
    t1289_run.run()
NEW=json.load(open('t1289_raw.json'))
assert ORIG==NEW, 'deterministic rerun mismatch'
R=NEW['rows']; assert len(R)==72
assert all(r['n']==100 and r['successes']==r['verified_successes'] and 0<=r['successes']<=100 for r in R)
assert sum(r['successes'] for r in R)==722
assert sum(r['verified_successes'] for r in R)==722
S=json.load(open('t1289_summary.json'))
assert S['total_successes']==722 and S['verified_successes']==722
assert S['r22_bound_violations']==0
assert S['max_coverage_pred']<=0.552
print(json.dumps(S,separators=(',',':')))
