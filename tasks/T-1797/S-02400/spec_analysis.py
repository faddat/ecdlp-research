#!/usr/bin/env python3
"""g07 analysis for T-1797: c_k from nwspec runs, cluster bootstrap over curves,
odd-lag counts, finite-J drift. Also packs data + prints reproduce JSON."""
import json, math, random, sys
from collections import defaultdict

HERE = '/Users/faddat/ecdlp-g07'
CUR = json.load(open(HERE + '/spec_curves.json'))
N5 = 248  # exact enumeration (enum_n5.py, validated against 1,1,4,27)
C_PRED = {k: 1 for k in (1, 3)}
C_PRED[2] = 0.5
C_PRED[4] = 27 / 8
C_PRED[5] = N5 / 16

def load(path):
    rows = []
    for l in open(path):
        t = l.split()
        if len(t) < 20: continue
        J = int(t[0]); curve = int(t[1])
        adds = int(t[2])
        ev = [int(x) for x in t[3:12]]       # lag2..lag10
        el = [int(x) for x in t[12:21]]      # eligible lag2..lag10
        rows.append((J, curve, adds, ev, el))
    return rows

def cboot(vals_by_curve, B=4000):
    """vals_by_curve: list of (events, steps) per curve; statistic = ratio of sums."""
    rng = random.Random(20261219)
    m = len(vals_by_curve)
    pt = sum(e for e, s in vals_by_curve) / sum(s for e, s in vals_by_curve)
    boots = []
    for _ in range(B):
        se = ss = 0
        for _i in range(m):
            e, s = vals_by_curve[rng.randrange(m)]
            se += e; ss += s
        boots.append(se / ss)
    boots.sort()
    return pt, boots[int(0.025 * B)], boots[int(0.975 * B)]

def main():
    rows = load(HERE + '/spec_J32.tsv') + load(HERE + '/spec_J64.tsv')
    by = defaultdict(list)   # (J, lag) -> per-curve (ev, el)
    odd_total = 0
    for J, curve, adds, ev, el in rows:
        for i in range(9):
            lag = i + 2
            key = (J, lag)
            if len(by[key]) <= curve: by[key].extend([None] * (curve + 1 - len(by[key])))
            if by[key][curve] is None: by[key][curve] = [0, 0]
            by[key][curve][0] += ev[i]; by[key][curve][1] += el[i]
        for i in (1, 3, 5, 7):   # odd lags 3,5,7,9
            odd_total += ev[i]
    out = {}
    for J in (32, 64):
        for k in range(1, 6):
            lag = 2 * k
            vals = [(v[0], v[1]) for v in by[(J, lag)] if v is not None and v[1] > 0]
            if not vals:
                continue
            pt, lo, hi = cboot(vals)
            ck = pt * 2 * J ** k
            w = hi * 2 * J ** k - lo * 2 * J ** k
            out['J%d_c%d' % (J, k)] = dict(events=sum(e for e, s in vals),
                steps=sum(s for e, s in vals), c_k=round(ck, 4),
                ci=[round(lo * 2 * J ** k, 4), round(hi * 2 * J ** k, 4)],
                width=round(w, 4), pred=C_PRED[k])
    out['odd_lag_events_total'] = odd_total
    out['N5_enumerated'] = N5
    out['c5_pred'] = N5 / 16
    if 'J32_c5' in out and 'J64_c5' in out:
        out['c5_finite_J_drift'] = round(out['J32_c5']['c_k'] - out['J64_c5']['c_k'], 4)
    print(json.dumps(out, sort_keys=True))

if __name__ == '__main__':
    main()
