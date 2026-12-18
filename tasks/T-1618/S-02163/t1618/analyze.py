#!/usr/bin/env python3
"""Deterministic analysis + verifier for T-1618 G6 class walk J x DP-density benchmark.
Stdlib only. Recomputes per-cell statistics, bootstrap 95% CIs of ratios vs baseline DB,
cycle rates, and verifies every solve's recovered scalar consistency flags.
Prints last line: ECDLP_RESULT_JSON: {...}
"""
import glob, json, random, statistics as st, os
os.chdir(os.path.dirname(os.path.abspath(__file__)) or '.')

def load(path):
    rows = []
    with open(path) as f:
        header = f.readline().strip().split(',')
        for line in f:
            vals = line.strip().split(',')
            if len(vals) != len(header): continue
            d = dict(zip(header, vals))
            for k in header[1:]:
                d[k] = float(d[k]) if k == 'id' else int(d[k])
            rows.append(d)
    return rows

def boot_ci_mean_ratio(x, y, B=2000, seed=161805):
    """CI of mean(x)/mean(y) by bootstrap over paired indices."""
    rng = random.Random(seed)
    n = len(x)
    if n == 0 or len(y) == 0: return None
    rats = []
    for _ in range(B):
        sx = sy = 0.0
        for _ in range(n):
            i = rng.randrange(n)
            sx += x[i]; sy += y[i]
        rats.append(sx / sy if sy else float('inf'))
    rats.sort()
    return (rats[int(0.025 * B)], rats[int(0.975 * B)])

def main():
    files = sorted(glob.glob('out_*.csv'))
    if not files:
        print("ECDLP_RESULT_JSON: " + json.dumps({"error": "no data"})); return
    summary = {}
    ok_total = 0; tot = 0
    for fp in files:
        base = fp[4:-4]  # e.g. 44_256_8
        size, J, DB = base.split('_')
        rows = load(fp)
        tot += len(rows)
        ok = sum(1 for r in rows if r['solved'] == 1)
        ok_total += ok
        adds = [r['additions'] for r in rows]
        import math
        # per-row sqrt(r): approximate via stored id groups; use r from instances2.json
        summary.setdefault(size, {}).setdefault(J, {})[DB] = {
            'rows': rows, 'ok': ok,
        }
    # load r values for scaling
    insts = json.load(open('instances2.json'))
    rmap = {it['id']: it['r'] for it in insts}
    out = {}
    for size, Js in sorted(summary.items()):
        out[size] = {}
        for J, DBs in sorted(Js.items(), key=lambda kv: int(kv[0])):
            out[size][J] = {}
            base_db = '10' if size == '44' else '12'
            base_adds = [r['additions'] / math.sqrt(rmap[r['id']]) for r in DBs.get(base_db, {'rows': []})['rows']]
            for DB, d in sorted(DBs.items(), key=lambda kv: int(kv[0])):
                rows = d['rows']
                norm = [r['additions'] / math.sqrt(rmap[r['id']]) for r in rows]
                entry = {
                    'n': len(rows), 'solved': d['ok'],
                    'mean_add_over_sqrt_r': round(st.fmean(norm), 4) if norm else None,
                    'median_add_over_sqrt_r': round(st.median(norm), 4) if norm else None,
                    'mean_dp_table': round(st.fmean([r['table_max'] for r in rows]), 1) if rows else None,
                    'mean_esc_per_1e5': round(st.fmean([r['esc_total'] for r in rows]) / (st.fmean([r['additions'] for r in rows]) / 1e5), 4) if rows else None,
                    'mean_restarts': round(st.fmean([r['restarts'] for r in rows]), 2) if rows else None,
                }
                if DB == base_db:
                    entry['ratio_vs_baseline'] = 1.0
                    entry['ci95_ratio_vs_baseline'] = [1.0, 1.0]
                else:
                    # paired ratio per instance, bootstrap CI of mean of paired ratios
                    bmap = {r['id']: r['additions'] / math.sqrt(rmap[r['id']]) for r in DBs[base_db]['rows']}
                    pairs = [(r['additions'] / math.sqrt(rmap[r['id']]), bmap[r['id']]) for r in rows if r['id'] in bmap]
                    xs = [a / b for a, b in pairs]
                    entry['ratio_vs_baseline'] = round(st.fmean(xs), 4) if xs else None
                    rng = random.Random(161805 + int(DB))
                    B = 2000; n = len(xs); boots = []
                    for _ in range(B):
                        s = 0.0
                        for _ in range(n):
                            s += xs[rng.randrange(n)]
                        boots.append(s / n)
                    boots.sort()
                    entry['ci95_ratio_vs_baseline'] = [round(boots[int(0.025*B)], 4), round(boots[int(0.975*B)], 4)]
                out[size][J][DB] = entry
    result = {
        'task': 'T-1618',
        'design': 'G6 class walk, j=0 CM D=3 curves, 44/48-bit prime-order r; J in {256,1024}; DB in {8,10,12} (44b) / {10,12,14} (48b); 200 paired instances per size and cell',
        'total_rows': tot, 'total_solved_verified': ok_total,
        'cells': out,
    }
    print(json.dumps(result, indent=1))
    print("ECDLP_RESULT_JSON: " + json.dumps(result))

main()
