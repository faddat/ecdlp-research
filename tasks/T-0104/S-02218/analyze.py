#!/usr/bin/env python3
"""Analysis + full k verification for T-1660 (fresh script, stdlib only)."""
import json, sys, random

def load(prefix, dbs, curves):
    data = {}  # (db, escape) -> list of records
    for db in dbs:
        for esc, tag in ((0, 'det'), (1, 'rand')):
            recs = []
            for line in open(f'{outp}{prefix}_{tag}_{db}.txt'):
                recs.append(json.loads(line))
            data[(db, esc)] = recs
    return data

def verify_all(data, curves_json_path):
    cs = json.loads(open(curves_json_path).read())
    if isinstance(cs, str): cs = json.loads(cs)
    M = (1 << 64) - 1
    def mix64(x):
        x = (x + 0x9E3779B97F4A7C15) & M
        x = ((x ^ (x >> 30)) * 0xBF58476D1CE4E5B9) & M
        x = ((x ^ (x >> 27)) * 0x94D049BB133111EB) & M
        return x ^ (x >> 31)
    cache = {}
    def add(A, B):
        if A is None: return B
        if B is None: return A
        x1, y1 = A; x2, y2 = B
        if x1 == x2 and (y1 + y2) % p == 0: return None
        l = ((y2 - y1) * pow(x2 - x1, -1, p) if A != B else 3 * x1 * x1 * pow(2 * y1, -1, p)) % p
        x = (l * l - x1 - x2) % p
        return (x, (l * (x1 - x) - y1) % p)
    def mul(k, Pt):
        R = None
        while k:
            if k & 1: R = add(R, Pt)
            Pt = add(Pt, Pt); k >>= 1
        return R
    nbad = ntot = 0
    for (db, esc), recs in data.items():
        for d in recs:
            if not d['solved']: continue
            ntot += 1
            key = d['curve']
            if key not in cache:
                c = cs[d['curve']]
                cache[key] = (c['p'], tuple(c['P']), c['r'])
            p, P, r = cache[key]
            iseed = mix64(20261219 ^ mix64(d['curve'] * 7919 + d['target'] + 13))
            n = (iseed % (r - 2)) + 1
            Q = mul(n, P)
            if mul(d['k'], P) != Q:
                nbad += 1
    return ntot, nbad

def mean(v): return sum(v) / len(v)
def per_curve_stats(recs):
    """mean additions/sqrt(r) per curve cluster"""
    by = {}
    for d in recs:
        if not d['solved']: continue
        by.setdefault(d['curve'], []).append(d['add'] / d['sqrtr'])
    return {k: mean(v) for k, v in by.items()}, len(by)

def boot_ci(vals, rng, reps=2000):
    """cluster bootstrap 95% percentile CI of the mean"""
    n = len(vals)
    stats = []
    for _ in range(reps):
        s = [vals[rng.randrange(n)] for _ in range(n)]
        stats.append(mean(s))
    stats.sort()
    return stats[int(0.025 * reps)], stats[int(0.975 * reps)]

def boot_ratio(va, vb, rng, reps=2000):
    """bootstrap CI of mean(va)/mean(vb), paired by cluster index"""
    n = len(va)
    rs = []
    for _ in range(reps):
        idx = [rng.randrange(n) for _ in range(n)]
        ma = mean([va[i] for i in idx]); mb = mean([vb[i] for i in idx])
        rs.append(ma / mb)
    rs.sort()
    return rs[int(0.025 * reps)], rs[int(0.975 * reps)]

if __name__ == '__main__':
    outp = sys.argv[1] if len(sys.argv) > 1 else ''
    import json as _j
    cfg = _j.load(open('cfg.json'))
    rng = random.Random(777)
    result = {}
    for size, dbs in cfg.items():
        curves_file = f'curves{size}.json'
        data = load(f'out{size}', dbs, None)
        ntot, nbad = verify_all(data, f'curves{size}.json')
        res = {'k_verified': ntot, 'k_bad': nbad, 'db': {}}
        for db in dbs:
            rd = data[(db, 0)]; rr = data[(db, 1)]
            cd, _ = per_curve_stats(rd); cr, _ = per_curve_stats(rr)
            clusters = sorted(set(cd) & set(cr))
            va = [cd[c] for c in clusters]; vb = [cr[c] for c in clusters]
            lo, hi = boot_ratio(va, vb, rng)
            lod, hid = boot_ci(va, rng); lor, hir = boot_ci(vb, rng)
            res['db'][db] = {
                'n_det': len(rd), 'n_rand': len(rr),
                'censored_det': sum(1 for d in rd if d['censored']),
                'censored_rand': sum(1 for d in rr if d['censored']),
                'add_sr_det': round(mean(va), 4), 'ci_det': [round(lod, 4), round(hid, 4)],
                'add_sr_rand': round(mean(vb), 4), 'ci_rand': [round(lor, 4), round(hir, 4)],
                'ratio_det_rand': round(mean(va) / mean(vb), 4), 'ratio_ci': [round(lo, 4), round(hi, 4)],
                'dp_per_solve_det': round(mean([d['dp'] for d in rd if d['solved']]), 1),
                'cap_restarts_det': sum(d['cap'] for d in rd),
                'lag2_rate_det': round(sum(d['lag2'] for d in rd) / sum(d['add'] for d in rd), 5),
                'lag3_rate_det': round(sum(d['lag3'] for d in rd) / sum(d['add'] for d in rd), 5),
                'lag4_rate_det': round(sum(d['lag4'] for d in rd) / sum(d['add'] for d in rd), 5),
                'lag2_rate_rand': round(sum(d['lag2'] for d in rr) / sum(d['add'] for d in rr), 5),
                'lag4_rate_rand': round(sum(d['lag4'] for d in rr) / sum(d['add'] for d in rr), 5),
            }
        result[f'{size}'] = res
    print('RESULT ' + json.dumps(result))
