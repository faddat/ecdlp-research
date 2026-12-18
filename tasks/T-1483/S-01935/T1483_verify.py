#!/usr/bin/env python3
"""T-1483 deterministic verifier (<1 s, stdlib only)."""
import json, math
from collections import Counter
from fractions import Fraction
import T1483_glv_window_dp as M

D = json.load(open('T1483_results.json'))
assert D['rs_glv'] == [7, 13, 19] and D['rs_nonglv'] == [11, 17] and D['Tmax'] == 4


def naf_stats(x):
    x = abs(x); ds = []
    while x:
        if x & 1:
            z = 2 - (x & 3); x -= z
        else:
            z = 0
        ds.append(z); x //= 2
    return sum(z != 0 for z in ds), max(0, len(ds) - 1), len(ds)


def wstats(x, w):
    x = abs(x); ds = []
    while x:
        ds.append(x & ((1 << w) - 1)); x >>= w
    return sum(d != 0 for d in ds), w * len(ds), len(ds)


def recalc(r, fn):
    lam = M.LAM[r]
    reps = [M.best_rep(r, n, lam) for n in range(r)]
    assert all((a + b * lam) % r == n for n, (a, b) in enumerate(reps))
    assert [list(p) for p in reps] == D['methods']['naf']['rows'][str(r)]['reps']
    ha = Counter((fn(a)[0], fn(b)[0]) for a, b in reps)
    hf = Counter((fn(a)[0], fn(a)[1], fn(b)[0], fn(b)[1]) for a, b in reps)
    hpop = Counter((abs(a).bit_count(), abs(b).bit_count()) for a, b in reps)
    return reps, ha, hf, hpop


for name, fn in [('naf', naf_stats), ('window2', lambda x: wstats(x, 2)),
                 ('window3', lambda x: wstats(x, 3))]:
    for r in (7, 13, 19):
        reps, ha, hf, hpop = recalc(r, fn)
        row = D['methods'][name]['rows'][str(r)]
        h = lambda H: {','.join(map(str, k)): v for k, v in H.items()}
        assert row['hist_adds'] == h(ha) and row['hist_full'] == h(hf)
        assert D['methods'][name]['adds_hist_equals_T1480_popcount'][str(r)] == (ha == hpop)
        # adds-pair recoding does not refine the T-1480 popcount leak at these r
        assert ha == hpop
        for key, tex in [('U_adds', 'trees_adds'), ('U_full', 'trees_full')]:
            U = row[key]
            for T in range(5):
                N = (T + 1) * (T + 2) // 2
                hh = ha if key == 'U_adds' else hf
                exp_groups = {}
                for n in range(r):
                    if key == 'U_adds':
                        kk = (fn(reps[n][0])[0], fn(reps[n][1])[0])
                    else:
                        kk = (fn(reps[n][0])[0], fn(reps[n][0])[1], fn(reps[n][1])[0], fn(reps[n][1])[1])
                    exp_groups.setdefault(','.join(map(str, kk)), []).append(n)
                assert U[T] == sum(min(m, N + 1) for m in hh.values())
                assert row['prob_' + ('adds' if key == 'U_adds' else 'full')][T] == str(Fraction(U[T], r))
                trees = row[tex][str(T)]
                assert set(trees) == set(exp_groups)
                for bk, tr in trees.items():
                    assert tr['bucket'] == sorted(exp_groups[bk])
                seen = []
                for bk, tr in trees.items():
                    k = tuple(map(int, bk.split(',')))
                    assert tr['bucket'] == sorted(tr['bucket'])
                    assert Counter(tuple(sorted(t['bucket'])) for t in trees.values()).get(tuple(sorted(tr['bucket'])),0)>=1
                    m = len(tr['bucket']); q = min(N, m - 1) if m > 1 else 0
                    assert tr['queries'] == tr['bucket'][:q]
                    assert tr['guess_if_all_no'] == (tr['bucket'][q] if m > q else None)
                    assert q + 1 == min(m, N + 1)
                    seen += tr['bucket']
                assert sorted(seen) == list(range(r))
        fc = row['fixed_cost']
        st = [(fn(a), fn(b)) for a, b in reps]
        Lmax = max(max(sa[2], sb[2]) for sa, sb in st)
        leaky = [sa[0] + sb[0] for sa, sb in st]
        ov = [2 * Lmax - x for x in leaky]
        assert fc['Lmax'] == Lmax and fc['fixed_additions_total'] == 2 * Lmax
        assert fc['mean_leaky_additions'] == str(Fraction(sum(leaky), r))
        assert fc['mean_overhead'] == str(Fraction(sum(ov), r))
        assert fc['min_overhead'] == min(ov) and fc['max_overhead'] == max(ov)
        # no-leak comparison
        for T in range(5):
            assert D['no_leak'][str(r)][T] == str(Fraction(min(r, (T + 1) * (T + 2) // 2 + 1), r))

assert D['non_glv'] == {str(r): 'r=2 mod3: no nontrivial cube root; GLV undefined (T-1480 scalar control only)' for r in (11, 17)}
print(json.dumps({'ok': True, 'rs': 3, 'methods': len(D['methods']), 'cells': len(D['methods']) * 3}))
