#!/usr/bin/env python3
"""T-1483: exact small-r DP for NAF / fixed-window GLV double-and-add timing leaks.

Canonical representatives are the minimal Eisenstein-norm pairs (a,b) from T-1480:
n = a + b*lambda mod r, tie by max(|a|,|b|), then (a,b).  For each GLV
coordinate we use two standard signed/unsigned recodings:
  * NAF: unique non-adjacent form of |x| (sign carried separately);
  * fixed window w=2,3: base-2^w digits of |x|, most-significant first.
An unblinded two-scalar routine runs one double-and-add for each coordinate.
We record both its nonzero-digit additions and its doublings per coordinate.
The "adds-pair" leak (adds_a, adds_b) is the direct T-1480 popcount analogue;
the "full" leak is (adds_a, doublings_a, adds_b, doublings_b).
"""
import json, math
from collections import Counter
from fractions import Fraction

RS = [7, 13, 19]
NON_GLV = [11, 17]
LAM = {7: 2, 13: 3, 19: 7}
TMAX = 4
WINDOWS = (2, 3)


def best_rep(r, n, lam):
    """Canonical minimal-Eisenstein-norm pair, exactly as T-1480."""
    B = int(math.isqrt(4 * r)) + 4
    best = None
    for a in range(-B, B + 1):
        for b in range(-B, B + 1):
            if (a + b * lam) % r == n:
                key = (a * a - a * b + b * b, max(abs(a), abs(b)), a, b)
                if best is None or key < best:
                    best = key
    assert best is not None
    return best[2], best[3]


def naf_stats(x):
    """Return (nonzero additions, doublings, signed digits length) for |x|."""
    x = abs(x)
    digits = []
    while x:
        if x & 1:
            z = 2 - (x & 3)       # +1 if x==1 mod4, -1 if x==3 mod4
            x -= z
        else:
            z = 0
        digits.append(z)
        x //= 2
    return sum(z != 0 for z in digits), max(0, len(digits) - 1), len(digits)


def window_digits(x, w):
    """Most-significant-first base-2^w digits of |x| (no leading zero digits)."""
    x = abs(x)
    ds = []
    while x:
        ds.append(x & ((1 << w) - 1))
        x >>= w
    return list(reversed(ds))


def window_stats(x, w):
    ds = window_digits(x, w)
    return sum(d != 0 for d in ds), w * len(ds), len(ds)


def tuple_key(t):
    return ','.join(map(str, t))


def hist_json(hist):
    return {tuple_key(k): hist[k] for k in sorted(hist)}


def bucket_key(k):
    return tuple_key(k)


def optimal_tree(bucket, N):
    """Canonical optimal equality-query tree for a sorted bucket and N tests."""
    b = sorted(bucket)
    m = len(b)
    q = min(N, m - 1) if m > 1 else 0
    return {'bucket': b, 'queries': b[:q], 'guess_if_all_no': b[q] if m > q else None}


def leak_hist(reps, stats_fn):
    return Counter((stats_fn(a)[0], stats_fn(b)[0]) for a, b in reps)


def full_hist(reps, stats_fn):
    # (adds_a, doublings_a, adds_b, doublings_b)
    return Counter((stats_fn(a)[0], stats_fn(a)[1], stats_fn(b)[0], stats_fn(b)[1])
                   for a, b in reps)


def solve_counts(hist):
    return [sum(min(m, (T + 1) * (T + 2) // 2 + 1) for m in hist.values())
            for T in range(TMAX + 1)]


def trees_for(hist, buckets_by_key):
    out = {}
    for T in range(TMAX + 1):
        N = (T + 1) * (T + 2) // 2
        out[str(T)] = {bucket_key(k): optimal_tree(buckets_by_key[k], N) for k in hist}
    return out


def fixed_baseline(reps, stats_fn):
    """Always-add padding to a fixed length: one addition per digit position.

    Lmax = max recoding length across both coordinates and all n at this r.
    cost = 2*Lmax additions (one for every digit slot of both coordinate runs),
    which is independent of the secret.  Return exact overhead statistics.
    """
    st = [(stats_fn(a), stats_fn(b)) for a, b in reps]
    Lmax = max(max(sa[2], sb[2]) for sa, sb in st)
    leaky = [sa[0] + sb[0] for sa, sb in st]
    overhead = [2 * Lmax - x for x in leaky]
    dmax = max(max(sa[1], sb[1]) for sa, sb in st)
    dleaky = [sa[1] + sb[1] for sa, sb in st]
    dov = [2 * dmax - x for x in dleaky]
    return {'Lmax': Lmax, 'fixed_additions_total': 2 * Lmax,
            'mean_leaky_additions': str(Fraction(sum(leaky), len(reps))),
            'mean_overhead': str(Fraction(sum(overhead), len(reps))),
            'min_overhead': min(overhead), 'max_overhead': max(overhead),
            'overhead_hist': {str(k): v for k, v in sorted(Counter(overhead).items())},
            'Dmax': dmax, 'fixed_doublings_total': 2 * dmax,
            'mean_leaky_doublings': str(Fraction(sum(dleaky), len(reps))),
            'mean_doubling_overhead': str(Fraction(sum(dov), len(reps)))}


def main():
    methods = {}
    for name, stats_fn in [('naf', naf_stats),
                           ('window2', lambda x: window_stats(x, 2)),
                           ('window3', lambda x: window_stats(x, 3))]:
        rows = {}
        identical_pop = {}
        for r in RS:
            lam = LAM[r]
            reps = [best_rep(r, n, lam) for n in range(r)]
            assert all((a + b * lam) % r == n for n, (a, b) in enumerate(reps))
            ha = leak_hist(reps, stats_fn)
            hf = full_hist(reps, stats_fn)
            hpop = leak_hist(reps, lambda x: (abs(x).bit_count(), 0))
            Ua = solve_counts(ha); Uf = solve_counts(hf)
            ba = {k: [n for n in range(r) if (stats_fn(reps[n][0])[0], stats_fn(reps[n][1])[0]) == k] for k in ha}
            bf = {k: [n for n in range(r) if (stats_fn(reps[n][0])[0], stats_fn(reps[n][0])[1],
                                                 stats_fn(reps[n][1])[0], stats_fn(reps[n][1])[1]) == k] for k in hf}
            rows[str(r)] = {
                'lambda': lam, 'reps': [[a, b] for a, b in reps],
                'hist_adds': hist_json(ha), 'hist_full': hist_json(hf),
                'U_adds': Ua, 'U_full': Uf,
                'prob_adds': [str(Fraction(x, r)) for x in Ua],
                'prob_full': [str(Fraction(x, r)) for x in Uf],
                'trees_adds': trees_for(ha, ba), 'trees_full': trees_for(hf, bf),
                'fixed_cost': fixed_baseline(reps, stats_fn),
            }
            identical_pop[str(r)] = (ha == hpop)
        methods[name] = {'definition': name, 'rows': rows,
                         'adds_hist_equals_T1480_popcount': identical_pop}
    out = {'rs_glv': RS, 'rs_nonglv': NON_GLV, 'Tmax': TMAX,
           'leak_semantics': {'N': 'N=(T+1)(T+2)/2', 'solved_per_bucket': 'min(m,N+1)',
                              'adds_leak': '(nonzero additions a, nonzero additions b)',
                              'full_leak': '(adds_a, doublings_a, adds_b, doublings_b)'},
           'methods': methods,
           'non_glv': {str(r): 'r=2 mod3: no nontrivial cube root; GLV undefined (T-1480 scalar control only)' for r in NON_GLV},
           'no_leak': {str(r): [str(Fraction(min(r, (T + 1) * (T + 2) // 2 + 1), r))
                                for T in range(TMAX + 1)] for r in RS}}
    json.dump(out, open('T1483_results.json', 'w'), separators=(',', ':'))
    for name in methods:
        print(name, {r: methods[name]['rows'][str(r)]['U_adds'] for r in RS},
              {r: methods[name]['rows'][str(r)]['U_full'] for r in RS})


if __name__ == '__main__':
    main()
