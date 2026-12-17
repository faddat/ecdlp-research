"""T-1061 verifier (pure standard library).
Model: M targets Q_j = n_j P, secrets n uniform in Z_r^M, random-label generic group.  Held elements are forms (a; b_1..b_M)
with value a + b.n; P=(1;0), Q_j=(0;e_j) are held initially, t further elements are chosen by the algorithm (m = M+1+t held).
Two elements collide iff (b_u - b_v).n = a_v - a_u; the posterior after the observed label pattern is uniform on the consistent set.
"Solved" = target j guessed right; E[#solved] is maximised over the final guess.
THEOREM (non-adaptive lists).  With P = C(m,2) and P' <= P the number of pairs with b_u != b_v:
    E[#solved] <= P'/r + (M/r) * sum_{k=0..M} C(P,k) r^(-k).
"""
import itertools, json, math, os
from math import comb

def forms_all(r, M): return list(itertools.product(range(r), repeat=M+1))
def secrets_all(r, M): return list(itertools.product(range(r), repeat=M))
def init_forms(M): return [(1,)+(0,)*M] + [(0,)+tuple(1 if k == j else 0 for k in range(M)) for j in range(M)]

def value_num(r, M, held, secs):
    """numerator of E[#solved] (denominator r^M) for a fixed held list (non-adaptive)."""
    groups = {}
    for n in secs:
        key = tuple((f[0] + sum(f[1+j]*n[j] for j in range(M))) % r for f in held)
        # canonical label pattern
        lab = {}; pat = tuple(lab.setdefault(v, len(lab)) for v in key)
        groups.setdefault(pat, []).append(n)
    tot = 0
    for C in groups.values():
        for j in range(M):
            cnt = {}
            for n in C: cnt[n[j]] = cnt.get(n[j], 0) + 1
            tot += max(cnt.values())
    return tot

def parse_set(s, M):
    out = []
    if not s: return out
    for tok in s.split(')')[:-1]:
        a, b = tok.lstrip('(').split(';'); out.append((int(a),) + tuple(int(x) for x in b.split(',')))
    return out

def exhaustive(r, M, t, secs, pure_only=False):
    init = init_forms(M); cand = [f for f in forms_all(r, M) if f not in init and (not pure_only or sum(1 for x in f[1:] if x) <= 1)]
    best = -1
    for ext in itertools.combinations(cand, t):
        v = value_num(r, M, init + list(ext), secs)
        if v > best: best = v
    return best

def adaptive(r, M, tmax):
    forms = forms_all(r, M); secs = secrets_all(r, M); init = init_forms(M)
    val = lambda f, n: (f[0] + sum(f[1+j]*n[j] for j in range(M))) % r
    def term(C):
        tot = 0
        for j in range(M):
            cnt = {}
            for n in C: cnt[n[j]] = cnt.get(n[j], 0) + 1
            tot += max(cnt.values())
        return tot
    memo = {}
    def V(held, C, t):
        k = (held, C, t)
        if k in memo: return memo[k]
        best = term(C)
        if t:
            for f in forms:
                if f in held: continue
                groups = {}
                for n in C:
                    v = val(f, n); groups.setdefault(tuple(i for i, g in enumerate(held) if val(g, n) == v), []).append(n)
                tot = sum(V(held + (f,), frozenset(g), t-1) for g in groups.values())
                if tot > best: best = tot
        memo[k] = best; return best
    g0 = {}
    for n in secs:
        g0.setdefault(tuple((i, j) for i in range(len(init)) for j in range(i) if val(init[i], n) == val(init[j], n)), []).append(n)
    return [sum(V(tuple(init), frozenset(g), t) for g in g0.values()) for t in range(tmax+1)]

def bound(r, M, m):
    P = comb(m, 2)
    return P / r + (M / r) * sum(comb(P, k) / r**k for k in range(M+1))

def min_m(r, M, theta, cross):
    """smallest m with bound >= theta*M; cross=False: only pairs inside tame u wild_j are counted (independent exposure)."""
    def val(m):
        if cross: P1 = comb(m, 2)
        else:
            f = lambda t: t * (m - t) + (m - t)**2 / (2 * M) - (m - t) / 2          # pairs in tame u wild_j, j=1..M (w=(m-t)/M each)
            ts = (m * (1 - 1/M) + 0.5) / (2 - 1/M)
            P1 = max(f(min(max(x, 0), m)) for x in (math.floor(ts), math.ceil(ts)))
        return P1 / r + (M / r) * sum(comb(comb(m, 2), k) / r**k for k in range(M+1))
    lo, hi = 1, 4 * int(math.isqrt(M * r)) + 10
    while lo < hi:
        mid = (lo + hi) // 2
        if val(mid) >= theta * M: hi = mid
        else: lo = mid + 1
    return lo

def main():
    here = os.path.dirname(os.path.abspath(__file__))
    table = json.load(open(os.path.join(here, 'opt_table.json')))
    ok = True; checks = {}
    # (1) witness values of the C table recomputed; (2) bound on every row
    for row in table:
        r, M, t, mode = row['r'], row['M'], row['t'], row['mode']
        if row['set'] is not None and (r, M) in ((5, 2), (7, 2), (5, 3), (11, 2)) or t == 0:
            secs = secrets_all(r, M); ext = parse_set(row['set'], M) if row['set'] else []
            v = value_num(r, M, init_forms(M) + ext, secs); ok &= (v == row['num'])
        m = M + 1 + t
        ok &= (row['num'] / row['den'] <= bound(r, M, m) + 1e-12)
    checks['witness_values_and_bound_all_rows'] = bool(ok)
    # (3) exhaustive re-computation of the optimum for a subset
    ex = {}
    for (r, M, t) in [(5, 2, 0), (5, 2, 1), (5, 2, 2), (7, 2, 0), (7, 2, 1), (7, 2, 2), (5, 3, 0), (5, 3, 1), (11, 2, 0), (11, 2, 1), (7, 3, 0), (7, 3, 1)]:
        secs = secrets_all(r, M); a = exhaustive(r, M, t, secs); b = exhaustive(r, M, t, secs, pure_only=True) if (r, M, t) != (7, 2, 2) else None
        rec = [x for x in table if (x['r'], x['M'], x['t'], x['mode']) == (r, M, t, 0)][0]['num']
        rec1 = [x for x in table if (x['r'], x['M'], x['t'], x['mode']) == (r, M, t, 1)][0]['num']
        ok &= (a == rec and (b is None or b == rec1)); ex[f'{r},{M},{t}'] = [a, b, r**M]
    checks['exhaustive_nonadaptive_[all,pure_only,denominator]'] = ex
    # (4) adaptive optimum for tiny cases
    ad = {}
    for (r, M, tm) in [(5, 2, 2), (7, 2, 1), (5, 3, 1)]:
        v = adaptive(r, M, tm); ad[f'{r},{M}'] = v
        for t, x in enumerate(v):
            nonad = [y for y in table if (y['r'], y['M'], y['t'], y['mode']) == (r, M, t, 0)][0]['num']
            ok &= (x >= nonad) and (x / r**M <= bound(r, M, M + 1 + t) + 1e-12)
    checks['adaptive_optimum_numerators'] = ad
    # (5) threshold constants m / sqrt(M r) from the bound, large r
    thr = {}
    r = 2**40
    for M in (2, 4, 16):
        for theta in (1.0, 0.77, 0.5):
            thr[f'M={M},theta={theta}'] = [round(min_m(r, M, theta, True) / math.sqrt(M*r), 3), round(min_m(r, M, theta, False) / math.sqrt(M*r), 3)]
    checks['threshold_[cross_allowed,independent_only]_m_over_sqrtMr_at_r=2^40'] = thr
    print(json.dumps(dict(ok=bool(ok), checks=checks), sort_keys=True))
if __name__ == '__main__': main()
