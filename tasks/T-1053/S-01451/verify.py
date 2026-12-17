"""T-1053 verifier: exact optima of the algebraic-group-model (AGM) counting game for r in {5,7,11,13}.
Pure standard library.  Prints one JSON line.  Expected: see REPORT.md.

Model.  Secret n uniform in Z_r, Q = [n]P.  Every group element the algorithm ever holds carries a
representation (a,b) in Z_r^2 meaning aP + bQ, i.e. the form a + b*n.  P=(1,0), Q=(0,1) are known at the start.
Encoding: a uniformly random injection of Z_r into labels, so the only information the algorithm receives about n is
which of its elements have equal labels.  Two elements (a,b),(c,d) have equal labels iff (a-c)+(b-d)n = 0 (mod r).
A new element may be ANY integer combination of the elements already held (AGM operation), which with P,Q held is any
point of Z_r^2; the plain generic (GGM) operation is u+v or u-v for held u,v.
"""
import itertools, json, sys
from functools import lru_cache
from math import comb

def slope_bit(r, f, g):
    db = (f[1]-g[1]) % r
    if db == 0: return 0                      # parallel forms: never collide (or identical)
    return 1 << (((g[0]-f[0]) * pow(db, -1, r)) % r)

def collide_mask(r, pts):
    m = 0
    for i in range(len(pts)):
        for j in range(i):
            m |= slope_bit(r, pts[i], pts[j])
    return m

def popc(x): return bin(x).count('1')

INIT = [(1, 0), (0, 1)]

def nonadaptive_agm(r, kmax=8):
    """max over k extra elements (any form) of #{n : some pair of held elements collides}; stops at saturation."""
    cand = [(a, b) for a in range(r) for b in range(r) if (a, b) not in INIT]
    out = []
    for k in range(kmax+1):
        best, wit = -1, None
        def dfs(start, chosen, mask, need):
            nonlocal best, wit
            if need == 0:
                c = popc(mask)
                if c > best: best, wit = c, tuple(chosen)
                return best >= r-1
            for idx in range(start, len(cand)-need+1):
                p = cand[idx]; m = mask
                for q in INIT + chosen: m |= slope_bit(r, p, q)
                chosen.append(p)
                done = dfs(idx+1, chosen, m, need-1)
                chosen.pop()
                if done: return True
            return False
        dfs(0, [], collide_mask(r, INIT), k)
        saturated = best >= r-1
        out.append(dict(k=k, m=k+2, S=best, succ_num=min(r, best+1), saturated=saturated, witness=wit))
        if saturated: break
    return out

def ggm_chain(r, kmax):
    """add/sub chains: new element = u+v or u-v for held u,v (u=v allowed => doubling); exhaustive, k ops."""
    res = []
    for k in range(kmax+1):
        best = -1
        def rec(held, left):
            nonlocal best
            if left == 0:
                c = popc(collide_mask(r, held)); best = max(best, c); return
            seen = set()
            for i in range(len(held)):
                for j in range(i, len(held)):
                    for s in (1, -1):
                        u, v = held[i], held[j]
                        w = ((u[0]+s*v[0]) % r, (u[1]+s*v[1]) % r)
                        if w in held or w in seen: continue
                        seen.add(w); rec(held+[w], left-1)
            if not seen: rec(held, 0) if left else None
        rec(list(INIT), k)
        res.append(dict(k=k, m=k+2, S=best, succ_num=min(r, best+1)))
        if best >= r-1: break
    return res

def adaptive_agm(r, tmax):
    """exact optimum over adaptive algorithms in the random-label game; value = expected number of solved secrets."""
    allpts = [(a, b) for a in range(r) for b in range(r)]
    @lru_cache(maxsize=None)
    def V(forms, C, t):
        if not C: return 0
        if t == 0: return 1                      # one guess per posterior class
        best = 1
        seen_parts = set()
        for f in allpts:
            if f in forms: continue
            groups = {}
            for n in C:
                val = (f[0]+f[1]*n) % r
                key = tuple(i for i, g in enumerate(forms) if (g[0]+g[1]*n) % r == val)   # which held elements it equals
                groups.setdefault(key, []).append(n)
            part = frozenset(frozenset(g) for g in groups.values())
            if len(part) == 1 and len(next(iter(groups))) == 0 and False: continue
            if part in seen_parts and False: continue
            tot = sum(V(forms+(f,), frozenset(g), t-1) for g in groups.values())
            if tot > best: best = tot
        return best
    g0 = {}
    for n in range(r): g0.setdefault((INIT[0][0]+INIT[0][1]*n) % r == (INIT[1][0]+INIT[1][1]*n) % r, []).append(n)
    return [sum(V(tuple(INIT), frozenset(g), t) for g in g0.values()) for t in range(tmax+1)]

def isprime(n):
    if n < 2: return False
    i = 2
    while i*i <= n:
        if n % i == 0: return False
        i += 1
    return True

def sidon_check(rs):
    """Erdos-Turan Sidon set X={2p*i+(i*i mod p)}, i<p, p prime with 4p^2 <= r.  Elements x^2 P + x Q (x in X) collide
    pairwise exactly at n = -(x+y); all C(p,2) values are distinct, so success >= C(p,2)/r with p ~ sqrt(r)/2 elements."""
    res = []
    for r in rs:
        assert isprime(r)
        p = int(r**0.5)//2
        while not isprime(p) or 4*p*p > r: p -= 1
        X = [2*p*i + (i*i) % p for i in range(p)]
        assert len({x+y for i, x in enumerate(X) for y in X[:i]}) == comb(p, 2)      # integer sums distinct (and < r)
        roots = {(-(x+y)) % r for i, x in enumerate(X) for y in X[:i]}
        for x in X[:5]:                       # spot check collision algebra: x^2 + x n == y^2 + y n  <=> n = -(x+y)
            for y in X[:5]:
                if x != y:
                    n = (-(x+y)) % r; assert (x*x + x*n - y*y - y*n) % r == 0
        assert len(roots) == comb(p, 2)
        res.append((r, p, comb(p, 2), round(comb(p, 2)/r, 4)))
    return res

def main():
    out = {"ok": True}
    tab = {}
    for r in (5, 7, 11, 13):
        na = nonadaptive_agm(r)
        for row in na:
            m = row['m']
            row['generic_bound_num'] = min(r, comb(m, 2)+1)       # (C(m,2)+1)/r with m = elements held
            assert row['succ_num'] <= row['generic_bound_num'], (r, row)
            # witness check recomputed independently
            if row['witness'] is not None:
                pts = INIT + list(row['witness'])
                assert popc(collide_mask(r, pts)) == row['S']
        ch = ggm_chain(r, 4 if r <= 7 else 3)
        for a in ch:
            n = [x for x in na if x['k'] == a['k']]
            if n: assert a['succ_num'] <= n[0]['succ_num']
        tab[r] = dict(nonadaptive=[(x['m'], x['S'], x['succ_num'], x['generic_bound_num'], x['saturated']) for x in na],
                      ggm_add_chain=[(x['m'], x['S'], x['succ_num']) for x in ch])
    out['table'] = tab
    ad = {}
    for r, tm in ((5, 3), (7, 3)):
        v = adaptive_agm(r, tm)
        na = nonadaptive_agm(r)
        for t, val in enumerate(v):
            row = [x for x in na if x['k'] == t]
            if row: assert val == row[0]['succ_num'], (r, t, val, row[0])
        ad[r] = v
    out['adaptive_equals_nonadaptive'] = ad
    out['tight_everywhere'] = all(x[2] == x[3] for r in tab for x in tab[r]['nonadaptive'])
    assert out['tight_everywhere']
    out['sidon_construction'] = sidon_check([101, 1009, 10007, 100003, 1000003])
    print(json.dumps(out, sort_keys=True))
if __name__ == '__main__': main()
