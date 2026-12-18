#!/usr/bin/env python3
"""T-1433 verifier: u=x^3 differential-addition conflict fibers on prime-order j=0 curves.

For each certified curve E: y^2 = x^3 + b over F_p with #E = r prime, r >= 1000,
enumerate every admissible unordered pair {iG, jG} (1 <= i < j < r, i+j != 0 mod r),
form the triple (u_i, u_j, u_{i-j}) with u = x^3, and record u_{i+j}.
A triple is conflicting if it occurs with at least two distinct u_{i+j} values.
Checks: conflict count = r-1; every conflicting fiber has exactly 6 lifts split
3+3 between exactly 2 values; fiber sizes are only 3 or 6; size-6 fibers = 10m
with m=(r-1)/6, of which 4m are non-conflicting.
Also verifies the algebraic classification in F_r: with lambda^2+lambda+1=0,
mu6 = {+-lambda^k}; the 20 pairs (nu,rho) in mu6^2 with nu,rho != 1, nu != rho
give 20 distinct ratios s=(1-rho)/(nu-rho), exactly 12 with
(1+nu*s)/(1+s) not in mu6 (conflicting type) and 8 with it in mu6.
Pure stdlib, deterministic.
"""
import json
from collections import Counter, defaultdict

CURVES = [
    (1021, 10, 1069),
    (1033, 5, 1087),
    (1039, 6, 1033),
    (1051, 3, 1093),
    (1063, 3, 1129),
    (2029, 10, 1951),
]

def is_prime(n):
    if n < 2:
        return False
    i = 2
    while i * i <= n:
        if n % i == 0:
            return False
        i += 1 if i == 2 else 2
    return True

def count_points(p, b):
    total = 1  # point at infinity
    for x in range(p):
        v = (x * x * x + b) % p
        if v == 0:
            total += 1
        elif pow(v, (p - 1) // 2, p) == 1:
            total += 2
    return total

def find_point(p, b):
    squares = {}
    for y in range(p):
        squares.setdefault(y * y % p, y)
    for x in range(p):
        v = (x * x * x + b) % p
        if v in squares:
            return (x, squares[v])
    raise AssertionError("no affine point")

def add(P, Q, p):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2 and (y1 + y2) % p == 0:
        return None
    if P == Q:
        lam = 3 * x1 * x1 * pow(2 * y1, -1, p) % p
    else:
        lam = (y2 - y1) * pow(x2 - x1, -1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    return (x3, (lam * (x1 - x3) - y1) % p)

def classification(r):
    # lambda: root of lambda^2+lambda+1=0 in F_r (exists since r = 1 mod 3)
    lam = next(x for x in range(2, r) if (x * x + x + 1) % r == 0)
    mu6 = [1, r - 1, lam, (-lam) % r, lam * lam % r, (-lam * lam) % r]
    assert len(set(mu6)) == 6
    ratios = []
    conflicting_types = 0
    for nu in mu6:
        for rho in mu6:
            if nu == 1 or rho == 1 or nu == rho:
                continue
            s = (1 - rho) * pow(nu - rho, -1, r) % r
            assert s not in (0, 1, r - 1)
            ratio = (1 + nu * s) % r * pow(1 + s, -1, r) % r
            ratios.append(s)
            if ratio not in mu6:
                conflicting_types += 1
    assert len(ratios) == 20 and len(set(ratios)) == 20
    assert conflicting_types == 12
    return {"lambda": lam, "special_ratios": 20,
            "conflicting_types": 12, "nonconflicting_types": 8}

def analyze(p, b, r):
    assert is_prime(p) and is_prime(r) and r >= 1000
    assert count_points(p, b) == r, "point count != r"
    G = find_point(p, b)
    assert (G[1] * G[1] - G[0] ** 3 - b) % p == 0
    xs = [None] * r
    cur = None
    for i in range(r):
        xs[i] = None if cur is None else cur[0]
        cur = add(cur, G, p)
    assert cur is None and all(x is not None for x in xs[1:]), "G order != r"
    u = [None] + [pow(x, 3, p) for x in xs[1:]]
    m = (r - 1) // 6
    assert (r - 1) % 6 == 0 and len(set(u[1:])) == m
    fibers = defaultdict(Counter)
    pairs = 0
    for i in range(1, r):
        ui = u[i]
        for j in range(i + 1, r):
            if i + j == r:
                continue
            pairs += 1
            fibers[(ui, u[j], u[i - j if i > j else i - j + r])][u[(i + j) % r]] += 1
    conflicts = {t: c for t, c in fibers.items() if len(c) > 1}
    size_hist = Counter(sum(c.values()) for c in fibers.values())
    assert set(size_hist) <= {3, 6}, size_hist
    assert len(conflicts) == r - 1, (len(conflicts), r - 1)
    for c in conflicts.values():
        assert sorted(c.values()) == [3, 3] and len(c) == 2
    assert size_hist[6] == 10 * m
    nonconflict6 = size_hist[6] - len(conflicts)
    assert nonconflict6 == 4 * m
    cls = classification(r)
    return {
        "p": p, "b": b, "r": r, "m": m, "generator": list(G),
        "pairs": pairs, "distinct_triples": len(fibers),
        "conflicting_triples": len(conflicts),
        "fiber_size_histogram": {str(k): v for k, v in sorted(size_hist.items())},
        "nonconflicting_size6_fibers": nonconflict6,
        "classification": cls,
    }

def main():
    results = [analyze(p, b, r) for (p, b, r) in CURVES]
    out = {"ok": True, "curves": len(results), "symbolic": symbolic_check(), "results": results}
    print(json.dumps(out))


# --- Symbolic finite check in Q(lambda), lambda^2+lambda+1=0 (appended) ---
from fractions import Fraction as _F
class _E:
    def __init__(s,a,b=0): s.a=_F(a); s.b=_F(b)
    def __add__(s,o): o=o if isinstance(o,_E) else _E(o); return _E(s.a+o.a,s.b+o.b)
    __radd__=__add__
    def __neg__(s): return _E(-s.a,-s.b)
    def __sub__(s,o): return s+(-(o if isinstance(o,_E) else _E(o)))
    def __rsub__(s,o): return _E(o)-s
    def __mul__(s,o):
        o=o if isinstance(o,_E) else _E(o)
        return _E(s.a*o.a-s.b*o.b, s.a*o.b+s.b*o.a-s.b*o.b)
    __rmul__=__mul__
    def inv(s):
        n=s.a*s.a-s.a*s.b+s.b*s.b
        return _E((s.a-s.b)/n,-s.b/n)
    def __truediv__(s,o): return s*(o if isinstance(o,_E) else _E(o)).inv()
    def __eq__(s,o): o=o if isinstance(o,_E) else _E(o); return s.a==o.a and s.b==o.b
    def __hash__(s): return hash((s.a,s.b))
def _norm(e): return e.a*e.a-e.a*e.b+e.b*e.b
def symbolic_check():
    lam=_E(0,1); mu6=[_E(1),_E(-1),lam,-lam,lam*lam,-(lam*lam)]
    rows=[]
    for nu in mu6:
        for rho in mu6:
            if nu==_E(1) or rho==_E(1) or nu==rho: continue
            s=(_E(1)-rho)/(nu-rho)
            ratio=(_E(1)+nu*s)/(_E(1)+s)
            rows.append((nu,rho,s,ratio))
    assert len(rows)==20
    assert len(set(r[2] for r in rows))==20
    assert sum(1 for r in rows if r[3] not in mu6)==12
    assert sum(1 for r in rows if r[3] in mu6)==8
    # norm bounds used to transfer equalities from Q(lambda) to F_r, r>=1000
    assert max(abs(_norm(rows[i][2]-rows[j][2])) for i in range(20) for j in range(i+1,20))<=13
    assert max(abs(_norm(r[3]-mu)) for r in rows for mu in mu6 if _norm(r[3]-mu)!=0)<=4
    assert max(abs(_norm(v)) for r in rows for v in (r[2],r[2]-1,r[2]+1))<=7
    assert all(r[2].a.denominator<=3 and r[2].b.denominator<=3 for r in rows)
    assert all(r[3].a.denominator<=13 and r[3].b.denominator<=13 for r in rows)
    return {"types":20,"conflicting_types":12,"nonconflicting_types":8,
            "max_norm_s_difference":13,"max_norm_ratio_minus_mu6":4}

if __name__ == "__main__":
    main()
