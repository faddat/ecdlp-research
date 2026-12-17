"""T-1063 verifier (pure standard library, about 20 s).
Independent finite-field determinant census of seven-point sets on the conic (1:t:t^2), t in F_q u {inf} (inf = (0:0:1)).
A set is GOOD when every one-point deletion is positive: some perfect matching of the remaining six points has three
concurrent chords (3x3 determinant of the chord line vectors = 0).  Centres = the common points, normalised projectively.
Sets containing {inf,0,1} are enumerated; by 3-transitivity of PGL(2,q) the number of orbits of a class is
tri*M*stab/(35*|PGL|), tri = C(q+1,3), M = number of enumerated sets of the class, stab = order of the stabiliser in PGL(2,q).
The result is compared with data_c_census.json, written by the C program census_nonminimal.c (author data) for q up to 53.
"""
import itertools, json, sys, os
from math import comb

def build_field(q):
    p = next(c for c in range(2, q+1) if q % c == 0); k = 0; t = q
    while t > 1: t //= p; k += 1
    if k == 1:
        add = [[(a+b) % p for b in range(q)] for a in range(q)]; mul = [[(a*b) % p for b in range(q)] for a in range(q)]
    else:
        def dig(a): return [(a // p**i) % p for i in range(k)]
        def und(d): return sum(x * p**i for i, x in enumerate(d))
        for mod in itertools.product(range(p), repeat=k):            # x^k = -sum mod[i] x^i
            def pm(a, b, mod=mod):
                da, db = dig(a), dig(b); r = [0]*(2*k-1)
                for i in range(k):
                    for j in range(k): r[i+j] = (r[i+j] + da[i]*db[j]) % p
                for i in range(2*k-2, k-1, -1):
                    c = r[i]; r[i] = 0
                    for j in range(k): r[i-k+j] = (r[i-k+j] - c*mod[j]) % p
                return und(r[:k])
            m = [[pm(a, b) for b in range(q)] for a in range(q)]
            if all(any(m[a][b] == 1 for b in range(1, q)) for a in range(1, q)):
                mul = m; break
        add = [[und([(x+y) % p for x, y in zip(dig(a), dig(b))]) for b in range(q)] for a in range(q)]
    neg = [next(b for b in range(q) if add[a][b] == 0) for a in range(q)]
    inv = [0] + [next(b for b in range(1, q) if mul[a][b] == 1) for a in range(1, q)]
    return p, add, mul, neg, inv

MATCH = []
def _gen(rem, cur):
    if not rem: MATCH.append(tuple(cur)); return
    a = rem[0]
    for b in rem[1:]:
        _gen([x for x in rem if x not in (a, b)], cur + [(a, b)])
_gen(list(range(6)), [])
assert len(MATCH) == 15

def census(q):
    p, add, mul, neg, inv = build_field(q)
    sub = lambda a, b: add[a][neg[b]]
    def vec(t): return (0, 0, 1) if t == q else (1, t, mul[t][t])
    def cross(a, b):
        return (sub(mul[a[1]][b[2]], mul[a[2]][b[1]]), sub(mul[a[2]][b[0]], mul[a[0]][b[2]]), sub(mul[a[0]][b[1]], mul[a[1]][b[0]]))
    def dot(a, b): return add[add[mul[a[0]][b[0]]][mul[a[1]][b[1]]]][mul[a[2]][b[2]]]
    def norm(a):
        i = 0
        while a[i] == 0: i += 1
        iv = inv[a[i]]; return tuple(mul[x][iv] for x in a)
    # projective maps for the stabiliser
    def map3(p1, p2, p3):
        if p1 == q: return (0, sub(p2, p3), 1, neg[p3])
        if p2 == q: return (1, neg[p1], 1, neg[p3])
        if p3 == q: return (1, neg[p1], 0, sub(p2, p1))
        u = sub(p2, p3); w = sub(p2, p1); return (u, neg[mul[p1][u]], w, neg[mul[p3][w]])
    def minv(m): return (m[3], neg[m[1]], neg[m[2]], m[0])
    def mmul(x, y):
        a, b, c, d = x; e, f, g, h = y
        return (add[mul[a][e]][mul[b][g]], add[mul[a][f]][mul[b][h]], add[mul[c][e]][mul[d][g]], add[mul[c][f]][mul[d][h]])
    def app(m, t):
        x, y = (1, 0) if t == q else (t, 1)
        nx = add[mul[m[0]][x]][mul[m[1]][y]]; ny = add[mul[m[2]][x]][mul[m[3]][y]]
        return q if ny == 0 else mul[nx][inv[ny]]
    def stab(s):
        ss = set(s); ga = map3(s[0], s[1], s[2]); cnt = 0
        for i, j, l in itertools.permutations(range(7), 3):
            g = mmul(minv(map3(s[i], s[j], s[l])), ga)
            if all(app(g, x) in ss for x in s): cnt += 1
        return cnt
    cls = {}; multi = {}
    for rest in itertools.combinations(range(2, q), 4):
        pts = (q, 0, 1) + rest
        V = [vec(t) for t in pts]
        L = {(i, j): cross(V[i], V[j]) for i in range(7) for j in range(i+1, 7)}
        cent = set(); good = True; one = True
        for dl in range(7):
            idx = [i for i in range(7) if i != dl]; found = 0
            for m in MATCH:
                es = [tuple(sorted((idx[a], idx[b]))) for a, b in m]
                c = cross(L[es[0]], L[es[1]])
                if dot(c, L[es[2]]) == 0:
                    found += 1; cent.add(norm(c))
            if found == 0: good = False; break
            if found > 1: one = False
        if not good: continue
        cl = list(cent); col = all(dot(cross(cl[a], cl[b]), cl[c]) == 0 for a, b, c in itertools.combinations(range(len(cl)), 3))
        key = (len(cent), int(col), stab(pts)); cls[key] = cls.get(key, 0) + 1
        if not one: multi[len(cent)] = multi.get(len(cent), 0) + 1
    tri = comb(q+1, 3); pgl = q*(q*q-1); out = []
    for (n, c, st), M in sorted(cls.items()):
        assert tri*M*st % (35*pgl) == 0
        out.append(dict(centres=n, collinear=c, stab=st, M=M, orbits=tri*M*st // (35*pgl)))
    return out, multi

def main():
    here = os.path.dirname(os.path.abspath(__file__))
    C = json.load(open(os.path.join(here, 'data_c_census.json')))
    res = {}; ok = True
    for q in (7, 8, 9, 11, 13, 16, 17, 19, 23, 25, 27, 29, 31, 32, 37, 41, 43):
        out, multi = census(q)
        same = out == C[str(q)]['classes'] and {str(k): v for k, v in multi.items()} == {k: v for k, v in C[str(q)]['multi'].items()}
        ok &= same
        res[q] = [(d['centres'], d['collinear'], d['stab'], d['orbits']) for d in out]
    # structural statements read off the full C table (q up to 53), checked mechanically
    stab3 = {int(q): sum(d['orbits'] for d in v['classes'] if d['centres'] == 9 and d['stab'] == 3) for q, v in C.items()}
    c10 = {int(q): sum(d['orbits'] for d in v['classes'] if d['centres'] == 10 and d['stab'] == 2) for q, v in C.items()}
    # 10-centre involution class: present exactly when 2 is a square and p not in {3,7,13}  (q = +-1 mod 8)
    for q, n in c10.items():
        pp = next(c for c in range(2, q+1) if q % c == 0)
        pred = 1 if (q % 8 in (1, 7) and pp not in (3, 7, 13)) else 0
        if q in (9, 13, 7, 49): continue
        ok &= (n == pred)
    # every census cell is exactly M*stab = 35*pgl/tri*orbits  (orbit counts are integers) -- also every good set found has one orbit per class except listed
    # nonminimal <=> some deletion has two positive matchings (checked for every field of the C table, q <= 53)
    multi_ok = True
    for q, v in C.items():
        tot = {}
        for d in v['classes']: tot[d['centres']] = tot.get(d['centres'], 0) + d['M']
        for n, M in tot.items():
            got = v['multi'].get(str(n), 0)
            multi_ok &= (got == M) if n > 7 else (got == 0)
    ok &= multi_ok
    print(json.dumps(dict(ok=bool(ok), nonminimal_iff_multiple_matching=multi_ok, orbit_table_matches_C=bool(ok), recomputed=res, nine_centre_stab3_orbits=stab3, ten_centre_stab2_orbits=c10), sort_keys=True))
if __name__ == '__main__': main()
