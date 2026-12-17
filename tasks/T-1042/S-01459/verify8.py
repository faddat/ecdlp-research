import itertools, json, math, sys
import itertools, sys, json, time
def matchings(items):
    if not items: yield []; return
    a = items[0]
    for i in range(1, len(items)):
        b = items[i]; rest = items[1:i] + items[i+1:]
        for m in matchings(rest): yield [(a, b)] + m
M6 = list(matchings(list(range(6))))
assert len(M6) == 15
def census(p):
    INF = p
    def row(u, v):
        if u == INF: u, v = v, u
        if v == INF: return (u % p, (-1) % p, 0)
        return (u * v % p, (-(u + v)) % p, 1)
    R = {}
    for u in range(p + 1):
        for v in range(u + 1, p + 1): R[(u, v)] = row(u, v)
    def cross(a, b):
        c = ((a[1]*b[2]-a[2]*b[1]) % p, (a[2]*b[0]-a[0]*b[2]) % p, (a[0]*b[1]-a[1]*b[0]) % p)
        for x in c:
            if x: inv = pow(x, -1, p); return tuple(y * inv % p for y in c)
        return None
    def det(a, b, c):
        return (a[0]*(b[1]*c[2]-b[2]*c[1]) - a[1]*(b[0]*c[2]-b[2]*c[0]) + a[2]*(b[0]*c[1]-b[1]*c[0])) % p
    found = []
    for S in itertools.combinations(range(p + 1), 7):
        centers = set(); ok = True; per = []
        for d in range(7):
            P6 = S[:d] + S[d+1:]; cs = set()
            for m in M6:
                r = [R[(P6[i], P6[j])] if P6[i] < P6[j] else R[(P6[j], P6[i])] for i, j in m]
                if det(*r) == 0:
                    c = cross(r[0], r[1])
                    if c is not None: cs.add(c)
            if not cs: ok = False; break
            per.append(len(cs)); centers |= cs
        if ok and len(centers) == 7: found.append((S, tuple(sorted(centers)), tuple(per)))
    return found
def act(S, g, p):
    a, b, c, d = g
    out = []
    for t in S:
        if t == p: num, den = a, c
        else: num, den = (a * t + b) % p, (c * t + d) % p
        out.append(p if den == 0 else num * pow(den, -1, p) % p)
    return tuple(sorted(out))
def orbits(sets, p):
    sset = set(sets); gens = [(1, 1, 0, 1), (2 % p if p > 2 else 1, 0, 0, 1), (0, p - 1, 1, 0)]
    # primitive root for scaling
    for g0 in range(2, p):
        if len({pow(g0, k, p) for k in range(p - 1)}) == p - 1: gens[1] = (g0, 0, 0, 1); break
    seen = set(); orbs = []
    for s in sorted(sset):
        if s in seen: continue
        orb = {s}; stack = [s]
        while stack:
            x = stack.pop()
            for g in gens:
                y = act(x, g, p)
                assert y in sset
                if y not in orb: orb.add(y); stack.append(y)
        seen |= orb; orbs.append(sorted(orb))
    return orbs
def collinear(cs):
    def det(a, b, c): return (a[0]*(b[1]*c[2]-b[2]*c[1]) - a[1]*(b[0]*c[2]-b[2]*c[0]) + a[2]*(b[0]*c[1]-b[1]*c[0]))
    return all(det(cs[0], cs[1], c) == 0 for c in cs[2:])

def census2(p):
    INF = p
    def row(u, v):
        if u == INF: u, v = v, u
        if v == INF: return (u % p, (-1) % p, 0)
        return (u * v % p, (-(u + v)) % p, 1)
    R = {}
    for u in range(p + 1):
        for v in range(u + 1, p + 1): R[(u, v)] = row(u, v)
    def det(a, b, c): return (a[0]*(b[1]*c[2]-b[2]*c[1]) - a[1]*(b[0]*c[2]-b[2]*c[0]) + a[2]*(b[0]*c[1]-b[1]*c[0])) % p
    def cross(a, b):
        c = ((a[1]*b[2]-a[2]*b[1]) % p, (a[2]*b[0]-a[0]*b[2]) % p, (a[0]*b[1]-a[1]*b[0]) % p)
        for x in c:
            if x: inv = pow(x, -1, p); return tuple(y * inv % p for y in c)
    out = []
    for S in itertools.combinations(range(p + 1), 7):
        cens = []; ok = True; matchings = []
        for d in range(7):
            P6 = S[:d] + S[d+1:]; cs = set(); nm = 0
            for m in M6:
                r = [R[(P6[i], P6[j])] if P6[i] < P6[j] else R[(P6[j], P6[i])] for i, j in m]
                if det(*r) == 0: nm += 1; cs.add(cross(r[0], r[1]))
                if len(cs) > 1: break
            if len(cs) != 1: ok = False; break
            cens.append(next(iter(cs))); matchings.append(nm)
        if ok: out.append((S, tuple(cens), tuple(matchings)))
    return out
def collinear(cs):
    def det(a, b, c): return (a[0]*(b[1]*c[2]-b[2]*c[1]) - a[1]*(b[0]*c[2]-b[2]*c[0]) + a[2]*(b[0]*c[1]-b[1]*c[0]))
    u = list(dict.fromkeys(cs))
    if len(u) <= 2: return True
    return all(det(u[0], u[1], c) == 0 for c in u[2:])


def rank3(vs, p):
    M = [list(v) for v in vs]; r = 0
    for c in range(3):
        piv = next((i for i in range(r, len(M)) if M[i][c] % p), None)
        if piv is None: continue
        M[r], M[piv] = M[piv], M[r]; inv = pow(M[r][c], -1, p)
        M[r] = [x * inv % p for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c] % p: f = M[i][c]; M[i] = [(a - f * b) % p for a, b in zip(M[i], M[r])]
        r += 1
    return r
def c7_orbits(p):
    roots = [s for s in range(p) if (s**3 + s**2 - 2*s - 1) % p == 0]; s = roots[0]; INF = p
    def g(t):
        if t == INF: return 0
        den = (t + s) % p
        return INF if den == 0 else (-pow(den, -1, p)) % p
    seen = set(); orbs = []
    for t in range(p + 1):
        if t in seen: continue
        o = [t]; x = g(t)
        while x != t: o.append(x); x = g(x)
        seen |= set(o)
        if len(o) == 7: orbs.append(tuple(sorted(o)))
    return orbs
def centers_of(p, S):
    F = None
    INF = p
    def row(u, v):
        if u == INF: u, v = v, u
        if v == INF: return (u % p, (-1) % p, 0)
        return (u * v % p, (-(u + v)) % p, 1)
    def det(a, b, c): return (a[0]*(b[1]*c[2]-b[2]*c[1]) - a[1]*(b[0]*c[2]-b[2]*c[0]) + a[2]*(b[0]*c[1]-b[1]*c[0])) % p
    def cross(a, b):
        c = ((a[1]*b[2]-a[2]*b[1]) % p, (a[2]*b[0]-a[0]*b[2]) % p, (a[0]*b[1]-a[1]*b[0]) % p)
        for x in c:
            if x: inv = pow(x, -1, p); return tuple(y * inv % p for y in c)
    cens = []
    for d in range(7):
        P6 = S[:d] + S[d+1:]; cs = set()
        for m in M6:
            r = [row(*sorted((P6[i], P6[j]))) for i, j in m]
            if det(*r) == 0: cs.add(cross(r[0], r[1]))
        assert len(cs) == 1; cens.append(next(iter(cs)))
    return cens
if __name__ == "__main__":
    ok = True; info = {}
    for p, exp in ((5, []), (7, []), (11, []), (13, [(156, 14, 2)]), (17, [(2448, 2, 3)]), (19, [])):
        F = census2(p); sets = [f[0] for f in F]; by = {f[0]: f for f in F}
        orbs = orbits(sets, p) if sets else []; pgl = p * (p*p - 1)
        got = sorted((len(o), pgl // len(o), rank3(sorted(set(by[o[0]][1])), p)) for o in orbs)
        ok &= got == sorted(exp)
        ok &= all(rank3(sorted(set(by[s][1])), p) == got[0][2] for o in orbs for s in o)   # collinearity constant on every set of the orbit
        info[p] = got
    # order-7 class: every size-7 C7-orbit is a one-center-per-deletion set, its 7 centers are collinear (rank 2), count p(p^2-1)/14
    d7 = {}
    for p in (13, 29, 41, 43):
        orbs = c7_orbits(p)
        ranks = {rank3(sorted(set(centers_of(p, o))), p) for o in orbs}
        ok &= ranks == {2}
        d7[p] = len(orbs) * (p * (p * p - 1) // (2 * (p - 1) if p % 7 == 1 else 2 * (p + 1)))
        ok &= d7[p] == p * (p * p - 1) // 14
    print("ECDLP_RESULT_JSON: " + json.dumps({"ok": bool(ok), "orbits_p_le_19": {str(k): v for k, v in info.items()}, "d7_counts": d7, "d7_centers_rank": 2}))
