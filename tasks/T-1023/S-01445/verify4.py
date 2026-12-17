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

def good(p, S, cache={}):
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
    centers = set()
    for d in range(7):
        P6 = list(S[:d] + S[d+1:]); cs = set()
        for m in M6:
            r = [row(P6[i], P6[j]) for i, j in m]
            if det(*r) == 0: cs.add(cross(r[0], r[1]))
        if not cs: return False
        centers |= cs
    return len(centers) == 7
def run(p):
    roots = [s for s in range(p) if (s**3 + s**2 - 2*s - 1) % p == 0]
    assert roots
    s = roots[0]; INF = p
    def g(t):
        # matrix [[0,-1],[1,s]]: t -> -1/(t+s)... (a t+b)/(c t+d)
        if t == INF: return 0 if True else None
        den = (t + s) % p
        return INF if den == 0 else (-pow(den, -1, p)) % p
    seen = set(); orbs = []
    for t in range(p + 1):
        if t in seen: continue
        o = [t]; x = g(t)
        while x != t: o.append(x); x = g(x)
        seen |= set(o)
        if len(o) == 7: orbs.append(tuple(sorted(o)))
    ng = sum(1 for o in orbs if good(p, o))
    pgl = p * (p * p - 1); norm = 2 * (p - 1) if p % 7 == 1 else 2 * (p + 1)
    return len(orbs), ng, ng * pgl // norm

if __name__ == "__main__":
    import sys
    exp = {5: (0, []), 7: (0, []), 11: (0, []), 13: (156, [(156, 14)]), 17: (2448, [(2448, 2)]), 19: (0, [])}
    for p, (raw, ob) in exp.items():
        F = census(p); sets = [f[0] for f in F]; byset = {f[0]: f for f in F}
        orbs = orbits(sets, p); pgl = p * (p * p - 1)
        assert len(F) == raw and sorted((len(o), pgl // len(o)) for o in orbs) == sorted(ob), p
        assert all(not collinear([tuple(c) for c in byset[o[0]][1]]) for o in orbs)
    # order-7 cyclic class: every size-7 orbit of C7 in PGL2(p) is an exactly-seven-center set; count = p(p^2-1)/14
    out = {}
    for p in (13, 29, 41, 43, 71, 83):
        n, ng, raw = run(p)
        assert n == ng and raw == p * (p * p - 1) // 14, (p, n, ng, raw)
        out[p] = raw
    print("ECDLP_RESULT_JSON: " + json.dumps({"ok": True, "d7_counts": out, "formula": "p(p^2-1)/14", "p13_raw": 156, "p17_raw": 2448}))
