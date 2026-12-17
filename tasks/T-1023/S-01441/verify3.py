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

if __name__ == "__main__":
    import sys
    exp = {5: (0, []), 7: (0, []), 11: (0, []), 13: (156, [(156, 14)]), 17: (2448, [(2448, 2)]), 19: (0, [])}
    primes = [5, 7, 11, 13, 17, 19] + ([29] if "--full" in sys.argv else [])
    if 29 in primes: exp[29] = (38280, [(24360, 1), (12180, 2), (1740, 14)])
    res = {}
    for p in primes:
        F = census(p); sets = [f[0] for f in F]; byset = {f[0]: f for f in F}
        orbs = orbits(sets, p); pgl = p * (p * p - 1)
        got = sorted((len(o), pgl // len(o)) for o in orbs)
        assert len(F) == exp[p][0] and got == sorted(exp[p][1]), (p, len(F), got)
        assert all(not collinear([tuple(c) for c in byset[o[0]][1]]) for o in orbs)
        res[p] = {"raw": len(F), "orbits": got}
    print("ECDLP_RESULT_JSON: " + json.dumps({"ok": True, "p13_raw": res[13]["raw"], "p17_raw": res[17]["raw"], "p17_stab": res[17]["orbits"][0][1], "zero_at_5_7_11_19": all(res[q]["raw"] == 0 for q in (5, 7, 11, 19))}))
