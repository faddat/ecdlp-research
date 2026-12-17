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
    out = {}
    for p in [int(x) for x in sys.argv[1:]]:
        t0 = time.time(); F = census(p); sets = [f[0] for f in F]; byset = {f[0]: f for f in F}
        pgl = p * (p * p - 1); orbs = orbits(sets, p)
        info = []
        for o in orbs:
            stab = pgl // len(o); f = byset[o[0]]
            info.append({"orbit_size": len(o), "stabilizer_order": stab, "centers_collinear": collinear([tuple(c) for c in f[1]]), "per_deletion_counts": f[2], "rep": f[0]})
        out[p] = {"raw_count": len(F), "num_orbits": len(orbs), "orbits": info, "sec": round(time.time() - t0, 1)}
        print(p, len(F), len(orbs), [(i["orbit_size"], i["stabilizer_order"], i["centers_collinear"]) for i in info][:12], out[p]["sec"], flush=True)
    json.dump(out, open("sev_%s.json" % "_".join(sys.argv[1:]), "w"))
