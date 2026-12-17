import itertools, json, math, sys, collections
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

def census3(p):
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
        per = []; allc = set(); ok = True; nm = []
        for d in range(7):
            P6 = S[:d] + S[d+1:]; cs = set(); k = 0
            for m in M6:
                r = [R[(P6[i], P6[j])] if P6[i] < P6[j] else R[(P6[j], P6[i])] for i, j in m]
                if det(*r) == 0: k += 1; cs.add(cross(r[0], r[1]))
            if not cs: ok = False; break
            per.append(len(cs)); nm.append(k); allc |= cs
        if ok: out.append((S, tuple(sorted(per)), tuple(sorted(nm)), len(allc), tuple(sorted(allc))))
    return out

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


def summarize(p):
    F = census3(p); sets = [f[0] for f in F]; by = {f[0]: f for f in F}
    orbs = orbits(sets, p) if sets else []; pgl = p * (p * p - 1)
    rows = sorted((len(o), pgl // len(o), by[o[0]][3], rank3(list(by[o[0]][4]), p), max(by[o[0]][1])) for o in orbs)
    return len(F), rows
if __name__ == "__main__":
    EXP = {5: (0, []), 7: (8, [(8, 42, 28, 3, 4)]), 11: (0, []), 13: (3432, [(156, 14, 7, 2, 1), (364, 6, 10, 3, 4), (728, 3, 12, 3, 6), (1092, 2, 9, 3, 2), (1092, 2, 12, 3, 4)]),
           17: (4896, [(2448, 2, 7, 3, 1), (2448, 2, 10, 3, 2)]), 19: (4560, [(2280, 3, 9, 3, 3), (2280, 3, 9, 3, 3)])}
    ok = True
    for p, (raw, rows) in EXP.items():
        r, got = summarize(p); ok &= r == raw and got == sorted(rows)
    print("ECDLP_RESULT_JSON: " + json.dumps({"ok": bool(ok), "raw": {str(p): e[0] for p, e in EXP.items()}}))
