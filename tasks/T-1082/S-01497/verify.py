"""Seven points on a conic: total number of concurrent matchings over the 7 deletions ("total").
Frame normalisation {0,1,inf,a<b<c<d}; each orbit with stabiliser s is hit 210/s times.
Pure stdlib. Recomputes the census for small fields (all prime powers 7..27), compares with the stored C census
(census_C.json for 7..131), checks representatives, orbit sizes and stabilisers. Last stdout line is JSON."""
import itertools, json, sys, time
t0 = time.time()
C = json.load(open("census_C.json"))
def field(p, k):
    q = p**k
    def dg(x): return [(x // p**i) % p for i in range(k)]
    def ud(d): return sum(c * p**i for i, c in enumerate(d))
    ADD = [[ud([(a+b) % p for a, b in zip(dg(x), dg(y))]) for y in range(q)] for x in range(q)]
    NEG = [ud([(-a) % p for a in dg(x)]) for x in range(q)]
    if k == 1:
        MUL = [[x*y % p for y in range(q)] for x in range(q)]
        f = None
    else:
        for fc in range(q):
            f = dg(fc) + [1]
            MUL = [[0]*q for _ in range(q)]
            for x in range(q):
                dx = dg(x)
                for y in range(x, q):
                    dy = dg(y); pr = [0]*(2*k-1)
                    for i in range(k):
                        for j in range(k): pr[i+j] = (pr[i+j] + dx[i]*dy[j]) % p
                    for d in range(2*k-2, k-1, -1):
                        c = pr[d]
                        if c:
                            for i in range(k+1): pr[d-k+i] = (pr[d-k+i] - c*f[i]) % p
                    MUL[x][y] = MUL[y][x] = ud(pr[:k])
            if all(any(MUL[x][y] == 1 for y in range(1, q)) for x in range(1, q)): break
    INV = [0]*q
    for x in range(1, q):
        for y in range(1, q):
            if MUL[x][y] == 1: INV[x] = y; break
    return q, ADD, MUL, NEG, INV, f
MT = []
for o in range(7):
    r = [i for i in range(7) if i != o]
    for j in range(1, 6):
        rest = [r[i] for i in range(1, 6) if i != j]
        for qq in range(1, 4):
            s = [rest[i] for i in range(1, 4) if i != qq]
            MT.append((o, r[0], r[j], rest[0], rest[qq], s[0], s[1]))
assert len(MT) == 105 and len({m[1:] and tuple(sorted([tuple(sorted(m[1:3])), tuple(sorted(m[3:5])), tuple(sorted(m[5:7]))])) + (m[0],) for m in MT}) == 105

class F:
    def __init__(s, p, k):
        s.p, s.k = p, k; s.q, s.ADD, s.MUL, s.NEG, s.INV, s.f = field(p, k)
    def sub(s, a, b): return s.ADD[a][s.NEG[b]]
    def row(s, x, y):                     # secret line (Z1Z2, -(X1Z2+X2Z1), X1X2), infinity = q
        q = s.q
        if x == q: return (0, 1, s.NEG[y])
        if y == q: return (0, 1, s.NEG[x])
        return (1, s.NEG[s.ADD[x][y]], s.MUL[x][y])
    def cen(s, X):                        # per-set: totals, distinct centres, per-deletion counts
        A, M, N = s.ADD, s.MUL, s.NEG
        rows = {}
        for i in range(7):
            for j in range(i+1, 7): rows[(i, j)] = s.row(X[i], X[j])
        tot = 0; per = [0]*7; cs = set()
        for m in MT:
            a = rows[tuple(sorted(m[1:3]))]; b = rows[tuple(sorted(m[3:5]))]; c = rows[tuple(sorted(m[5:7]))]
            t1 = A[M[b[1]][c[2]]][N[M[b[2]][c[1]]]]; t2 = A[M[b[0]][c[2]]][N[M[b[2]][c[0]]]]; t3 = A[M[b[0]][c[1]]][N[M[b[1]][c[0]]]]
            if A[A[M[a[0]][t1]][N[M[a[1]][t2]]]][M[a[2]][t3]] == 0:
                tot += 1; per[m[0]] += 1
                c0 = A[M[a[1]][b[2]]][N[M[a[2]][b[1]]]]; c1 = A[M[a[2]][b[0]]][N[M[a[0]][b[2]]]]; c2 = A[M[a[0]][b[1]]][N[M[a[1]][b[0]]]]
                lead = c0 or c1 or c2; iv = s.INV[lead]
                cs.add((M[c0][iv], M[c1][iv], M[c2][iv]))
        return tot, len(cs), per
    def br(s, a, b): return s.ADD[s.MUL[a[0]][b[1]]][s.NEG[s.MUL[a[1]][b[0]]]]
    def hom(s, x): return (1, 0) if x == s.q else (x, 1)
    def cross(s, x, u, v, w):
        h = s.hom; X, U, V, W = h(x), h(u), h(v), h(w)
        num = s.MUL[s.br(X, U)][s.br(V, W)]; den = s.MUL[s.br(X, W)][s.br(V, U)]
        return s.q if den == 0 else s.MUL[num][s.INV[den]]
    def orbit(s, X):                      # canonical signature and number of distinct frame images (= 210/stab)
        sigs = set()
        for u, v, w in itertools.permutations(range(7), 3):
            sigs.add(tuple(sorted(s.cross(X[z], X[u], X[v], X[w]) for z in range(7) if z not in (u, v, w))))
        return min(sigs), len(sigs)

def census(fl, thr=11):
    q = fl.q; hist = {}; dist = {}; reps = {}; orbs = {}; fl.bad = 0
    for a, b, c, d in itertools.combinations(range(2, q), 4):
        X = (0, 1, q, a, b, c, d)
        tot, nc, per = fl.cen(X)
        fl.bad += tot != nc
        hist[tot] = hist.get(tot, 0) + 1; dist[nc] = dist.get(nc, 0) + 1
        reps.setdefault(tot, X)
        if tot >= thr:
            sig, n = fl.orbit(X); orbs[sig] = (tot, nc, n, per, X)
    return hist, dist, reps, orbs

ok = True; out = {}; allreps = {}
FIELDS = [(7,1),(2,3),(3,2),(11,1),(13,1),(2,4),(17,1),(19,1),(23,1),(5,2),(3,3),(31,1)]
for p, k in FIELDS:
    fl = F(p, k); h, dd, reps, orbs = census(fl)
    st = C[str(fl.q)]
    ok &= {str(i): c for i, c in h.items()} == {str(i): c for i, c in st["H"].items()} and \
          {str(i): c for i, c in dd.items()} == {str(i): c for i, c in st["D"].items()}
    ok &= fl.bad == 0          # distinct centres = concurrent matchings for every set
    for tot, X in reps.items():
        if tot not in allreps: allreps[tot] = (fl.q, p, k, X, fl.f)
    for t_ in {v[0] for v in orbs.values()}:
        ok &= sum(v[2] for v in orbs.values() if v[0] == t_) == h[t_]     # orbit frame counts add up to the census count
    for sig, (tot, nc, n, per, X) in orbs.items():
        ok &= (210 % n == 0)
        out.setdefault(tot, []).append(dict(q=fl.q, p=p, k=k, rep=list(X), centers=nc, stabilizer=210//n, per_deletion=per, frames=n))
    print("q=%d done %.1fs" % (fl.q, time.time()-t0), flush=True)
# stored census: spectrum and minimal fields over 7..131 (and any larger stored fields)
spec = {}
for qs, st in C.items():
    for tot, cnt in st["H"].items():
        if cnt: spec.setdefault(int(tot), []).append(int(qs))
spectrum = {t: sorted(v)[:4] for t, v in sorted(spec.items())}
att = sorted(spec)
high = [t for t in att if t > 10]
ok &= high == [11, 12, 14, 18, 21, 28]
ok &= all(t in att for t in range(0, 11))
ok &= not any(t in att for t in list(range(13, 14)) + [15, 16, 17, 19, 20] + list(range(22, 28)))
json.dump(dict(spectrum=spectrum, reps={t: dict(q=v[0], p=v[1], k=v[2], frame=list(v[3]), modulus_low_to_high=v[4]) for t, v in sorted(allreps.items())}, orbits=out), open("spectrum.json", "w"))
print("attained totals:", att)
print("totals > 10 -> minimal field and orbits:")
for t in high:
    for o in out.get(t, []): print(" ", t, o)
print(json.dumps({"ok": bool(ok), "attained": att, "above10": high, "fields_checked_py": [p**k for p, k in FIELDS], "fields_stored_C": len(C), "seconds": round(time.time()-t0, 1)}))
