import json, itertools
import sev
def stats(p, S):
    INF = p
    def row(u, v):
        if u == INF: u, v = v, u
        if v == INF: return (u % p, (-1) % p, 0)
        return (u * v % p, (-(u + v)) % p, 1)
    def det(a, b, c): return (a[0]*(b[1]*c[2]-b[2]*c[1]) - a[1]*(b[0]*c[2]-b[2]*c[0]) + a[2]*(b[0]*c[1]-b[1]*c[0])) % p
    out = []
    for d in range(7):
        P6 = list(S[:d] + S[d+1:]); n = 0
        for m in sev.M6:
            r = [row(P6[i], P6[j]) for i, j in m]
            if det(*r) == 0: n += 1
        out.append(n)
    return out
for f in ("sev_5_7_11_13_17.json", "sev_19_23_29_31_37.json"):
    d = json.load(open(f))
    for p, v in d.items():
        for o in v["orbits"]:
            print(p, "orbit", o["orbit_size"], "stab", o["stabilizer_order"], "matchings per deletion", stats(int(p), tuple(o["rep"])))
