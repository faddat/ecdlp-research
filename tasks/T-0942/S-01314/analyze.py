import json, math
import emb
def load_generic():
    G = []
    for b in (20, 22):
        for l in open(f"generic{b}.txt"):
            p, a, bb, N = map(int, l.split()); G.append((b, p, a, bb, N))
    return G
def build(j0, spf, G):
    res = {}
    rows = [(r, k, pow(p % r, (r - 1) // 2, r) == 1, p) for p, t, v, r, k in j0]
    res["j0_all"] = emb.stats([(r, k, qr) for r, k, qr, p in rows], spf)
    for lo, hi in ((12, 15), (16, 18), (19, 20), (21, 21)):
        res[f"j0_2^{lo}-2^{hi}"] = emb.stats([(r, k, qr) for r, k, qr, p in rows if lo <= p.bit_length() - 1 <= hi], spf)
    Gk = []
    for b, p, a, bb, N in G:
        k = emb.order_mod(p % N, N, spf); Gk.append((b, p, N, k, pow(p % N, (N - 1) // 2, N) == 1))
    res["generic_all"] = emb.stats([(r, k, qr) for b, p, r, k, qr in Gk], spf)
    for b in (20, 22):
        for tag, cond in (("all", lambda r: True), ("r1mod3", lambda r: r % 3 == 1), ("r2mod3", lambda r: r % 3 == 2)):
            res[f"generic_{b}_{tag}"] = emb.stats([(r, k, qr) for bb, p, r, k, qr in Gk if bb == b and cond(r)], spf)
    return res
