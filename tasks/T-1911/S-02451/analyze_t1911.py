#!/usr/bin/env python3
"""T-1911 verifier/analyzer: certifies every curve and every recovered log from data.jsonl, then reports adds/sqrt(r), field-op counts and bit-cost vs p/r."""
import json, math, random, collections
from ec import *

# field-operation model for affine formulas: add = 1I + 2M + 1S ; dbl = 1I + 2M + 2S (the a-term multiplication is included in M)
def fieldops(add_n, dbl_n):
    return {"I": add_n + dbl_n, "M": 2 * (add_n + dbl_n), "S": add_n + 2 * dbl_n}

def ols(xs, ys):
    n = len(xs); mx = sum(xs) / n; my = sum(ys) / n
    b = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs)
    return my - b * mx, b

def main():
    import zlib
    recs = [json.loads(l) for l in zlib.decompress(__import__("base64").b64decode(open("data.b64").read())).decode().splitlines()]
    verified = failed = 0; ncurves = 0
    by = collections.defaultdict(list)
    for rec in recs:
        I = rec["inst"]; p, a, b, r, h, N = I["p"], I["a"], I["b"], I["r"], I["h"], I["N"]; P = tuple(I["P"])
        assert is_prime(p) and is_prime(r) and N == h * r
        assert (4 * a ** 3 + 27 * b * b) % p != 0
        assert on_curve(P, p, a, b) and P is not None
        assert abs(N - (p + 1)) <= 2 * math.isqrt(p) + 2          # Hasse
        assert mul(r, P, p, a) is None                             # [r]P = O, P != O, r prime: P has order r
        ncurves += 1
        for s in rec["rows"]:
            Q = mul(s["n"], P, p, a)
            ok = s["ok"] and s["found"] is not None and mul(s["found"], P, p, a) == Q
            verified += ok; failed += (not ok)
            s["_inst"] = I; by[I["id"]].append(s)
    # bucket by cofactor-ratio class: log2(p/r) rounded
    buckets = collections.defaultdict(list)
    for iid, rows in by.items():
        I = rows[0]["_inst"]; buckets[round(math.log2(I["p"] / I["r"]))].append((iid, rows))
    rng = random.Random(1911)
    out = {}; table = []
    for cls in sorted(buckets):
        L = buckets[cls]
        per_curve = [sum(s["adds"] + s["dbls"] for s in rows if s["ok"]) / sum(1 for s in rows if s["ok"]) / math.sqrt(rows[0]["_inst"]["r"]) for _, rows in L]
        allr = [s for _, rows in L for s in rows if s["ok"]]
        m_bits = sum(rows[0]["_inst"]["p"].bit_length() for _, rows in L) / len(L)
        mean = sum(per_curve) / len(per_curve)
        bs = sorted(sum(rng.choice(per_curve) for _ in per_curve) / len(per_curve) for _ in range(2000))
        ratio = sum(rows[0]["_inst"]["p"] / rows[0]["_inst"]["r"] for _, rows in L) / len(L)
        fo = [fieldops(sum(s["adds"] for s in rows), sum(s["dbls"] for s in rows)) for _, rows in L]
        nsol = sum(1 for _, rows in L for s in rows)
        cpu = sum(s["cpu"] for s in allr) / sum(s["adds"] + s["dbls"] for s in allr) * 1e6
        mem = sum(s["table"] for s in allr) / len(allr)
        dbl_frac = sum(s["dbls"] for s in allr) / sum(s["adds"] + s["dbls"] for s in allr)
        setup = sum(s["setup_add"] + s["setup_dbl"] for s in allr) / len(allr) / (sum(math.sqrt(rows[0]["_inst"]["r"]) for _, rows in L) / len(L))
        table.append((cls, ratio, m_bits, len(L), nsol, mean, bs[50], bs[1949], cpu, mem, dbl_frac, setup))
        # bit cost: M-equivalents at I = 10 M, S = 0.8 M, bit cost = M-equiv * m^2
        out[cls] = {"curves": len(L), "solves": nsol, "mean_add_sqrt_r": round(mean, 3)}
    print("verified", verified, "failed", failed, "curves", ncurves)
    print("cls  p/r  m   curves solves  adds/sqrt(r) [CI]   us/add  DP-table  dbl-share  setup group ops per solve /sqrt(r) (start/restart scalar mults, charged separately)   bit-cost/solve (I=10M,S=.8M, x m^2)/ (sqrt(r) m^2)")
    for t in table:
        cls, ratio, m, nc, ns, mean, lo, hi, cpu, mem, dbl, setup = t
        meq = 10 + 2 + 0.8 * (1 + dbl)  # per group op
        print("%3d %6.2f %5.1f %3d %5d  %.3f [%.3f,%.3f]  %.2f  %6.0f  %.4f  %5.2f  %.2f" % (cls, ratio, m, nc, ns, mean, lo, hi, cpu, mem, dbl, setup, mean * meq))
    xs = [math.log2(t[1]) for t in table]
    a1, b1 = ols(xs, [t[5] for t in table])
    a2, b2 = ols([t[2] for t in table], [t[8] for t in table])
    print("slope of adds/sqrt(r) vs log2(p/r): %.4f per doubling (intercept %.3f)" % (b1, a1))
    print("slope of us/add vs m (bits of p): %.4f us per bit (intercept %.3f)" % (b2, a2))
    e, ee = ols([math.log(t[2]) for t in table], [math.log(t[8]) for t in table])
    print("log-log exponent of us/add vs m: %.3f (m^1 -> 1, m^2 -> 2)" % ee)
    allm = [t[5] for t in table]
    print("range of cell means: %.3f .. %.3f" % (min(allm), max(allm)))
    # bootstrap CI of the slope: resample curves within each class
    sl = []
    for _ in range(1000):
        ys = []
        for cls in sorted(buckets):
            L = buckets[cls]
            pc = []
            for _, rows in L:
                pc.append(sum(s["adds"] + s["dbls"] for s in rows if s["ok"]) / sum(1 for s in rows if s["ok"]) / math.sqrt(rows[0]["_inst"]["r"]))
            ys.append(sum(rng.choice(pc) for _ in pc) / len(pc))
        sl.append(ols(xs, ys)[1])
    sl.sort(); print("bootstrap 95%% CI of slope: [%.4f, %.4f]" % (sl[25], sl[974]))
    print(json.dumps({"verified": verified, "failed": failed, "curves": ncurves, "classes": len(table)}))
main()
