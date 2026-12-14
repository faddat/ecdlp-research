"""T-0878 verifier. Reads data.json (curves, solve rows, twist rows). Checks:
 1. every curve: p, r prime, P on curve, [r]P = O, Hasse bound;
 2. every solved row: [n]P == Q where Q=(qx, parity of qy) (qy recovered by sqrt mod p);
 3. recomputes median c = ops/sqrt(r) per (bits, variant) with 95% bootstrap CI (seeded), solve rates,
    adds/ops ratio, and the exact twist census (r-1)/2 x-values on E out of p and the naive x-line control twist fraction."""
import json, math, random, os, time
HERE = os.path.dirname(os.path.abspath(__file__))
D = json.load(open(os.path.join(HERE, "data.json")))
curves, rows, tw = D["curves"], D["rows"], D["twist"]
VN = ["plain", "neg_raw", "neg_esc", "xonly_raw", "xonly_esc"]

def isprime(n):
    if n < 2: return False
    for q in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % q == 0: return n == q
    d, s = n - 1, 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        x = pow(a, d, n)
        if x in (1, n - 1): continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1: break
        else: return False
    return True

def add(p, a, P, Q):
    if P is None: return Q
    if Q is None: return P
    x1, y1 = P; x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0: return None
        l = (3 * x1 * x1 + a) * pow(2 * y1, -1, p) % p
    else: l = (y2 - y1) * pow(x2 - x1, -1, p) % p
    x3 = (l * l - x1 - x2) % p
    return (x3, (l * (x1 - x3) - y1) % p)

def mul(p, a, k, P):
    R = None
    while k:
        if k & 1: R = add(p, a, R, P)
        P = add(p, a, P, P); k >>= 1
    return R

for c in curves:
    p, a, b, N, P = c["p"], c["a"], c["b"], c["N"], tuple(c["P"])
    assert isprime(p) and isprime(N) and (4 * a ** 3 + 27 * b * b) % p
    assert (P[1] ** 2 - P[0] ** 3 - a * P[0] - b) % p == 0 and mul(p, a, N, P) is None
    assert abs(p + 1 - N) <= 2 * math.isqrt(p) + 2

bad = 0; nsolved = 0
for ci, var, solved, ops, adds, n, qx, qpar in rows:
    if not solved: continue
    nsolved += 1
    c = curves[ci]; R = mul(c["p"], c["a"], n, tuple(c["P"]))
    if R is None or R[0] != qx or (R[1] & 1) != qpar: bad += 1

def median(v): v = sorted(v); m = len(v) // 2; return v[m] if len(v) % 2 else (v[m - 1] + v[m]) / 2
rng = random.Random(99)
stats = {}
for bits in sorted({c["bits"] for c in curves}):
    for v in range(5):
        sel = [r for r in rows if curves[r[0]]["bits"] == bits and r[1] == v]
        cs = [r[3] / math.sqrt(curves[r[0]]["N"]) for r in sel]   # unsolved rows are censored at the cap and kept (median is robust below 50% failures)
        meds = []
        for _ in range(400):
            s = [cs[rng.randrange(len(cs))] for _ in cs]; meds.append(median(s))
        meds.sort()
        stats[f"{bits}/{VN[v]}"] = dict(n=len(sel), solved=sum(r[2] for r in sel), median_c=round(median(cs), 3),
                                        ci95=[round(meds[10], 3), round(meds[389], 3)], adds_per_op=round(sum(r[4] for r in sel) / max(1, sum(r[3] for r in sel)), 3))
twist = {}
for bits, ci, t, tot, onE in tw:
    c = curves[ci]
    # exact: number of x in F_p with rhs a nonzero square or zero = (N-1)/2 + (#2-torsion x) ; fraction vs p
    twist[ci] = dict(bits=bits, naive_control_twist_fraction=round(t / tot, 4), exact_on_curve_x_fraction=round(((c["N"] - 1) // 2) / c["p"], 4))
out = dict(curves=len(curves), rows=len(rows), solved=nsolved, bad=bad, stats=stats, twist=twist)
if os.environ.get("ECDLP_WRITE_SUMMARY"): json.dump(out, open(os.path.join(HERE, "summary.json"), "w"), indent=1)
ok = bad == 0 and nsolved > 0
print("ECDLP_RESULT_JSON: " + json.dumps({"ok": ok, "verified": nsolved - bad, "bad": bad, "rows": len(rows),
      "median_c_esc_vs_plain_36": [stats["36/neg_esc"]["median_c"], stats["36/xonly_esc"]["median_c"], stats["36/plain"]["median_c"]]}))
