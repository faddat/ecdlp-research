"""T-0895 verifier (pure Python, < 60 s). Inputs: data.b64 (curves + batches of the new memoryless confluent run),
certs.b64 (all recovered scalars: curve|parity<<7, Qx, n), ref.b64 (T-0870 memory-based esc_full batches for comparison).
Checks the curves, re-verifies EVERY recovered scalar [n]P == Q, and recomputes c_hit (MLE of P=1-exp(-c D/sqrt N) over
the 18 (M,rho) cells), log2-slopes per bit, CM/general ratios with seeded bootstrap 95% CIs, c_total and additions per step."""
import json, math, random, zlib, base64, os, struct
HERE = os.path.dirname(os.path.abspath(__file__))
def load(f): return json.loads(zlib.decompress(base64.b64decode(open(os.path.join(HERE, f)).read())))
new, ref = load("data.b64"), load("ref.b64")
curves, batches = new["curves"], new["batches"]
cb = zlib.decompress(base64.b64decode(open(os.path.join(HERE, "certs.b64")).read()))
certs = [struct.unpack_from("<BII", cb, o) for o in range(0, len(cb), 9)]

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
    assert isprime(p) and isprime(N) and (P[1] ** 2 - P[0] ** 3 - a * P[0] - b) % p == 0 and mul(p, a, N, P) is None
    if c["family"] == "cm":
        lam, beta = c["lam"], c["beta"]
        assert a == 0 and (lam * lam + lam + 1) % N == 0 and mul(p, a, lam, P) == (beta * P[0] % p, P[1])
bad = 0
for cp, qx, n in certs:
    c = curves[cp & 127]; R = mul(c["p"], c["a"], n, tuple(c["P"]))
    if R is None or R[0] != qx or (R[1] & 1) != (cp >> 7): bad += 1

RHO = [0.25, 0.5, 1, 2, 4, 8]; SIZES = [24, 26, 28, 32]
def mle(cells):
    if sum(h for n, h, x in cells) == 0: return 0.0
    def g(c):
        s = 0.0
        for n, h, x in cells:
            e = math.exp(-min(c * x, 700))
            if h: s += h * x * e / max(1 - e, 1e-300)
            s -= (n - h) * x
        return s
    lo, hi = 1e-4, 200.0
    if g(hi) > 0: return hi
    for _ in range(45):
        mid = math.sqrt(lo * hi)
        if g(mid) > 0: lo = mid
        else: hi = mid
    return math.sqrt(lo * hi)
def groups_of(cv, bt):   # row: bits,fam,ci,reg,M,rhoi,batch,hit1,D,steps,solved[,ok,adds]
    G = {}
    for r in bt: G.setdefault((r[1], r[0]), {}).setdefault((r[4], r[5]), []).append((r[4], r[7], r[8], r[9], r[2], r[-1] if len(r) > 12 else None))
    return G
def fit(grp, cv, pick=None):
    cells = []
    for k, lst in grp.items():
        rows = lst if pick is None else [lst[i] for i in pick[k]]
        n = sum(r[0] for r in rows); h = sum(r[1] for r in rows)
        Nb = sum(cv[r[4]]["N"] for r in rows) / len(rows)
        cells.append((n, h, sum(r[2] for r in rows) / len(rows) / math.sqrt(Nb)))
    return mle(cells)
def slope(xs, ys):
    mx, my = sum(xs) / len(xs), sum(ys) / len(ys)
    return sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs)
def ci(v): v = sorted(v); return [round(v[int(0.025 * len(v))], 4), round(v[int(0.975 * len(v)) - 1], 4)]

def analyse(cv, bt, NB=300, seed=5):
    G = groups_of(cv, bt); rng = random.Random(seed)
    cs = {f: [fit(G[(f, b)], cv) for b in SIZES] for f in (0, 1)}
    sl = {f: slope(SIZES, [math.log2(max(c, 1e-4)) for c in cs[f]]) for f in (0, 1)}
    bs = {0: [], 1: [], "r": {b: [] for b in SIZES}}
    for _ in range(NB):
        cb_ = {0: [], 1: []}
        for f in (0, 1):
            for b in SIZES:
                grp = G[(f, b)]; pick = {k: [rng.randrange(len(v)) for _ in v] for k, v in grp.items()}
                cb_[f].append(fit(grp, cv, pick))
        for f in (0, 1): bs[f].append(slope(SIZES, [math.log2(max(c, 1e-4)) for c in cb_[f]]))
        for i, b in enumerate(SIZES): bs["r"][b].append(max(cb_[1][i], 1e-4) / max(cb_[0][i], 1e-4))
    out = {}
    for f, nm in ((0, "gen"), (1, "cm")):
        out[nm] = dict(c_hit=[round(c, 3) for c in cs[f]], slope=round(sl[f], 4), slope_ci95=ci(bs[f]))
    out["ratio_cm_over_gen"] = {str(b): dict(v=round(max(cs[1][i], 1e-4) / max(cs[0][i], 1e-4), 3), ci95=ci(bs["r"][b])) for i, b in enumerate(SIZES)}
    return out

res = {"memoryless_confluent": analyse(curves, batches), "ref_T0870_esc_full_memory_based": analyse(ref["curves"], ref["batches"])}
# first-walk hit rate, c_total (min over rho) and additions per step for the new run
extra = {}
for f in (0, 1):
    for b in SIZES:
        rows = [r for r in batches if r[0] == b and r[1] == f]
        nt = sum(r[4] for r in rows); h = sum(r[7] for r in rows)
        steps = sum(r[9] for r in rows); adds = sum(r[-1] for r in rows)
        best = {}
        for M in (1, 4, 16):
            v = []
            for rhoi in range(6):
                rr = [r for r in rows if r[4] == M and r[5] == rhoi]
                v.append((sum(r[9] / math.sqrt(r[4] * curves[r[2]]["N"]) for r in rr) / len(rr), RHO[rhoi]))
            best[str(M)] = dict(c_total_min=round(min(v)[0], 3), rho_star=min(v)[1])
        extra[f"{'gen' if f == 0 else 'cm'}/{b}"] = dict(first_walk_hit_rate=round(h / nt, 3), adds_per_step=round(adds / steps, 2),
                                                          unsolved_batches=sum(1 for r in rows if r[10] != r[4]), c_total=best)
summary = dict(batches=len(batches), certs=len(certs), certs_bad=bad, results=res, extra=extra)
if os.environ.get("ECDLP_WRITE_SUMMARY"): json.dump(summary, open(os.path.join(HERE, "summary.json"), "w"), indent=1)
m = res["memoryless_confluent"]
print("ECDLP_RESULT_JSON: " + json.dumps({"ok": bad == 0 and len(certs) > 0, "certs_verified": len(certs) - bad, "certs_bad": bad, "batches": len(batches),
      "slope_gen": m["gen"]["slope"], "slope_cm": m["cm"]["slope"]}))
