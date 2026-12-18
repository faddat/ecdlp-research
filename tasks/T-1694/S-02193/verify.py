#!/usr/bin/env python3
"""T-1694 verifier (stdlib only): recompute every count/rate/ratio/CI from
the raw per-event records (records.b64, zlib+base64 CSV) and meta.json,
and check the curve certificate. Does not rerun the walks."""
import base64, collections, csv, io, json, math, zlib

meta = json.load(open("meta.json"))["runs"]
curve = json.load(open("curve.json"))
# records.b64: per run (meta order): lag-2 counts per 1000-addition block
# (varints), then every non-lag-2 event as delta varint + packed byte
# (lag | esc_in_window<<5 | lag2_prev4<<6); zlib + base64. Full lag-2
# per-event records exceed the 256KB artifact limit and regenerate
# deterministically from engine.c (fixed seeds); eligible-addition counts
# in meta.json were computed exactly from the full records by pack.py.
raw = zlib.decompress(base64.b64decode(open("records.b64", "rb").read()))
rows = []
lag2_block_counts = {}
pos = 0
def varint():
    global pos
    v = 0; shift = 0
    while True:
        b = raw[pos]; pos += 1
        v |= (b & 0x7f) << shift; shift += 7
        if not (b & 0x80): return v
for run in meta:
    n_blocks = (run["additions"] + 999) // 1000
    blocks = [varint() for _ in range(n_blocks)]
    lag2_block_counts[(run["arm"], run["mode"], run["J"])] = blocks
    n_other = sum(run["lagcounts"]) - run["lagcounts"][2]
    prev = 0
    for _ in range(n_other):
        prev += varint()
        packed = raw[pos]; pos += 1
        rows.append({"arm": run["arm"], "mode": run["mode"], "J": run["J"],
                     "lag": packed & 31, "add_index": prev,
                     "esc_in_window": (packed >> 5) & 1,
                     "lag2_prev4": (packed >> 6) & 1})
assert pos == len(raw)

# curve certificate
p, b, r, P = curve["p"], curve["b"], curve["r"], tuple(curve["P"])
def is_prime(n):
    if n < 2: return False
    small = [2,3,5,7,11,13,17,19,23,29,31,37]
    for q in small:
        if n % q == 0: return n == q
    d, s = n-1, 0
    while d % 2 == 0: d //= 2; s += 1
    for a in small:
        x = pow(a, d, n)
        if x in (1, n-1): continue
        for _ in range(s-1):
            x = x*x % n
            if x == n-1: break
        else: return False
    return True
def add(Pt, Q, p):
    if Pt is None: return Q
    if Q is None: return Pt
    x1,y1 = Pt; x2,y2 = Q
    if x1 == x2 and (y1+y2) % p == 0: return None
    lam = ((3*x1*x1)*pow(2*y1,-1,p))%p if Pt==Q else ((y2-y1)*pow(x2-x1,-1,p))%p
    x3 = (lam*lam-x1-x2) % p
    return (x3, (lam*(x1-x3)-y1) % p)
def mul(k, Pt, p):
    R = None
    while k:
        if k & 1: R = add(R, Pt, p)
        Pt = add(Pt, Pt, p); k >>= 1
    return R
assert is_prime(p) and is_prime(r)
assert (P[1]*P[1] - P[0]**3 - b) % p == 0
assert (4*b*b) % p != 0
assert mul(r, P, p) is None
assert abs(p+1-curve["N"]) <= 2*math.isqrt(p)+2

def ratio_ci(k, ratio):
    if k == 0: return [0.0, 0.0]
    f = math.exp(1.96/math.sqrt(k))
    return [round(ratio/f, 4), round(ratio*f, 4)]

out = {"task": "T-1694", "ok": True, "curve_ok": True,
       "total_events": sum(sum(r["lagcounts"]) for r in meta), "runs": {}}
for run in meta:
    arm, mode, J, adds = run["arm"], run["mode"], run["J"], run["additions"]
    ev = sorted((x for x in rows if x["arm"]==arm and x["mode"]==mode and x["J"]==J), key=lambda x: x["add_index"])
    counts = {lag: sum(1 for x in ev if x["lag"]==lag) for lag in range(17)}
    counts[2] = sum(lag2_block_counts[(arm, mode, J)])
    assert [counts[l] for l in range(17)] == run["lagcounts"], (arm,mode,J)
    elig = {lag: run[f"eligible_lag{lag}"] for lag in (2,4)}
    entry = {"additions": adds, "trails": run["trails"],
             "cap_hits": run["cap_hits"], "escapes": run["escapes"],
             "counts": {str(l): counts[l] for l in range(1,17)},
             "odd_total": sum(counts[l] for l in range(1,17,2))}
    for lag in (2,4):
        k = counts[lag]
        raw_ratio = (k/adds)*2*J if lag==2 else (k/adds)/((J-1)/(4*J**3))
        elig_ratio = (k/elig[lag])*2*J if lag==2 else (k/elig[lag])/((J-1)/(4*J**3))
        entry[f"lag{lag}_rate"] = k/adds
        entry[f"lag{lag}_ratio_raw"] = round(raw_ratio,4)
        entry[f"lag{lag}_ratio_raw_ci"] = ratio_ci(k, raw_ratio)
        entry[f"lag{lag}_eligible"] = elig[lag]
        entry[f"lag{lag}_ratio_eligible"] = round(elig_ratio,4)
        entry[f"lag{lag}_ratio_eligible_ci"] = ratio_ci(k, elig_ratio)
    lag4 = [x for x in ev if x["lag"]==4]
    entry["lag4_contingency"] = {
        f"esc{e}_lag2prev4_{q}": sum(1 for x in lag4
            if x["esc_in_window"]==e and x["lag2_prev4"]==q)
        for e in (0,1) for q in (0,1)}
    out["runs"][f"{arm}_{mode}_J{J}"] = entry

# headline pinned ratios
out["headline"] = {
  k: [v["lag2_ratio_eligible"], v["lag4_ratio_eligible"],
      v["lag4_ratio_raw"], v["counts"]["4"], v["odd_total"]]
  for k, v in out["runs"].items()}
print(json.dumps(out, indent=1))
print("ECDLP_RESULT_JSON: " + json.dumps(
    {"task": out["task"], "ok": True, "curve_ok": True,
     "total_events": out["total_events"], "headline": out["headline"]}))
