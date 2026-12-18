#!/usr/bin/env python3
"""T-1247 verifier (stdlib only). Re-checks every solve ([k]P = Q in exact arithmetic), the curve certificates,
the cache simulator (independent re-simulation of the scripted trace printed by `dprho selftest`), and re-derives the summary."""
import json, glob, math, os, sys, time, statistics as st
t0 = time.time(); H = os.path.dirname(os.path.abspath(__file__))
CURVES = {24: (16125631, 3, 16118539, (1, 2)), 28: (176737903, 5, 176732761, (2, 28618968)),
          32: (3696109357, 5, 3696131293, (7, 3612578985)), 36: (45684994471, 69, 45685421491, (4, 21769934778))}
def is_prime(n):
    if n < 2: return False
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % q == 0: return n == q
    d, s = n-1, 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x = pow(a, d, n)
        if x in (1, n-1): continue
        for _ in range(s-1):
            x = x*x % n
            if x == n-1: break
        else: return False
    return True
def add(P, Q, p):
    if P is None: return Q
    if Q is None: return P
    if P[0] == Q[0]:
        if (P[1]+Q[1]) % p == 0: return None
        l = 3*P[0]*P[0] * pow(2*P[1], -1, p) % p
    else: l = (Q[1]-P[1]) * pow(Q[0]-P[0], -1, p) % p
    x3 = (l*l - P[0] - Q[0]) % p; return (x3, (l*(P[0]-x3) - P[1]) % p)
def mul(k, P, p):
    R = None
    while k:
        if k & 1: R = add(R, P, p)
        k >>= 1
        if k: P = add(P, P, p)
    return R
res = dict(ok=True)
# ---- curve certificates
cert = True
for bits, (p, b, r, P) in CURVES.items():
    hasse_lo, hasse_hi = p+1-2*math.isqrt(p)-1, p+1+2*math.isqrt(p)+1
    cert &= (is_prime(p) and p % 3 == 1 and is_prime(r) and (P[1]**2 - P[0]**3 - b) % p == 0 and mul(r, P, p) is None
             and hasse_lo <= r <= hasse_hi and hasse_hi - hasse_lo < r and r.bit_length() == bits)
res["curves_certified"] = bool(cert)
# ---- independent cache simulator audit
class Cache:
    def __init__(s, nbytes, ways):
        s.sets = nbytes//64//ways; s.ways = ways; s.tag = [[None]*ways for _ in range(s.sets)]; s.st = [[0]*ways for _ in range(s.sets)]; s.clk = 0; s.miss = 0
    def line(s, ln):
        i = ln % s.sets; t, st_ = s.tag[i], s.st[i]; s.clk += 1
        for w in range(s.ways):
            if t[w] == ln: st_[w] = s.clk; return
        s.miss += 1; v = min(range(s.ways), key=lambda w: st_[w]); t[v] = ln; st_[v] = s.clk
M64 = (1 << 64) - 1; x = 12345
def rng():
    global x
    x ^= (x << 13) & M64; x ^= x >> 7; x ^= (x << 17) & M64
    return (x * 0x2545F4914F6CDD1D) & M64
L1, L2 = Cache(32*1024, 8), Cache(512*1024, 16)
for i in range(300000):
    r = rng()
    a = (r >> 20) % (1 << 22) if i % 3 == 0 else (i*72) % (1 << 20) if i % 3 == 1 else (r >> 33) % (1 << 16)
    for ln in range(a//64, (a+7)//64 + 1): L1.line(ln); L2.line(ln)
st_c = json.load(open(os.path.join(H, "selftest.json")))
res["cache_sim_audited"] = bool(st_c["l1_miss"] == L1.miss and st_c["l2_miss"] == L2.miss)
# ---- every solve
KEYS = ["grp","bits","variant","d","solve","ktrue","kfound","solved","steps","dps","stored","setup_adds","lines","l1_miss","l2_miss","used_bytes"]
sim, tim, swp = {}, {}, {}
for l in open(os.path.join(H, "data.jsonl")):
    r = dict(zip(KEYS, json.loads(l))); p_, b_, rr_, P_ = CURVES[r["bits"]]; r["p"] = p_; r["r"] = rr_
    if r["grp"] == "sim": sim.setdefault(os.path.join(H, f"res_sim_{r['bits']}_{r['variant']}.jsonl"), []).append(r)
    elif r["grp"] == "time": tim.setdefault(os.path.join(H, f"res_time_{r['bits']}_{r['variant']}.jsonl"), []).append(r)
    else: swp.setdefault(os.path.join(H, f"res_sweep_{r['bits']}_{r['d']}_{r['variant']}.jsonl"), []).append(r)
allrows = [r for d in (sim, tim, swp) for rows in d.values() for r in rows]
solved_ok = True
for r in allrows:
    p, b, rr, P = CURVES[r["bits"]]
    solved_ok &= (r["solved"] == 1 and r["ktrue"] == r["kfound"] and 1 <= r["kfound"] < rr and r["p"] == p and r["r"] == rr)
bad = 0
seen = set()
for r in allrows:   # [k]P == Q exact check, once per (bits, k)
    key = (r["bits"], r["kfound"])
    if key in seen: continue
    seen.add(key); p, b, rr, P = CURVES[r["bits"]]
    Q = mul(r["ktrue"], P, p); bad += mul(r["kfound"], P, p) != Q
res["solves_checked"] = len(allrows); res["distinct_k_checked"] = len(seen); res["all_solved_and_verified"] = bool(solved_ok and bad == 0)
# identical walks across variants / simulator on-off
same = True
for bits in CURVES:
    a = [(r["ktrue"], r["steps"], r["dps"]) for r in sim[os.path.join(H, f"res_sim_{bits}_0.jsonl")]]
    for other in (f"res_sim_{bits}_1.jsonl", f"res_time_{bits}_0.jsonl", f"res_time_{bits}_1.jsonl"):
        same &= a == [(r["ktrue"], r["steps"], r["dps"]) for r in (sim | tim)[os.path.join(H, other)]]
res["walks_identical_across_variants"] = bool(same)
res["solves_per_cell_min"] = min(len(v) for v in list(sim.values()) + list(tim.values()))
# ---- summaries
def mean(v): return sum(v)/len(v)
summ = {}
for bits in CURVES:
    sr = math.sqrt(CURVES[bits][2])
    for v in (0, 1):
        rows = sim[os.path.join(H, f"res_sim_{bits}_{v}.jsonl")]
        dps = mean([r["dps"] for r in rows])
        summ[f"{bits}_{v}"] = dict(steps_over_sqrt_r=round(mean([r["steps"] for r in rows])/sr, 3), dps=round(dps, 1),
            lines_per_dp=round(mean([r["lines"] for r in rows])/dps, 3), l1_miss_per_dp=round(mean([r["l1_miss"] for r in rows])/dps, 3),
            l2_miss_per_dp=round(mean([r["l2_miss"] for r in rows])/dps, 3), l1_miss_over_sqrt_r=round(mean([r["l1_miss"] for r in rows])/sr, 4),
            used_bytes=int(mean([r["used_bytes"] for r in rows])), additions=int(mean([r["steps"] for r in rows])))
res["summary"] = summ
# timing
tr = {}
for l in open(os.path.join(H, "time_reps.txt")):
    b, v, rep, c, w = l.split(); tr.setdefault((int(b), int(v)), []).append(float(c))
res["ns_per_step_median"] = {f"{b}_{v}": round(st.median(x_), 1) for (b, v), x_ in sorted(tr.items())}
res["ns_per_step_range"] = {f"{b}_{v}": [round(min(x_), 1), round(max(x_), 1)] for (b, v), x_ in sorted(tr.items())}
res["blocked_over_naive_time"] = {str(b): round(st.median(tr[(b, 1)])/st.median(tr[(b, 0)]), 3) for b in CURVES}
# sweep: lines per DP and L1 misses vs d
sw = {}
for f, rows in swp.items():
    b, d, v = os.path.basename(f)[len("res_sweep_"):-len(".jsonl")].split("_"); dps = mean([r["dps"] for r in rows]); sr = math.sqrt(CURVES[int(b)][2])
    sw[f"{b}_d{d}_v{v}"] = dict(n=len(rows), dps_over_sqrt_r=round(dps/sr, 4), l1_miss_per_dp=round(mean([r["l1_miss"] for r in rows])/dps, 3), lines_per_dp=round(mean([r["lines"] for r in rows])/dps, 3))
res["sweep"] = sw
res["sweep_min_solves"] = min(v["n"] for v in sw.values())
res["blocked_fewer_lines"] = all(summ[f"{b}_1"]["lines_per_dp"] < summ[f"{b}_0"]["lines_per_dp"] for b in CURVES)
res["ok"] = bool(res["curves_certified"] and res["cache_sim_audited"] and res["all_solved_and_verified"] and res["walks_identical_across_variants"]
                 and res["solves_per_cell_min"] >= 50 and res["sweep_min_solves"] >= 50 and res["blocked_fewer_lines"])
res["seconds"] = round(time.time()-t0, 1); res["no_asymptotic_claim"] = True
print(json.dumps(res, separators=(",", ":")))
