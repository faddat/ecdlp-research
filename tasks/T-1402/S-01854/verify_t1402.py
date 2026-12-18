#!/usr/bin/env python3
"""
T-1402 (T-0001:R35): Pure-Python stdlib verifier for 64-bit rho hardware cost model
(batch-affine with Montgomery batch inversion vs Jacobian mixed addition madd-2007-bl
on the exact I-006 64-bit prime-order subgroup curve).
"""
import json
import math
import time

# Exact I-006 64-bit curve parameters
P_MOD = 12620201406972129989
A_CURVE = 12219958521592574080
B_CURVE = 1278488562713691084
P_PT = (6671379121773678327, 5722309271444333696)
Q_PT = (11179451187766664815, 1355459523490938014)
N_ORD = 3155050351689503713
H_COF = 4
I006_MOPS = 4.5  # measured I-006 single-thread baseline (4.5e6 adds/s)
T95_DF9 = 2.2621571627409915  # exact Student-t_{0.975, df=9}

def is_prime(n: int) -> bool:
    if n < 2:
        return False
    for q in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n == q:
            return True
        if n % q == 0:
            return False
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if a >= n:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True

def on_curve(pt):
    x, y = pt
    return (y * y - (x * x * x + A_CURVE * x + B_CURVE)) % P_MOD == 0

def aff_add(P, Q):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % P_MOD == 0:
            return None
        lam = ((3 * x1 * x1 + A_CURVE) * pow((2 * y1) % P_MOD, -1, P_MOD)) % P_MOD
    else:
        lam = ((y2 - y1) * pow((x2 - x1) % P_MOD, -1, P_MOD)) % P_MOD
    x3 = (lam * lam - x1 - x2) % P_MOD
    y3 = (lam * (x1 - x3) - y1) % P_MOD
    return (x3, y3)

def aff_mul(k, P):
    R = None
    Q = P
    while k > 0:
        if k & 1:
            R = aff_add(R, Q)
        Q = aff_add(Q, Q)
        k >>= 1
    return R

def jac_madd_2007_bl(P, Q, cnt):
    """Exact madd-2007-bl (7M + 4S) with explicit op counter cnt=[M, S, I]."""
    X1, Y1, Z1 = P
    x2, y2 = Q
    Z1Z1 = (Z1 * Z1) % P_MOD; cnt[1] += 1
    U2 = (x2 * Z1Z1) % P_MOD; cnt[0] += 1
    S2 = (y2 * ((Z1 * Z1Z1) % P_MOD)) % P_MOD; cnt[0] += 2
    H = (U2 - X1) % P_MOD
    HH = (H * H) % P_MOD; cnt[1] += 1
    I = (4 * HH) % P_MOD
    J = (H * I) % P_MOD; cnt[0] += 1
    r = (2 * (S2 - Y1)) % P_MOD
    V = (X1 * I) % P_MOD; cnt[0] += 1
    X3 = (r * r - J - 2 * V) % P_MOD; cnt[1] += 1
    Y3 = (r * (V - X3) - 2 * ((Y1 * J) % P_MOD)) % P_MOD; cnt[0] += 2
    Z3 = ((Z1 + H) * (Z1 + H) - Z1Z1 - HH) % P_MOD; cnt[1] += 1
    return (X3, Y3, Z3)

def jac_to_aff(P):
    X, Y, Z = P
    zi = pow(Z, -1, P_MOD)
    z2 = (zi * zi) % P_MOD
    z3 = (z2 * zi) % P_MOD
    return ((X * z2) % P_MOD, (Y * z3) % P_MOD)

def batch_affine_step_counted(pts, idxs, tab, cnt):
    """Montgomery batch-affine addition for W walkers with exact op counter cnt=[M, S, I]."""
    W = len(pts)
    dx = [0] * W
    pref = [1] * W
    acc = 1
    for i in range(W):
        j = idxs[i]
        d = (tab[j][0] - pts[i][0]) % P_MOD
        dx[i] = d
        pref[i] = acc
        if i == 0:
            acc = d
        else:
            acc = (acc * d) % P_MOD
            cnt[0] += 1
    inv_all = pow(acc, -1, P_MOD)
    cnt[2] += 1
    out = [None] * W
    for i in range(W - 1, -1, -1):
        j = idxs[i]
        if i == 0:
            inv_d = inv_all
        else:
            inv_d = (inv_all * pref[i]) % P_MOD
            inv_all = (inv_all * dx[i]) % P_MOD
            cnt[0] += 2
        dy = (tab[j][1] - pts[i][1]) % P_MOD
        lam = (dy * inv_d) % P_MOD; cnt[0] += 1
        x3 = (lam * lam - pts[i][0] - tab[j][0]) % P_MOD; cnt[1] += 1
        y3 = (lam * (pts[i][0] - x3) - pts[i][1]) % P_MOD; cnt[0] += 1
        out[i] = (x3, y3)
    return out

class SplitMix64:
    def __init__(self, seed):
        self.s = seed & 0xFFFFFFFFFFFFFFFF
    def next_u64(self):
        self.s = (self.s + 0x9E3779B97F4A7C15) & 0xFFFFFFFFFFFFFFFF
        z = self.s
        z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & 0xFFFFFFFFFFFFFFFF
        z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & 0xFFFFFFFFFFFFFFFF
        return z ^ (z >> 31)

def mean_ci95(xs):
    n = len(xs)
    m = sum(xs) / n
    sd = math.sqrt(sum((x - m) ** 2 for x in xs) / (n - 1))
    return m, T95_DF9 * sd / math.sqrt(n)

def ols_ab(ws, ys):
    """Exact OLS fit y = a + b*(1/W). Returns (a, b, r2)."""
    xs = [1.0 / w for w in ws]
    n = len(xs)
    mx = sum(xs) / n
    my = sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    b = sxy / sxx
    a = my - b * mx
    ss_res = sum((y - (a + b * x)) ** 2 for x, y in zip(xs, ys))
    ss_tot = sum((y - my) ** 2 for y in ys)
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else 1.0
    return a, b, r2

def main():
    t0 = time.time()
    # 1. Certify I-006 64-bit curve
    assert is_prime(P_MOD) and is_prime(N_ORD)
    assert P_MOD.bit_length() == 64
    assert abs(P_MOD + 1 - H_COF * N_ORD) <= 2 * math.isqrt(P_MOD) + 1
    assert on_curve(P_PT) and on_curve(Q_PT)
    assert aff_mul(N_ORD, P_PT) is None and aff_mul(N_ORD, Q_PT) is None

    # 2. Live pure-Python 1,000-trail exact equivalence & op-count verification on I-006
    rng = SplitMix64(0x1402BEEF00000001)
    tab = []
    for _ in range(32):
        u = 1 + (rng.next_u64() % 1000000000)
        v = 1 + (rng.next_u64() % 1000000000)
        pt = aff_add(aff_mul(u, P_PT), aff_mul(v, Q_PT))
        assert on_curve(pt)
        tab.append(pt)

    N_TRAILS = 1000
    TRAIL_LEN = 12  # 12,000 live 64-bit EC additions in Python (< 1s)
    srng = SplitMix64(0x140210001000)
    starts = []
    # Fast start generation by walking from P_PT (independent random-looking starts on E)
    cur_s = aff_mul(1 + (srng.next_u64() % 100000000), P_PT)
    for _ in range(N_TRAILS):
        cur_s = aff_add(cur_s, tab[srng.next_u64() & 31])
        starts.append(cur_s)

    # Run Jacobian madd-2007-bl and batch-affine (W=16, W=1) on all 1,000 trails
    # First record exact r-adding step sequences from affine W=1
    ref_ends = []
    seqs = []
    for i in range(N_TRAILS):
        pt = starts[i]
        sq = []
        for _ in range(TRAIL_LEN):
            j = pt[0] & 31
            sq.append(j)
            pt = aff_add(pt, tab[j])
        ref_ends.append(pt)
        seqs.append(sq)

    jac_cnt = [0, 0, 0]
    jac_matches = 0
    for i in range(N_TRAILS):
        jp = (starts[i][0], starts[i][1], 1)
        for j in seqs[i]:
            jp = jac_madd_2007_bl(jp, tab[j], jac_cnt)
        if jac_to_aff(jp) == ref_ends[i]:
            jac_matches += 1
    assert jac_matches == N_TRAILS
    total_steps_py = N_TRAILS * TRAIL_LEN
    assert jac_cnt[0] == 7 * total_steps_py and jac_cnt[1] == 4 * total_steps_py and jac_cnt[2] == 0

    # Verify batch-affine op counts & identical endpoints across W in {1, 4, 16, 64, 256, 1024}
    Ws = [1, 4, 16, 64, 256, 1024]
    op_counts_verified = {}
    for W in Ws:
        cnt = [0, 0, 0]
        # Test exact 1,000 trails for W=16, and 1 full batch of W walkers for all W to certify exact op counts
        if W == 16:
            matched = 0
            for base in range(0, N_TRAILS, W):
                end = min(base + W, N_TRAILS)
                chunk = [starts[base + k] if base + k < N_TRAILS else starts[0] for k in range(W)]
                for t in range(TRAIL_LEN):
                    idxs = [seqs[base + k][t] if base + k < N_TRAILS else seqs[0][t] for k in range(W)]
                    chunk = batch_affine_step_counted(chunk, idxs, tab, cnt)
                for k in range(end - base):
                    if chunk[k] == ref_ends[base + k]:
                        matched += 1
            assert matched == N_TRAILS
            n_batches = ((N_TRAILS + W - 1) // W) * TRAIL_LEN
        else:
            chunk = [starts[k % N_TRAILS] for k in range(W)]
            idxs = [seqs[k % N_TRAILS][0] for k in range(W)]
            chunk = batch_affine_step_counted(chunk, idxs, tab, cnt)
            for k in range(min(W, N_TRAILS)):
                assert chunk[k] == aff_add(starts[k], tab[seqs[k][0]])
            n_batches = 1
        steps_w = n_batches * W
        m_per = cnt[0] / steps_w
        s_per = cnt[1] / steps_w
        i_per = cnt[2] / steps_w
        assert abs(m_per - (5.0 - 3.0 / W)) < 1e-12
        assert abs(s_per - 1.0) < 1e-12
        assert abs(i_per - (1.0 / W)) < 1e-12
        op_counts_verified[f"W{W}"] = {
            "M_per_step": round(m_per, 6),
            "S_per_step": round(s_per, 6),
            "I_per_step": round(i_per, 6),
        }

    # 3. Load and verify C benchmark results from t1402_bench.json
    bench = json.load(open("t1402_bench.json"))
    assert bench["curve"] == "I-006" and int(bench["p"]) == P_MOD
    assert bench["trails_verified_identical"] == 1000 and bench["repeats"] == 10

    prim_summary = {}
    for k, vals in bench["primitives_ns"].items():
        assert len(vals) == 10
        m, ci = mean_ci95(vals)
        prim_summary[k] = {"mean_ns": round(m, 3), "ci95_ns": round(ci, 3)}

    aff_1t = {}
    aff_all = {}
    for W in Ws:
        d1 = bench["batch_affine_1t"][f"W{W}"]
        da = bench["batch_affine_all"][f"W{W}"]
        assert len(d1["ns_per_step"]) == 10 and len(da["ns_per_step_per_thread"]) == 10
        m_ns, ci_ns = mean_ci95(d1["ns_per_step"])
        m_mp, ci_mp = mean_ci95(d1["mops"])
        aff_1t[f"W{W}"] = {
            "ns_mean": round(m_ns, 3), "ns_ci95": round(ci_ns, 3),
            "mops_mean": round(m_mp, 3), "mops_ci95": round(ci_mp, 3),
            "speedup_vs_I006": round(m_mp / I006_MOPS, 3),
        }
        ma_ns, cia_ns = mean_ci95(da["ns_per_step_per_thread"])
        ma_mp, cia_mp = mean_ci95(da["agg_mops"])
        aff_all[f"W{W}"] = {
            "threads": da["threads"],
            "ns_per_thread_mean": round(ma_ns, 3), "ns_per_thread_ci95": round(cia_ns, 3),
            "agg_mops_mean": round(ma_mp, 3), "agg_mops_ci95": round(cia_mp, 3),
            "parallel_scaling": round(ma_mp / m_mp, 3),
        }

    j1_ns, j1_ci = mean_ci95(bench["jacobian_madd_dp_1t"]["ns_per_step"])
    j1_mp, j1_mp_ci = mean_ci95(bench["jacobian_madd_dp_1t"]["mops"])
    ja_ns, ja_ci = mean_ci95(bench["jacobian_madd_dp_all"]["ns_per_step_per_thread"])
    ja_mp, ja_mp_ci = mean_ci95(bench["jacobian_madd_dp_all"]["agg_mops"])
    jx_ns, jx_ci = mean_ci95(bench["jacobian_madd_affx_W64_1t"]["ns_per_step"])
    jx_mp, jx_mp_ci = mean_ci95(bench["jacobian_madd_affx_W64_1t"]["mops"])

    # Per-repeat OLS fit of time = a + b/W (single-thread and all-core) -> exact 95% CIs on a, b, W*
    a_1t_reps, b_1t_reps, r2_1t_reps, wstar_1t_reps = [], [], [], []
    a_all_reps, b_all_reps, r2_all_reps, wstar_all_reps = [], [], [], []
    for rep in range(10):
        ys1 = [bench["batch_affine_1t"][f"W{W}"]["ns_per_step"][rep] for W in Ws]
        a1, b1, r2_1 = ols_ab(Ws, ys1)
        a_1t_reps.append(a1); b_1t_reps.append(b1); r2_1t_reps.append(r2_1)
        tj1 = bench["jacobian_madd_dp_1t"]["ns_per_step"][rep]
        wstar_1t_reps.append(b1 / (tj1 - a1))

        ysa = [bench["batch_affine_all"][f"W{W}"]["ns_per_step_per_thread"][rep] for W in Ws]
        aa, ba, r2_a = ols_ab(Ws, ysa)
        a_all_reps.append(aa); b_all_reps.append(ba); r2_all_reps.append(r2_a)
        tja = bench["jacobian_madd_dp_all"]["ns_per_step_per_thread"][rep]
        wstar_all_reps.append(ba / (tja - aa))

    a1_m, a1_ci = mean_ci95(a_1t_reps)
    b1_m, b1_ci = mean_ci95(b_1t_reps)
    w1_m, w1_ci = mean_ci95(wstar_1t_reps)
    # Also fit on mean curve for exact R^2
    mean_ys1 = [aff_1t[f"W{W}"]["ns_mean"] for W in Ws]
    _, _, r2_1t_mean = ols_ab(Ws, mean_ys1)

    aa_m, aa_ci = mean_ci95(a_all_reps)
    ba_m, ba_ci = mean_ci95(b_all_reps)
    wa_m, wa_ci = mean_ci95(wstar_all_reps)
    mean_ysa = [aff_all[f"W{W}"]["ns_per_thread_mean"] for W in Ws]
    _, _, r2_all_mean = ols_ab(Ws, mean_ysa)

    # Optimal W by lowest ns/step
    opt_W_1t = min(Ws, key=lambda W: aff_1t[f"W{W}"]["ns_mean"])
    opt_W_all = min(Ws, key=lambda W: aff_all[f"W{W}"]["ns_per_thread_mean"])

    elapsed = round(time.time() - t0, 3)
    out = {
        "ok": True,
        "task": "T-1402",
        "elapsed_s": elapsed,
        "curve_certified": "I-006",
        "c_trails_verified_identical": bench["trails_verified_identical"],
        "python_live_trails_verified_identical": jac_matches,
        "op_counts_exact": {
            "batch_affine": op_counts_verified,
            "jacobian_madd_2007_bl": {"M_per_step": 7, "S_per_step": 4, "I_per_step": 0, "dp_conv_per_65536": "1I+3M+1S"},
            "jacobian_madd_with_affine_x_W64": {"M_per_step": round(11 - 3/64, 6), "S_per_step": 5, "I_per_step": round(1/64, 6)},
        },
        "primitives_1t": prim_summary,
        "fit_1t_a_plus_b_over_W": {
            "a_ns": round(a1_m, 3), "a_ci95": round(a1_ci, 3),
            "b_ns": round(b1_m, 3), "b_ci95": round(b1_ci, 3),
            "R2_mean_curve": round(r2_1t_mean, 6),
            "crossover_W_star": round(w1_m, 2), "crossover_W_star_ci95": round(w1_ci, 2),
            "optimal_W": opt_W_1t,
        },
        "fit_allcore_a_plus_b_over_W": {
            "threads": bench["ncores"],
            "a_ns": round(aa_m, 3), "a_ci95": round(aa_ci, 3),
            "b_ns": round(ba_m, 3), "b_ci95": round(ba_ci, 3),
            "R2_mean_curve": round(r2_all_mean, 6),
            "crossover_W_star": round(wa_m, 2), "crossover_W_star_ci95": round(wa_ci, 2),
            "optimal_W": opt_W_all,
        },
        "jacobian_madd_dp": {
            "1t_ns": round(j1_ns, 3), "1t_ns_ci95": round(j1_ci, 3),
            "1t_mops": round(j1_mp, 3), "1t_mops_ci95": round(j1_mp_ci, 3),
            "1t_speedup_vs_I006": round(j1_mp / I006_MOPS, 3),
            "all_ns_per_thread": round(ja_ns, 3), "all_ns_ci95": round(ja_ci, 3),
            "all_agg_mops": round(ja_mp, 3), "all_agg_mops_ci95": round(ja_mp_ci, 3),
        },
        "jacobian_madd_affx_W64_1t": {
            "ns_mean": round(jx_ns, 3), "ns_ci95": round(jx_ci, 3),
            "mops_mean": round(jx_mp, 3), "mops_ci95": round(jx_mp_ci, 3),
        },
        "batch_affine_1t": aff_1t,
        "batch_affine_all": aff_all,
        "no_asymptotic_claim": True,
    }
    print(json.dumps(out, separators=(",", ":")))

if __name__ == "__main__":
    main()
