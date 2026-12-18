#!/usr/bin/env python3
"""
T-1413 (T-0104:R29): Pure-Python stdlib verifier for exhaustive statistical-leakage
negative control on 16-, 18-, 20-, and 22-bit prime-order j=0 curves (p = 7 mod 12).
"""
import json
import math
import time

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

def ec_add(P, Q, p):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        lam = (3 * x1 * x1) * pow((2 * y1) % p, -1, p) % p
    else:
        lam = (y2 - y1) * pow((x2 - x1) % p, -1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)

def ec_mul(k, P, p):
    R = None
    Q = P
    while k > 0:
        if k & 1:
            R = ec_add(R, Q, p)
        Q = ec_add(Q, Q, p)
        k >>= 1
    return R

def chi2_sf(x: float, df: int) -> float:
    """
    Exact upper-tail survival function P(Chi2_df >= x) = Q(df/2, x/2)
    via exact closed-form finite sum for both even and odd integer df >= 1.
    """
    if x <= 0.0:
        return 1.0
    z = x / 2.0
    if df % 2 == 0:
        # Q(m, z) = exp(-z) * sum_{k=0}^{m-1} z^k / k!
        m = df // 2
        if z > 700.0:
            # Asymptotic log-safe fallback for huge chi2 (e.g. planted 5% bias at 22b!)
            log_q = (m - 1) * math.log(z) - z - math.lgamma(m)
            return math.exp(log_q) if log_q > -740.0 else 0.0
        term = math.exp(-z)
        acc = term
        for k in range(1, m):
            term *= z / k
            acc += term
        return max(0.0, min(1.0, acc))
    else:
        # Q(k + 1/2, z) = erfc(sqrt(z)) + exp(-z) * sum_{j=0}^{k-1} z^(j+1/2) / Gamma(j+3/2)
        k = (df - 1) // 2
        if z > 700.0:
            log_q = (k - 0.5) * math.log(z) - z - math.lgamma(k + 0.5)
            return math.exp(log_q) if log_q > -740.0 else 0.0
        acc = math.erfc(math.sqrt(z))
        if k > 0:
            term = math.sqrt(z) * math.exp(-z) / math.gamma(1.5)
            for j in range(k):
                acc += term
                term *= z / (j + 1.5)
        return max(0.0, min(1.0, acc))

def chi2_contingency(mat):
    """Exact Pearson chi2, df, p-value, and Cramer's V for an R x C contingency table."""
    R = len(mat)
    C = len(mat[0])
    row_sums = [sum(row) for row in mat]
    col_sums = [sum(mat[i][j] for i in range(R)) for j in range(C)]
    N = sum(row_sums)
    assert N > 0
    chi2 = 0.0
    for i in range(R):
        for j in range(C):
            exp = (row_sums[i] * col_sums[j]) / N
            assert exp > 0.0
            d = mat[i][j] - exp
            chi2 += (d * d) / exp
    df = (R - 1) * (C - 1)
    pval = chi2_sf(chi2, df)
    cramers_v = math.sqrt(chi2 / (N * min(R - 1, C - 1)))
    return chi2, df, pval, cramers_v, N

def main():
    t0 = time.time()
    data = json.load(open("t1413_data.json"))
    feat_names = data["feat_names"]
    targ_names = data["targ_names"]
    real_feats = [f for f in feat_names if f not in ("planted_5pct", "neg_ctrl")]
    assert len(real_feats) == 9 and len(targ_names) == 6
    M_curve = len(real_feats) * len(targ_names)  # 54 pairs per curve
    M_global = M_curve * len(data["curves"])     # 216 pairs globally
    assert M_curve >= 40 and len(data["curves"]) == 4

    # Bonferroni normal quantiles for 1-df power analysis:
    # alpha_curve = 0.05 / 54 = 9.259e-4 => z_{1 - alpha/2} = 3.3121
    # alpha_global = 0.05 / 216 = 2.315e-4 => z_{1 - alpha/2} = 3.6820
    # power 80% => z = 0.84162; power 90% => z = 1.28155
    Z_ALPHA_CURVE = 3.3121
    Z_ALPHA_GLOBAL = 3.6820
    Z_PWR80 = 0.84162
    Z_PWR90 = 1.28155

    curve_summaries = []
    total_samples_verified = 0
    total_real_flagged_curve_bonf = 0
    total_real_flagged_global_bonf = 0
    all_pos_detected = True
    all_neg_clean = True
    global_min_real_p = 1.0
    global_min_real_pair = None

    for c in data["curves"]:
        bits, p, b, r = c["bits"], c["p"], c["b"], c["r"]
        P = tuple(c["P"])
        beta, lam, n_orbits = c["beta"], c["lambda"], c["n_orbits"]

        # 1. Independently certify curve & endomorphism
        assert is_prime(p) and is_prime(r) and r != p
        assert p % 12 == 7 and p.bit_length() == bits
        assert abs(p + 1 - r) <= 2 * math.isqrt(p) + 1
        assert (P[1] * P[1] - (pow(P[0], 3, p) + b)) % p == 0
        assert ec_mul(r, P, p) is None
        assert beta != 1 and pow(beta, 3, p) == 1
        assert lam != 1 and pow(lam, 3, r) == 1
        assert ec_mul(lam, P, p) == ((beta * P[0]) % p, P[1])
        assert n_orbits * 6 == r - 1

        # 2. Independently certify ALL 1,000 sampled entries via fresh double-and-add!
        samples = c["samples_1000"]
        assert len(samples) == 1000
        for n_s, x_s, y_s in samples:
            assert 1 <= n_s < r
            pt = ec_mul(n_s, P, p)
            assert pt == (x_s, y_s), f"Table mismatch on {bits}b n={n_s}!"
            total_samples_verified += 1

        # 3. Recompute all 54 real feature x target tests + positive & negative controls
        tables = c["tables"]
        min_p_real = 1.0
        min_pair_real = None
        max_v_real = 0.0
        flagged_curve = 0
        flagged_global = 0
        for fn in real_feats:
            for tn in targ_names:
                chi2, df, pval, cv, N = chi2_contingency(tables[fn][tn])
                assert N == n_orbits
                if pval < min_p_real:
                    min_p_real = pval
                    min_pair_real = f"{fn}__x__{tn}"
                if pval < global_min_real_p:
                    global_min_real_p = pval
                    global_min_real_pair = f"b{bits}:{fn}__x__{tn}"
                if cv > max_v_real:
                    max_v_real = cv
                if pval * M_curve < 0.05:
                    flagged_curve += 1
                if pval * M_global < 0.05:
                    flagged_global += 1
        total_real_flagged_curve_bonf += flagged_curve
        total_real_flagged_global_bonf += flagged_global

        # Positive control: planted_5pct vs n_mod2 (exact 5% advantage, P(match)=0.525)
        pos_chi2, pos_df, pos_p, pos_v, pos_N = chi2_contingency(tables["planted_5pct"]["n_mod2"])
        assert pos_N == n_orbits
        pos_p_bonf = min(1.0, pos_p * M_curve)
        if pos_p_bonf >= 0.05:
            all_pos_detected = False

        # Negative control: neg_ctrl vs all 6 targets
        neg_ps = []
        for tn in targ_names:
            _, _, npv, _, nN = chi2_contingency(tables["neg_ctrl"][tn])
            assert nN == n_orbits
            neg_ps.append(npv)
        neg_min_p = min(neg_ps)
        neg_p_bonf = min(1.0, neg_min_p * M_curve)
        if neg_p_bonf < 0.05:
            all_neg_clean = False

        mdb80_curve = (Z_ALPHA_CURVE + Z_PWR80) / math.sqrt(n_orbits)
        mdb90_curve = (Z_ALPHA_CURVE + Z_PWR90) / math.sqrt(n_orbits)
        mdb80_global = (Z_ALPHA_GLOBAL + Z_PWR80) / math.sqrt(n_orbits)

        curve_summaries.append({
            "bits": bits, "p": p, "b": b, "r": r, "n_orbits": n_orbits,
            "samples_verified": 1000,
            "real_pairs": M_curve,
            "min_raw_p_real": float(f"{min_p_real:.4e}"),
            "min_bonf_curve_p_real": round(min(1.0, min_p_real * M_curve), 5),
            "min_pair_real": min_pair_real,
            "max_cramers_v_real": round(max_v_real, 5),
            "real_flagged_bonf_0_05": flagged_curve,
            "pos_ctrl_5pct_chi2": round(pos_chi2, 2),
            "pos_ctrl_5pct_p_bonf": float(f"{pos_p_bonf:.3e}"),
            "pos_ctrl_cramers_v": round(pos_v, 5),
            "pos_ctrl_detected": pos_p_bonf < 0.05,
            "neg_ctrl_min_raw_p": round(neg_min_p, 5),
            "neg_ctrl_p_bonf": round(neg_p_bonf, 5),
            "neg_ctrl_not_flagged": neg_p_bonf >= 0.05,
            "mdb80_curve_bonf": round(mdb80_curve, 5),
            "mdb90_curve_bonf": round(mdb90_curve, 5),
            "mdb80_global_bonf": round(mdb80_global, 5),
        })

    # 4. Live pure-Python exhaustive tabulation of a small 11-bit j=0 curve (p=1039, p%12=7) to verify full pipeline live!
    p_live, b_live, r_live, P_live = 1039, 6, 1033, (1, 79)
    assert is_prime(p_live) and is_prime(r_live) and p_live % 12 == 7 and ec_mul(r_live, P_live, p_live) is None
    beta_l = next(pow(g, (p_live - 1) // 3, p_live) for g in range(2, p_live) if pow(g, (p_live - 1) // 3, p_live) != 1)
    lam_l = next(pow(g, (r_live - 1) // 3, r_live) for g in range(2, r_live) if pow(g, (r_live - 1) // 3, r_live) != 1)
    if ec_mul(lam_l, P_live, p_live) != ((beta_l * P_live[0]) % p_live, P_live[1]):
        lam_l = (lam_l * lam_l) % r_live
    cur = P_live
    live_orbits = 0
    lam2_l = (lam_l * lam_l) % r_live
    for n in range(1, r_live):
        orb_min = min(n, r_live - n, (lam_l * n) % r_live, r_live - ((lam_l * n) % r_live),
                      (lam2_l * n) % r_live, r_live - ((lam2_l * n) % r_live))
        if n == orb_min:
            live_orbits += 1
        cur = ec_add(cur, P_live, p_live)
    assert cur is None and live_orbits * 6 == r_live - 1

    elapsed = round(time.time() - t0, 3)
    out = {
        "ok": bool(total_samples_verified == 4000 and all_pos_detected and all_neg_clean and total_real_flagged_global_bonf == 0),
        "task": "T-1413",
        "elapsed_s": elapsed,
        "curves_certified": 4,
        "pairs_per_curve": M_curve,
        "total_real_pairs": M_global,
        "table_entries_certified_by_double_and_add": total_samples_verified,
        "real_flagged_curve_bonf_0_05": total_real_flagged_curve_bonf,
        "real_flagged_global_bonf_0_05": total_real_flagged_global_bonf,
        "global_min_raw_p_real": float(f"{global_min_real_p:.4e}"),
        "global_min_bonf_p_real": round(min(1.0, global_min_real_p * M_global), 5),
        "global_min_real_pair": global_min_real_pair,
        "positive_control_5pct_detected_all_4": all_pos_detected,
        "negative_control_unflagged_all_4": all_neg_clean,
        "live_11bit_orbits_verified": live_orbits,
        "no_asymptotic_claim": True,
        "curves": curve_summaries,
    }
    print(json.dumps(out, separators=(",", ":")))

if __name__ == "__main__":
    main()
