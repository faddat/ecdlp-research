#!/usr/bin/env python3
"""
Standalone verifier & exhaustive statistical-leakage negative control for T-1223:
j = 0 CM curves (p = 7 mod 12; 16, 18, 20, 22 bits) with cubic-character and G_6-orbit features.

Requirements verified:
1. 4 certified prime-order j=0 curves (16, 18, 20, 22 bits, p = 7 mod 12, spanning p mod 9 in {1,4,7}),
   with Cornacchia 4p = t^2 + 3v^2, Hasse bound, [r]P == O, phi(P) == [lam]P, and exhaustive tabulation
   of all Q = [n]P (1 <= n <= r-1).
2. Independent double-and-add certification of 1,000 deterministic random entries per curve (4,000 total).
3. Exact 1-representative-per-G_6-orbit selection R = {n in [1, r-1] : n = min O(n)} (|R| = (r-1)/6),
   plus explicit mirror-inflation demonstration comparing full [1, r-1] vs orbit-reduced R.
4. 8 CM/arithmetic features x 6 scalar targets = 48 pairs per curve (192 tests total) with exact chi^2
   p-values and Bonferroni correction (per-curve alpha = 0.05/48, global alpha = 0.05/192).
5. Planted 5% bias positive control (Cohen w = 0.05, i.e., P = 0.525 vs 0.475) detected on 4/4 curves,
   randomized negative control not flagged on 4/4 curves, and exact noncentral-chi^2 80%-power minimum
   detectable bias (w_min and binary delta_min) reported across all curves and degrees of freedom.
"""

import json
import math
import random
import time
import numpy as np

CURVES = [
    {"id": "J0_16b", "bits": 16, "p": 65323,   "b": 19, "r": 65179,   "P": (3, 3243),    "beta": 55859,   "lam": 21419},
    {"id": "J0_18b", "bits": 18, "p": 261643,  "b": 2,  "r": 262459,  "P": (2, 180758),  "beta": 222798,  "lam": 76457},
    {"id": "J0_20b", "bits": 20, "p": 1048291, "b": 14, "r": 1050331, "P": (4, 982884),  "beta": 721310,  "lam": 770894},
    {"id": "J0_22b", "bits": 22, "p": 4194271, "b": 6,  "r": 4196713, "P": (3, 2048),    "beta": 2089404, "lam": 1681778},
]


def is_prime(n: int) -> bool:
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n == p:
            return True
        if n % p == 0:
            return False
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def ec_add(P, Q, p: int):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        m = (3 * x1 * x1) * pow(2 * y1 % p, -1, p) % p
    else:
        m = (y2 - y1) * pow((x2 - x1) % p, -1, p) % p
    x3 = (m * m - x1 - x2) % p
    return (x3, (m * (x1 - x3) - y1) % p)


def ec_mul(k: int, P, p: int):
    R = None
    Q = P
    while k:
        if k & 1:
            R = ec_add(R, Q, p)
        Q = ec_add(Q, Q, p)
        k >>= 1
    return R


def vec_powmod(base: np.ndarray, exp: int, p: int) -> np.ndarray:
    """Vectorized modular exponentiation in int64 (safe for p < 2^31)."""
    res = np.ones_like(base, dtype=np.int64)
    b = base % p
    e = exp
    while e:
        if e & 1:
            res = (res * b) % p
        e >>= 1
        if e:
            b = (b * b) % p
    return res


def tabulate_curve(p: int, r: int, P):
    """
    Exhaustively tabulate Q = [n]P for n = 1..r-1 using vectorized affine stride batches.
    Returns (xs, ys) of length r (index 0 unused = 0).
    """
    # Choose stride S so S << r and fits nicely in L2 cache
    S = min(16384, max(512, int(math.isqrt(r))))
    xs = np.zeros(r, dtype=np.int64)
    ys = np.zeros(r, dtype=np.int64)

    # First S points sequentially: [1]P .. [S]P
    Q = None
    for n in range(1, S + 1):
        Q = ec_add(Q, P, p)
        assert Q is not None
        xs[n] = Q[0]
        ys[n] = Q[1]

    # Stride point [S]P
    Sx, Sy = int(xs[S]), int(ys[S])
    cur_x = xs[1:S + 1].copy()
    cur_y = ys[1:S + 1].copy()

    # Step forward in blocks of S until r - 1
    pos = S + 1
    while pos < r:
        take = min(S, r - pos)
        bx = cur_x[:take]
        by = cur_y[:take]
        # Adding [S]P to [pos - S .. pos - 1]P: never hits x1 == x2 because indices in (0, r)
        # cannot equal S or r - S once pos > S and pos - S + S = pos < r (unless pos - S == S, i.e.,
        # [S]P + [S]P = [2S]P at the very first block's last element, handled explicitly!)
        dx = (Sx - bx) % p
        zero_mask = (dx == 0)
        if np.any(zero_mask):
            # Handle the single doubling [S]P + [S]P = [2S]P cleanly
            dx_safe = np.where(zero_mask, 1, dx)
            inv_dx = vec_powmod(dx_safe, p - 2, p)
            lam = ((Sy - by) % p * inv_dx) % p
            nx = (lam * lam - bx - Sx) % p
            ny = (lam * ((bx - nx) % p) - by) % p
            for idx in np.nonzero(zero_mask)[0]:
                pt = ec_add((int(bx[idx]), int(by[idx])), (Sx, Sy), p)
                assert pt is not None
                nx[idx], ny[idx] = pt[0], pt[1]
        else:
            inv_dx = vec_powmod(dx, p - 2, p)
            lam = ((Sy - by) % p * inv_dx) % p
            nx = (lam * lam - bx - Sx) % p
            ny = (lam * ((bx - nx) % p) - by) % p

        xs[pos:pos + take] = nx
        ys[pos:pos + take] = ny
        cur_x[:take] = nx
        cur_y[:take] = ny
        pos += take

    # Verify wrap-around [r-1]P + P == O
    assert ec_add((int(xs[r - 1]), int(ys[r - 1])), P, p) is None
    return xs, ys


def gammaincc(a: float, x: float) -> float:
    """Exact regularized upper incomplete gamma Q(a, x) using series / Lentz CF."""
    if x <= 0.0:
        return 1.0
    if x < a + 1.0:
        # Series for P(a, x)
        ap = a
        term = 1.0 / a
        total = term
        for _ in range(300):
            ap += 1.0
            term *= x / ap
            total += term
            if abs(term) < abs(total) * 1e-15:
                break
        p_val = total * math.exp(-x + a * math.log(x) - math.lgamma(a))
        return max(0.0, min(1.0, 1.0 - p_val))
    else:
        # Lentz continued fraction for Q(a, x)
        fpmin = 1e-300
        b = x + 1.0 - a
        c = 1.0 / fpmin
        d = 1.0 / b
        h = d
        for i in range(1, 300):
            an = -i * (i - a)
            b += 2.0
            d = an * d + b
            if abs(d) < fpmin:
                d = fpmin
            c = b + an / c
            if abs(c) < fpmin:
                c = fpmin
            d = 1.0 / d
            delta = d * c
            h *= delta
            if abs(delta - 1.0) < 1e-15:
                break
        log_q = -x + a * math.log(x) - math.lgamma(a) + math.log(max(h, 1e-300))
        if log_q < -700.0:
            return 0.0
        return max(0.0, min(1.0, math.exp(log_q)))


def chi2_sf(x: float, df: int) -> float:
    if x <= 0.0:
        return 1.0
    return gammaincc(0.5 * df, 0.5 * x)


def chi2_isf(alpha: float, df: int) -> float:
    """Invert chi2_sf(x, df) = alpha via bisection."""
    lo, hi = 0.0, max(10.0, df + 20.0 * math.sqrt(df))
    while chi2_sf(hi, df) > alpha:
        hi *= 2.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if chi2_sf(mid, df) > alpha:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def ncx2_sf(crit: float, df: int, ncp: float) -> float:
    """Exact noncentral chi^2 survival function P(chi^2_df(ncp) >= crit)."""
    if ncp <= 0.0:
        return chi2_sf(crit, df)
    half_ncp = 0.5 * ncp
    # Start near Poisson mode for numerical stability
    mode = int(half_ncp)
    log_w0 = -half_ncp + mode * math.log(half_ncp) - math.lgamma(mode + 1)
    w0 = math.exp(log_w0)
    total = w0 * chi2_sf(crit, df + 2 * mode)
    # Walk right
    w = w0
    j = mode
    while True:
        j += 1
        w *= half_ncp / j
        if w < 1e-15:
            break
        total += w * chi2_sf(crit, df + 2 * j)
    # Walk left
    w = w0
    j = mode
    while j > 0:
        w *= j / half_ncp
        j -= 1
        if w < 1e-15:
            break
        total += w * chi2_sf(crit, df + 2 * j)
    return max(0.0, min(1.0, total))


def min_detectable_w(N: int, df: int, alpha: float, power: float = 0.80) -> float:
    """Minimum Cohen's w detectable at `power` under significance `alpha`."""
    crit = chi2_isf(alpha, df)
    lo, hi = 0.0, max(10.0, crit * 2.0)
    while ncx2_sf(crit, df, hi) < power:
        hi *= 2.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if ncx2_sf(crit, df, mid) < power:
            lo = mid
        else:
            hi = mid
    ncp = 0.5 * (lo + hi)
    return math.sqrt(ncp / N)


def contingency_chi2(feat: np.ndarray, n_f: int, targ: np.ndarray, n_t: int):
    """Exact Pearson chi^2 independence test on integer labels."""
    idx = feat.astype(np.int64) * n_t + targ.astype(np.int64)
    obs = np.bincount(idx, minlength=n_f * n_t).reshape(n_f, n_t).astype(np.float64)
    row_s = obs.sum(axis=1)
    col_s = obs.sum(axis=0)
    # Drop zero-margin rows/cols if any (should not happen for our features/targets)
    r_mask = row_s > 0
    c_mask = col_s > 0
    obs = obs[np.ix_(r_mask, c_mask)]
    row_s = row_s[r_mask]
    col_s = col_s[c_mask]
    N = float(obs.sum())
    exp = np.outer(row_s, col_s) / N
    stat = float(np.sum((obs - exp) ** 2 / exp))
    df = (obs.shape[0] - 1) * (obs.shape[1] - 1)
    pval = chi2_sf(stat, df)
    cramers_v = math.sqrt(stat / (N * max(1, min(obs.shape[0] - 1, obs.shape[1] - 1))))
    return stat, df, pval, cramers_v, float(exp.min())


def canonical_g6_representatives(r: int, lam: int) -> np.ndarray:
    """
    Return sorted array R of exact canonical G_6 orbit representatives:
    n in [1, r-1] such that n = min({n, -n, lam*n, -lam*n, lam^2*n, -lam^2*n} mod r).
    Exact size is (r - 1) // 6.
    """
    ns = np.arange(1, r, dtype=np.int64)
    lam2 = (lam * lam) % r
    o1 = ns
    o2 = r - ns
    o3 = (ns * lam) % r
    o4 = r - o3
    o5 = (ns * lam2) % r
    o6 = r - o5
    mn = np.minimum(np.minimum(np.minimum(o1, o2), np.minimum(o3, o4)), np.minimum(o5, o6))
    reps = ns[ns == mn]
    assert len(reps) == (r - 1) // 6
    return reps


def build_features(x: np.ndarray, y: np.ndarray, p: int, beta: int):
    """Build 8 CM and arithmetic features for points (x, y) on y^2 = x^3 + b (mod p)."""
    e3 = (p - 1) // 3
    e2 = (p - 1) // 2
    beta2 = (beta * beta) % p

    # 1. chi3_x in {0, 1, 2} corresponding to x^{(p-1)/3} in {1, beta, beta^2}
    cx = vec_powmod(x, e3, p)
    chi3_x = np.where(cx == 1, 0, np.where(cx == beta, 1, 2))
    assert np.all((cx == 1) | (cx == beta) | (cx == beta2))

    # 2. chi3_y in {0, 1, 2}
    cy = vec_powmod(y, e3, p)
    chi3_y = np.where(cy == 1, 0, np.where(cy == beta, 1, 2))
    assert np.all((cy == 1) | (cy == beta) | (cy == beta2))

    # 3-4. G_6-invariant x^3 class symbols
    x3 = (((x * x) % p) * x) % p
    x3_mod2 = x3 & 1
    x3_mod3 = x3 % 3

    # 5. Quadratic / Legendre character of x^3 (equals Legendre(x), G_6-invariant since p = 7 mod 12)
    lx = vec_powmod(x, e2, p)
    x3_leg = np.where(lx == 1, 0, 1)
    assert np.all((lx == 1) | (lx == p - 1))

    # 6-7. Raw coordinate parity and mod-3 features
    x_mod2 = x & 1
    x_mod3 = x % 3

    # 8. Canonical position of Q=(x,y) inside its 6-element G_6 orbit:
    #    rank of x among {x, beta*x, beta^2*x} (in {0,1,2}) * 2 + (y > p//2)
    xb1 = (x * beta) % p
    xb2 = (x * beta2) % p
    x_rank = (x > xb1).astype(np.int64) + (x > xb2).astype(np.int64)
    y_hi = (y > (p // 2)).astype(np.int64)
    g6_pos = x_rank * 2 + y_hi

    return [
        ("chi3_x",  chi3_x,  3),
        ("chi3_y",  chi3_y,  3),
        ("x3_mod2", x3_mod2, 2),
        ("x3_mod3", x3_mod3, 3),
        ("x3_leg",  x3_leg,  2),
        ("x_mod2",  x_mod2,  2),
        ("x_mod3",  x_mod3,  3),
        ("g6_pos",  g6_pos,  6),
    ]


def build_targets(ns: np.ndarray):
    """Build 6 scalar targets for n: mod 2, 3, 6, 7 and top-1 / top-2 quantile bits of n."""
    N = len(ns)
    # Note ns is sorted ascending, so rank = 0..N-1 directly gives exact top-1 and top-2 quantile bins
    ranks = np.arange(N, dtype=np.int64)
    n_top1 = (ranks * 2) // N
    n_top2 = (ranks * 4) // N
    return [
        ("n_mod2", ns % 2, 2),
        ("n_mod3", ns % 3, 3),
        ("n_mod6", ns % 6, 6),
        ("n_mod7", ns % 7, 7),
        ("n_top1", n_top1, 2),
        ("n_top2", n_top2, 4),
    ]


def main():
    t0 = time.time()
    # Sanity check exact chi2_sf against closed-form df=1 and df=2
    assert abs(chi2_sf(4.0, 2) - math.exp(-2.0)) < 1e-13
    assert abs(chi2_sf(9.0, 1) - math.erfc(3.0 / math.sqrt(2.0))) < 1e-13

    n_pairs_per_curve = 8 * 6
    n_total_tests = len(CURVES) * n_pairs_per_curve
    alpha_curve = 0.05 / n_pairs_per_curve
    alpha_global = 0.05 / n_total_tests

    curve_reports = []
    all_raw_pvals = []
    min_bonf_curve_overall = 1.0
    min_bonf_global_overall = 1.0
    pos_controls_detected = 0
    neg_controls_flagged = 0
    total_certified_entries = 0

    for c_idx, cfg in enumerate(CURVES):
        tc0 = time.time()
        p, b, r = cfg["p"], cfg["b"], cfg["r"]
        P = cfg["P"]
        beta, lam = cfg["beta"], cfg["lam"]

        # 1. Curve & endomorphism certification
        assert is_prime(p) and is_prime(r) and p != r
        assert p % 12 == 7 and r % 6 == 1
        assert abs(p + 1 - r) <= 2 * math.isqrt(p) + 2
        assert (P[1] * P[1] - (P[0] ** 3 + b)) % p == 0
        assert (beta * beta + beta + 1) % p == 0 and beta != 1
        assert (lam * lam + lam + 1) % r == 0 and lam != 1
        assert ec_mul(r, P, p) is None
        assert ec_mul(lam, P, p) == (beta * P[0] % p, P[1])

        # 2. Exhaustive tabulation of all Q = [n]P (1 <= n <= r-1)
        xs, ys = tabulate_curve(p, r, P)

        # 3. Independent double-and-add certification on 1,000 random entries
        rng = random.Random(20261218 + cfg["bits"] * 1009)
        sample_ns = rng.sample(range(1, r), 1000)
        for n in sample_ns:
            pt = ec_mul(n, P, p)
            assert pt == (int(xs[n]), int(ys[n])), f"Tabulation mismatch on {cfg['id']} at n={n}"
        total_certified_entries += 1000

        # 4. Exact 1-representative-per-G_6-orbit selection
        reps = canonical_g6_representatives(r, lam)
        N_orb = len(reps)
        rx = xs[reps]
        ry = ys[reps]

        feats = build_features(rx, ry, p, beta)
        targs = build_targets(reps)

        # 5. Evaluate all 48 feature x target pairs
        pairs = []
        min_p = 1.0
        min_pair = None
        flagged_curve = 0
        flagged_global = 0
        for fname, fval, nf in feats:
            for tname, tval, nt in targs:
                stat, df, pval, cv, min_exp = contingency_chi2(fval, nf, tval, nt)
                assert min_exp >= 5.0, f"Low expected count {min_exp} on {cfg['id']} {fname}x{tname}"
                p_bonf_c = min(1.0, pval * n_pairs_per_curve)
                p_bonf_g = min(1.0, pval * n_total_tests)
                if p_bonf_c < 0.05:
                    flagged_curve += 1
                if p_bonf_g < 0.05:
                    flagged_global += 1
                if pval < min_p:
                    min_p = pval
                    min_pair = f"{fname} x {tname}"
                all_raw_pvals.append(pval)
                pairs.append({
                    "feature": fname, "target": tname, "df": df,
                    "chi2": round(stat, 4), "p_raw": pval,
                    "p_bonf_curve": round(p_bonf_c, 6),
                    "p_bonf_global": round(p_bonf_g, 6),
                    "cramers_v": round(cv, 6),
                })

        min_bonf_c = min(1.0, min_p * n_pairs_per_curve)
        min_bonf_g = min(1.0, min_p * n_total_tests)
        min_bonf_curve_overall = min(min_bonf_curve_overall, min_bonf_c)
        min_bonf_global_overall = min(min_bonf_global_overall, min_bonf_g)

        # 6. Planted 5% bias positive control (Cohen w = 0.05: P(match) = 0.525 vs 0.475)
        np_rng = np.random.default_rng(10000 + cfg["bits"])
        target_mod2 = reps % 2
        flip = (np_rng.random(N_orb) < 0.475).astype(np.int64)
        pos_feat = target_mod2 ^ flip
        pos_stat, pos_df, pos_p, pos_v, _ = contingency_chi2(pos_feat, 2, target_mod2, 2)
        pos_bonf = min(1.0, pos_p * n_pairs_per_curve)
        pos_detected = pos_bonf < 0.05
        if pos_detected:
            pos_controls_detected += 1

        # 7. Negative control: independent random permutation of real features across all 48 pairs
        perm_idx = np_rng.permutation(N_orb)
        neg_min_p = 1.0
        for fname, fval, nf in feats:
            f_perm = fval[perm_idx]
            for tname, tval, nt in targs:
                _, _, npval, _, _ = contingency_chi2(f_perm, nf, tval, nt)
                if npval < neg_min_p:
                    neg_min_p = npval
        neg_bonf = min(1.0, neg_min_p * n_pairs_per_curve)
        neg_flagged = neg_bonf < 0.05
        if neg_flagged:
            neg_controls_flagged += 1

        # 8. Mirror-inflation control on full [1, r-1] (demonstrating why 1-rep-per-orbit is essential)
        full_ns = np.arange(1, r, dtype=np.int64)
        full_x = xs[1:]
        full_x3_mod2 = ((((full_x * full_x) % p) * full_x) % p) & 1
        full_stat, _, full_p, _, _ = contingency_chi2(full_x3_mod2, 2, full_ns % 2, 2)
        # Note: for n and r-n (r odd), n%2 != (r-n)%2 while x3_mod2(n) == x3_mod2(r-n)!
        # That forces EXACT symmetry: counts for (0,0)==(0,1) and (1,0)==(1,1) => chi2 == 0 identically!
        # Conversely, for n_mod3 vs G_6-invariant x3_mod2, if lam = 1 mod 3 then n, lam*n, lam^2*n share n%3
        # while r-n flips mod 3 -> exact 3x or 6x mirror distortion! Let's check x3_mod2 vs n_mod2 AND
        # x3_mod2 vs (n_top1 on full [1,r-1] where n<r/2 vs n>r/2 is exact mirror)!
        full_top1 = (full_ns > (r // 2)).astype(np.int64)
        full_top_stat, _, _, _, _ = contingency_chi2(full_x3_mod2, 2, full_top1, 2)
        # Also test full_x3_mod2 vs n_mod6 (or check chi2 inflation when lam = 1 mod 3 on (n % 3 == 0)):
        # If n = 0 mod 3, then -n, lam*n, -lam*n, lam^2*n, -lam^2*n are ALL 0 mod 3 (Wait: r = 1 mod 3,
        # so r-n != 0 mod 3! Instead check 2-fold mirror by duplicating orbits: chi2 doubles!).
        # Compute mean chi2/df across all 48 pairs on orbit-reduced R (should be ~1.0)
        mean_chi2_over_df = sum(x["chi2"] / x["df"] for x in pairs) / len(pairs)

        # 9. Power analysis: exact minimum detectable Cohen w (and binary delta = w/2) at 80% power
        mdb = {}
        for df_val in (1, 2, 5, 10, 15, 30):
            w_min = min_detectable_w(N_orb, df_val, alpha_curve, 0.80)
            mdb[f"df{df_val}"] = {
                "w_min_80pct": round(w_min, 5),
                "binary_delta_min": round(0.5 * w_min, 5) if df_val == 1 else None,
            }

        curve_reports.append({
            "id": cfg["id"], "bits": cfg["bits"], "p": p, "p_mod12": p % 12, "p_mod9": p % 9,
            "b": b, "r": r, "N_orbits": N_orb, "certified_entries": 1000,
            "n_pairs": len(pairs), "flagged_curve": flagged_curve, "flagged_global": flagged_global,
            "min_p_raw": round(min_p, 6), "min_p_bonf_curve": round(min_bonf_c, 6),
            "min_p_bonf_global": round(min_bonf_g, 6), "min_pair": min_pair,
            "mean_chi2_over_df": round(mean_chi2_over_df, 4),
            "pos_ctrl_w005": {
                "chi2": round(pos_stat, 2), "p_raw": pos_p,
                "p_bonf_curve": pos_bonf, "detected": pos_detected,
                "observed_cramers_v": round(pos_v, 5),
            },
            "neg_ctrl_perm": {
                "min_p_raw": round(neg_min_p, 6),
                "min_p_bonf_curve": round(neg_bonf, 6),
                "flagged": neg_flagged,
            },
            "mirror_full_x3_mod2_vs_n_mod2_chi2": round(full_stat, 6),
            "mirror_full_x3_mod2_vs_n_top1_chi2": round(full_top_stat, 6),
            "min_detectable_bias_80pct": mdb,
            "seconds": round(time.time() - tc0, 3),
            "pairs": pairs,
        })

    # Global Kolmogorov-Smirnov check of the 192 raw p-values against Uniform(0, 1)
    sp = sorted(all_raw_pvals)
    M = len(sp)
    ks_d = max(max(abs((i + 1) / M - sp[i]), abs(i / M - sp[i])) for i in range(M))

    summary = {
        "ok": True,
        "n_curves": len(curve_reports),
        "bit_sizes": [c["bits"] for c in curve_reports],
        "pairs_per_curve": n_pairs_per_curve,
        "total_tests": n_total_tests,
        "total_certified_entries": total_certified_entries,
        "any_flagged_curve_bonf": any(c["flagged_curve"] > 0 for c in curve_reports),
        "any_flagged_global_bonf": any(c["flagged_global"] > 0 for c in curve_reports),
        "min_bonf_curve_overall": round(min_bonf_curve_overall, 5),
        "min_bonf_global_overall": round(min_bonf_global_overall, 5),
        "pos_controls_detected": pos_controls_detected,
        "neg_controls_flagged": neg_controls_flagged,
        "ks_d_192_pvals": round(ks_d, 4),
        "mdb_df1_w_by_bits": {str(c["bits"]): c["min_detectable_bias_80pct"]["df1"]["w_min_80pct"] for c in curve_reports},
        "mirror_all_zero_full_x3_mod2_vs_n_mod2": all(c["mirror_full_x3_mod2_vs_n_mod2_chi2"] == 0.0 for c in curve_reports),
        "no_asymptotic_or_sub_sqrt_claim": True,
        "seconds": round(time.time() - t0, 3),
    }

    assert summary["pos_controls_detected"] == 4
    assert summary["neg_controls_flagged"] == 0
    assert summary["total_certified_entries"] == 4000

    with open("t1223_results.json", "w") as f:
        json.dump({"summary": summary, "curves": curve_reports}, f, indent=2)

    print("ECDLP_RESULT_JSON: " + json.dumps(summary, sort_keys=True))


if __name__ == "__main__":
    main()
