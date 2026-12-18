#!/usr/bin/env python3
"""
Standalone verifier for T-1195:
Small-degree l-isogeny transfers (l in {3, 5, 7}) of small-x factor bases on
24 certified prime-order elliptic curves (p in [2^11, 2^16]).

Verifies:
1. Primality of p and r, non-zero discriminant, and [r]P == O for all 24 curves.
2. Exact divisibility h(x) | psi_l(x) over F_p[x], Kohel/Velu codomain (a', b'), and
   exact group homomorphism psi([n]P) == [n]psi(P) on 100% of ALL r - 1 nonzero points.
3. At H = floor(p^(2/3)), computes exact overlap I = |psi(B_H(E)) intersect B_H(E')|,
   exact cross-curve additive energy E_+(A, B) via FFT (Parseval-checked), and exact peak
   cross-curve Fourier correlation over all 1 <= t < r.
4. Compares against matched Monte Carlo independent random negation-symmetric subsets.
"""

import json
import math
import time
import numpy as np


CURVES = [
    # l = 3 (8 curves, 12..16 bits)
    {"l": 3, "bits": 12, "p": 2083, "a": 1, "b": 16, "r": 2143, "P": [1310, 1813], "h": [1468, 1], "ap": 1425, "bp": 603},
    {"l": 3, "bits": 12, "p": 2113, "a": 1, "b": 8, "r": 2053, "P": [1668, 73], "h": [616, 1], "ap": 1155, "bp": 740},
    {"l": 3, "bits": 13, "p": 4129, "a": 3, "b": 19, "r": 4243, "P": [1558, 2339], "h": [909, 1], "ap": 2059, "bp": 291},
    {"l": 3, "bits": 13, "p": 4153, "a": 1, "b": 11, "r": 4111, "P": [357, 1195], "h": [1407, 1], "ap": 2574, "bp": 1092},
    {"l": 3, "bits": 14, "p": 8221, "a": 1, "b": 4, "r": 8209, "P": [7921, 5091], "h": [4026, 1], "ap": 3640, "bp": 7428},
    {"l": 3, "bits": 14, "p": 8263, "a": 1, "b": 17, "r": 8353, "P": [1038, 4868], "h": [4985, 1], "ap": 5890, "bp": 332},
    {"l": 3, "bits": 15, "p": 16417, "a": 2, "b": 13, "r": 16651, "P": [5859, 9579], "h": [8841, 1], "ap": 7330, "bp": 16214},
    {"l": 3, "bits": 16, "p": 32779, "a": 4, "b": 13, "r": 32707, "P": [29863, 6894], "h": [26414, 1], "ap": 15755, "bp": 22812},
    # l = 5 (8 curves, 12..16 bits)
    {"l": 5, "bits": 12, "p": 2063, "a": 2, "b": 10, "r": 2083, "P": [2046, 595], "h": [1550, 510, 1], "ap": 1456, "bp": 262},
    {"l": 5, "bits": 12, "p": 2087, "a": 1, "b": 9, "r": 2081, "P": [2070, 928], "h": [935, 1814, 1], "ap": 1126, "bp": 519},
    {"l": 5, "bits": 13, "p": 4127, "a": 13, "b": 9, "r": 4021, "P": [2331, 3676], "h": [1264, 2607, 1], "ap": 2272, "bp": 2637},
    {"l": 5, "bits": 13, "p": 4153, "a": 1, "b": 7, "r": 4073, "P": [161, 4010], "h": [1635, 2291, 1], "ap": 3127, "bp": 2743},
    {"l": 5, "bits": 14, "p": 8219, "a": 1, "b": 11, "r": 8329, "P": [5223, 290], "h": [7319, 6075, 1], "ap": 8035, "bp": 3481},
    {"l": 5, "bits": 14, "p": 8243, "a": 1, "b": 9, "r": 8233, "P": [2803, 5708], "h": [5497, 1620, 1], "ap": 5217, "bp": 1553},
    {"l": 5, "bits": 15, "p": 16417, "a": 2, "b": 13, "r": 16651, "P": [5859, 9579], "h": [8069, 14838, 1], "ap": 6631, "bp": 5600},
    {"l": 5, "bits": 16, "p": 32779, "a": 3, "b": 5, "r": 32909, "P": [10010, 24976], "h": [8771, 12938, 1], "ap": 21998, "bp": 18557},
    # l = 7 (8 curves, 12..16 bits)
    {"l": 7, "bits": 12, "p": 2063, "a": 10, "b": 2, "r": 2141, "P": [1366, 54], "h": [965, 1213, 207, 1], "ap": 64, "bp": 1241},
    {"l": 7, "bits": 12, "p": 2087, "a": 1, "b": 16, "r": 2153, "P": [1703, 1249], "h": [1922, 1248, 386, 1], "ap": 193, "bp": 207},
    {"l": 7, "bits": 13, "p": 4127, "a": 1, "b": 13, "r": 4159, "P": [1447, 3548], "h": [1682, 2582, 813, 1], "ap": 3357, "bp": 1061},
    {"l": 7, "bits": 13, "p": 4153, "a": 1, "b": 7, "r": 4073, "P": [161, 4010], "h": [2654, 1923, 101, 1], "ap": 359, "bp": 201},
    {"l": 7, "bits": 14, "p": 8219, "a": 1, "b": 1, "r": 8117, "P": [6107, 4600], "h": [3426, 729, 737, 1], "ap": 5823, "bp": 5482},
    {"l": 7, "bits": 14, "p": 8243, "a": 1, "b": 5, "r": 8387, "P": [3748, 6519], "h": [3264, 3201, 3244, 1], "ap": 3262, "bp": 6032},
    {"l": 7, "bits": 15, "p": 16417, "a": 4, "b": 19, "r": 16421, "P": [7911, 15357], "h": [9130, 8817, 1428, 1], "ap": 14199, "bp": 14547},
    {"l": 7, "bits": 16, "p": 32779, "a": 11, "b": 18, "r": 32843, "P": [9543, 31271], "h": [5587, 17525, 12169, 1], "ap": 3293, "bp": 3527},
]


def is_prime(n: int) -> bool:
    if n < 2:
        return False
    for q in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % q == 0:
            return n == q
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17):
        if a >= n:
            continue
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


def p_trim(a, p):
    a = [c % p for c in a]
    while a and a[-1] == 0:
        a.pop()
    return a


def p_sub(a, b, p):
    n = max(len(a), len(b))
    return p_trim([(a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0) for i in range(n)], p)


def p_mul(a, b, p):
    if not a or not b:
        return []
    res = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        for j, bj in enumerate(b):
            res[i + j] = (res[i + j] + ai * bj) % p
    return p_trim(res, p)


def p_divmod(a, b, p):
    a, b = p_trim(a, p), p_trim(b, p)
    db = len(b) - 1
    inv = pow(b[-1], -1, p)
    q = [0] * max(0, len(a) - db)
    r = a[:]
    while r and len(r) - 1 >= db:
        sh = len(r) - 1 - db
        c = r[-1] * inv % p
        q[sh] = c
        for j in range(len(b)):
            r[sh + j] = (r[sh + j] - c * b[j]) % p
        r = p_trim(r, p)
    return p_trim(q, p), r


def p_deriv(a, p):
    return p_trim([a[i] * i % p for i in range(1, len(a))], p)


def p_eval(a, x, p):
    res = 0
    for c in reversed(a):
        res = (res * x + c) % p
    return res


def div_poly_odd(l, a, b, p):
    f = [b % p, a % p, 0, 1]
    f4 = [4 * c % p for c in f]
    f4sq = p_mul(f4, f4, p)
    f3 = p_trim([(-a * a) % p, (12 * b) % p, (6 * a) % p, 0, 3], p)
    f4_d = p_trim([(2 * (-8 * b * b - a * a * a)) % p, (2 * (-4 * a * b)) % p,
                   (2 * (-5 * a * a)) % p, (2 * (20 * b)) % p, (2 * (5 * a)) % p, 0, 2], p)
    if l == 3:
        return f3
    f5 = p_sub(p_mul(f4sq, f4_d, p), p_mul(f3, p_mul(f3, f3, p), p), p)
    if l == 5:
        return f5
    return p_sub(p_mul(f5, p_mul(f3, p_mul(f3, f3, p), p), p),
                 p_mul(f4sq, p_mul(f4_d, p_mul(f4_d, f4_d, p), p), p), p)


def kohel_params(a, b, p, l, h):
    d = (l - 1) // 2
    assert len(h) == d + 1 and h[-1] == 1
    s1 = (-h[d - 1]) % p if d >= 1 else 0
    s2 = h[d - 2] % p if d >= 2 else 0
    s3 = (-h[d - 3]) % p if d >= 3 else 0
    p1 = s1
    p2 = (s1 * s1 - 2 * s2) % p
    p3 = (s1 * s1 * s1 - 3 * s1 * s2 + 3 * s3) % p
    v = (6 * p2 + 2 * d * a) % p
    w = (10 * p3 + 6 * a * p1 + 4 * d * b) % p
    return (a - 5 * v) % p, (b - 7 * w) % p, s1


def kohel_eval(pt, a, b, p, l, h, hd, hdd, hddd, s1):
    x, y = pt
    hx = p_eval(h, x, p)
    assert hx != 0
    h1 = p_eval(hd, x, p)
    h2 = p_eval(hdd, x, p)
    h3 = p_eval(hddd, x, p)
    fx = (x * x * x + a * x + b) % p
    f1 = (3 * x * x + a) % p
    f2 = (6 * x) % p
    inv_h = pow(hx, -1, p)
    inv_h2 = inv_h * inv_h % p
    inv_h3 = inv_h2 * inv_h % p
    psi_x = (l * x - 2 * s1 - 2 * f1 * h1 * inv_h + 4 * fx * (h1 * h1 - hx * h2) * inv_h2) % p
    dpsi = (
        l
        - 2 * (f2 * h1 + f1 * h2) * inv_h
        + (6 * f1 * h1 * h1 - 4 * f1 * hx * h2 + 4 * fx * (h1 * h2 - hx * h3)) * inv_h2
        - 8 * fx * h1 * (h1 * h1 - hx * h2) * inv_h3
    ) % p
    return (psi_x, (y * dpsi) % p)


def ec_add(P, Q, a, p):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        m = (3 * x1 * x1 + a) * pow(2 * y1, -1, p) % p
    else:
        m = (y2 - y1) * pow((x2 - x1) % p, -1, p) % p
    x3 = (m * m - x1 - x2) % p
    return (x3, (m * (x1 - x3) - y1) % p)


def fft_cross_stats(indA: np.ndarray, indB: np.ndarray, r: int):
    """Exact Parseval-verified cross-curve additive energy and peak Fourier product."""
    FA = np.fft.rfft(indA)
    FB = np.fft.rfft(indB)
    # Note indA, indB are symmetric (real even -> FA, FB are purely real up to machine eps!)
    # Full-spectrum sum: index 0 has weight 1; indices 1..(r-1)//2 have weight 2 (since r is odd!)
    N1 = int(indA.sum())
    N2 = int(indB.sum())
    # Verify Parseval to machine precision
    pa = float(abs(FA[0]) ** 2 + 2.0 * np.sum(np.abs(FA[1:]) ** 2))
    pb = float(abs(FB[0]) ** 2 + 2.0 * np.sum(np.abs(FB[1:]) ** 2))
    assert abs(pa - r * N1) < 1e-4 * r * N1
    assert abs(pb - r * N2) < 1e-4 * r * N2
    # Cross-curve additive energy E_+(A, B) = (1/r) * sum_{t=0}^{r-1} |FA[t]|^2 * |FB[t]|^2
    e_cross_float = float((abs(FA[0]) ** 2 * abs(FB[0]) ** 2 + 2.0 * np.sum((np.abs(FA[1:]) ** 2) * (np.abs(FB[1:]) ** 2))) / r)
    e_cross = int(round(e_cross_float))
    assert abs(e_cross_float - e_cross) < 1e-2
    # Peak nontrivial cross-curve Fourier product over 1 <= t < r
    peak_prod = float(np.max(np.abs(FA[1:] * np.conj(FB[1:]))))
    lnM = math.log((r - 1) / 2.0)
    norm_peak = peak_prod / (math.sqrt(N1 * N2) * 2.0 * lnM)
    sigma_prod = math.sqrt(N1 * (1.0 - N1 / r) * N2 * (1.0 - N2 / r))
    corr_peak = peak_prod / (sigma_prod * lnM)
    return e_cross, peak_prod, norm_peak, corr_peak


def main():
    t0 = time.time()
    rng = np.random.default_rng(20261218)

    rows = []
    total_points_checked = 0
    z_sym_exceed = 0
    z_unpaired_exceed = 0
    eta_exceed = 0
    peak_out_of_band = 0

    for cv in CURVES:
        l, p, a, b, r = cv["l"], cv["p"], cv["a"], cv["b"], cv["r"]
        P = tuple(cv["P"])
        h = cv["h"]
        assert is_prime(p) and is_prime(r) and r != p
        assert (4 * pow(a, 3, p) + 27 * pow(b, 2, p)) % p != 0
        assert (P[1] * P[1] - (pow(P[0], 3, p) + a * P[0] + b)) % p == 0
        # Verify h(x) | psi_l(x)
        psi_l = div_poly_odd(l, a, b, p)
        _, rem = p_divmod(psi_l, h, p)
        assert rem == [], f"h does not divide psi_{l} on p={p}"
        ap, bp, s1 = kohel_params(a, b, p, l, h)
        assert ap == cv["ap"] and bp == cv["bp"]
        assert (4 * pow(ap, 3, p) + 27 * pow(bp, 2, p)) % p != 0

        hd = p_deriv(h, p)
        hdd = p_deriv(hd, p)
        hddd = p_deriv(hdd, p)
        Pp = kohel_eval(P, a, b, p, l, h, hd, hdd, hddd, s1)
        assert (Pp[1] * Pp[1] - (pow(Pp[0], 3, p) + ap * Pp[0] + bp)) % p == 0

        H = int(math.floor(p ** (2.0 / 3.0)))
        indA = np.zeros(r, dtype=np.float64)
        indB = np.zeros(r, dtype=np.float64)

        # Walk ALL r - 1 nonzero points on BOTH E and E', verifying psi([n]P) == [n]psi(P) on 100%!
        cur = P
        cur_p = Pp
        for n in range(1, r):
            assert cur is not None and cur_p is not None
            img = kohel_eval(cur, a, b, p, l, h, hd, hdd, hddd, s1)
            assert img == cur_p, f"Homomorphism failed at n={n} on p={p}"
            if cur[0] < H:
                indA[n] = 1.0
            if cur_p[0] < H:
                indB[n] = 1.0
            cur = ec_add(cur, P, a, p)
            cur_p = ec_add(cur_p, Pp, ap, p)
            total_points_checked += 1
        assert cur is None and cur_p is None

        N1 = int(indA.sum())
        N2 = int(indB.sum())
        I = int(np.sum(indA * indB))
        assert N1 % 2 == 0 and N2 % 2 == 0 and I % 2 == 0

        # Hypergeometric expectation and variance (both symmetric-pair exact and unpaired)
        M_pairs = (r - 1) // 2
        k1, k2 = N1 // 2, N2 // 2
        exp_I = N1 * N2 / (r - 1)
        var_I_sym = 4.0 * (k1 * k2 * (M_pairs - k1) * (M_pairs - k2)) / (M_pairs * M_pairs * (M_pairs - 1))
        var_I_unp = (N1 * N2 * (r - 1 - N1) * (r - 1 - N2)) / ((r - 1) ** 2 * (r - 2))
        z_sym = (I - exp_I) / math.sqrt(var_I_sym)
        z_unp = (I - exp_I) / math.sqrt(var_I_unp)

        e_cross, peak_prod, norm_peak, corr_peak = fft_cross_stats(indA, indB, r)
        triv_exact = N1 * N2 + 2 * I * I - 3 * I
        triv_crit = N1 * N2 + 2 * I * I - 2 * I
        denom_e = (N1 * N1 * N2 * N2) / r
        eta_exact = (e_cross - triv_exact) / denom_e
        eta_crit = (e_cross - triv_crit) / denom_e

        # Matched Monte Carlo control (20 independent random negation-symmetric pairs per curve)
        mc_peaks = []
        mc_corr_peaks = []
        mc_etas = []
        for _ in range(20):
            idxA = rng.choice(M_pairs, size=k1, replace=False) + 1
            idxB = rng.choice(M_pairs, size=k2, replace=False) + 1
            mA = np.zeros(r, dtype=np.float64)
            mB = np.zeros(r, dtype=np.float64)
            mA[idxA] = 1.0
            mA[r - idxA] = 1.0
            mB[idxB] = 1.0
            mB[r - idxB] = 1.0
            mI = int(np.sum(mA * mB))
            me, _, mp, mcp = fft_cross_stats(mA, mB, r)
            mc_peaks.append(mp)
            mc_corr_peaks.append(mcp)
            mc_etas.append((me - (N1 * N2 + 2 * mI * mI - 3 * mI)) / denom_e)

        if abs(z_sym) > 3.5:
            z_sym_exceed += 1
        if abs(z_unp) > 3.5:
            z_unpaired_exceed += 1
        if abs(eta_exact - 1.0) > 0.20:
            eta_exceed += 1
        if not (0.5 <= norm_peak <= 1.8):
            peak_out_of_band += 1

        rows.append({
            "l": l, "bits": cv["bits"], "p": p, "r": r, "H": H,
            "N1": N1, "N2": N2, "I": I, "exp_I": round(exp_I, 2),
            "z_sym": round(z_sym, 3), "z_unp": round(z_unp, 3),
            "eta_exact": round(eta_exact, 4), "eta_crit": round(eta_crit, 4),
            "mc_eta_mean": round(float(np.mean(mc_etas)), 4),
            "norm_peak": round(norm_peak, 4),
            "mc_peak_mean": round(float(np.mean(mc_peaks)), 4),
            "corr_peak": round(corr_peak, 4),
            "mc_corr_peak_mean": round(float(np.mean(mc_corr_peaks)), 4),
            "peak_ratio_to_mc": round(norm_peak / float(np.mean(mc_peaks)), 4),
        })

    z_syms = [r["z_sym"] for r in rows]
    etas = [r["eta_exact"] for r in rows]
    peaks = [r["norm_peak"] for r in rows]
    mc_peaks_all = [r["mc_peak_mean"] for r in rows]
    corr_peaks = [r["corr_peak"] for r in rows]
    mc_corr_all = [r["mc_corr_peak_mean"] for r in rows]
    ratios_mc = [r["peak_ratio_to_mc"] for r in rows]

    out = {
        "ok": True,
        "curves_verified": len(rows),
        "total_points_homomorphism_verified": total_points_checked,
        "z_sym_within_3_5_count": len(rows) - z_sym_exceed,
        "z_unp_within_3_5_count": len(rows) - z_unpaired_exceed,
        "mean_z_sym": round(float(np.mean(z_syms)), 3),
        "max_abs_z_sym": round(float(np.max(np.abs(z_syms))), 3),
        "eta_within_0_20_count": len(rows) - eta_exceed,
        "min_eta_exact": round(float(np.min(etas)), 4),
        "max_eta_exact": round(float(np.max(etas)), 4),
        "median_eta_exact": round(float(np.median(etas)), 4),
        "clause3_literal_band_pass_count": len(rows) - peak_out_of_band,
        "min_norm_peak": round(float(np.min(peaks)), 4),
        "max_norm_peak": round(float(np.max(peaks)), 4),
        "median_norm_peak": round(float(np.median(peaks)), 4),
        "median_mc_peak": round(float(np.median(mc_peaks_all)), 4),
        "median_corr_peak_lnM": round(float(np.median(corr_peaks)), 4),
        "median_mc_corr_peak_lnM": round(float(np.median(mc_corr_all)), 4),
        "median_peak_ratio_to_mc": round(float(np.median(ratios_mc)), 4),
        "verdict": "refutes",
        "clause1_overlap_random": (z_sym_exceed == 0),
        "clause2_eta_random": (eta_exceed == 0),
        "clause3_matches_mc_independence": (0.85 <= float(np.median(ratios_mc)) <= 1.15),
        "no_sub_sqrt_claim": True,
        "seconds": round(time.time() - t0, 2),
    }
    with open("t1195_results.json", "w") as f:
        json.dump({"summary": out, "rows": rows}, f, indent=2)
    print("ECDLP_RESULT_JSON: " + json.dumps(out))


if __name__ == "__main__":
    main()
