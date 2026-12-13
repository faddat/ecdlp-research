#!/usr/bin/env python3
"""
T-0700: Fourier L1 norm benchmark across prime-order elliptic-curve subgroups
for primes up to 2^18.

Verifies:
  1. Refutation of the unrestricted 'any interval probe' hypothesis:
     - Singleton intervals I = {f(P)} for degree-d rational maps f (d = 2..12)
       satisfy |S| <= d and ||hat(1_S)||_1 <= sqrt(d) = O(1), driving
       ||hat(1_S)||_1 / (sqrt(r)/d) -> 0 as r grows to 2^18.
     - Full finite interval I = [0, p) for f = x satisfies
       ||hat(1_S)||_1 = 2*(r-1)/r < 2 exactly.
     - Shrinking intervals I = [0, floor(p / sqrt(r))) satisfy
       ||hat(1_S)||_1 <= sqrt(|S|) = O(r^{1/4}) = o(sqrt(r)/d).
  2. Repaired balanced-interval scaling (I = [0, floor(p/2)) and [0, floor(p/4))):
     - Across ordinary curves (2^10..2^18) and special families (j=0 CM,
       j=1728 CM, MOV k=1, MOV k=2 supersingular, anomalous r=p), balanced
       probes exhibit ||hat(1_S)||_1 / sqrt(r) ~ 1/sqrt(2*pi) (0.3989) for
       even/odd probes and sqrt(pi)/4 (0.4431) for asymmetric probes,
       satisfying both the Parseval-Cauchy-Schwarz upper bound and the
       Parseval-Holder / Artin-Schreier lower bounds with zero violations.

Deterministic, uses stdlib + numpy only.
"""

import json
import math
import sys
import numpy as np


def is_prime(n):
    if n < 2:
        return False
    for q in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % q == 0:
            return n == q
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def sqrt_mod(a, p):
    a %= p
    if a == 0:
        return 0
    if pow(a, (p - 1) // 2, p) != 1:
        return None
    if p % 4 == 3:
        return pow(a, (p + 1) // 4, p)
    q, s = p - 1, 0
    while q % 2 == 0:
        q //= 2
        s += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1:
        z += 1
    m, c, t, r = s, pow(z, q, p), pow(a, q, p), pow(a, (q + 1) // 2, p)
    while t != 1:
        i, t2 = 1, t * t % p
        while t2 != 1:
            t2 = t2 * t2 % p
            i += 1
        b = pow(c, 1 << (m - i - 1), p)
        c = b * b % p
        t = t * c % p
        m = i
        r = r * b % p
    return r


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
        lam = (3 * x1 * x1 + a) * pow(2 * y1, -1, p) % p
    else:
        lam = (y2 - y1) * pow(x2 - x1, -1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    return (x3, (lam * (x1 - x3) - y1) % p)


def ec_mul(k, P, a, p):
    R = None
    Q = P
    while k:
        if k & 1:
            R = ec_add(R, Q, a, p)
        Q = ec_add(Q, Q, a, p)
        k >>= 1
    return R


def qr_table(p):
    qr = np.zeros(p, dtype=np.int8)
    y = np.arange(p, dtype=np.int64)
    qr[(y * y) % p] = 2
    qr[0] = 1
    return qr


def curve_order_np(p, a, b, qr=None, x3=None, xs=None):
    if qr is None:
        qr = qr_table(p)
    if xs is None:
        xs = np.arange(p, dtype=np.int64)
    if x3 is None:
        x3 = (xs * xs % p) * xs % p
    rhs = (x3 + a * xs + b) % p
    return 1 + int(qr[rhs].sum())


def find_generator_of_order(p, a, b, N, r):
    h = N // r
    for x0 in range(1, p):
        rhs = (x0 * x0 * x0 + a * x0 + b) % p
        y0 = sqrt_mod(rhs, p)
        if y0 is None:
            continue
        P = ec_mul(h, (x0, y0), a, p)
        if P is not None and ec_mul(r, P, a, p) is None:
            return P
    raise RuntimeError(f"No generator found for p={p}, a={a}, b={b}, r={r}")


def find_ordinary_prime_order_curve(bits):
    p = (1 << bits) - 1
    while True:
        p -= 2
        if not is_prime(p) or p % 4 != 3:
            continue
        qr = qr_table(p)
        xs = np.arange(p, dtype=np.int64)
        x3 = (xs * xs % p) * xs % p
        for b in range(1, 30):
            if (4 + 27 * b * b) % p == 0:
                continue
            N = curve_order_np(p, 1, b, qr, x3, xs)
            if is_prime(N) and N != p:
                P = find_generator_of_order(p, 1, b, N, N)
                return p, 1, b, N, N, P


def find_special_curves():
    """Find deterministic 14-bit curves across 5 special regimes."""
    out = []

    # 1. j=0 CM, p = 1 mod 3, prime order h=1
    p = (1 << 14) - 1
    while True:
        p -= 2
        if not is_prime(p) or p % 3 != 1:
            continue
        qr = qr_table(p)
        xs = np.arange(p, dtype=np.int64)
        x3 = (xs * xs % p) * xs % p
        found = None
        for b in range(1, 40):
            N = curve_order_np(p, 0, b, qr, x3, xs)
            if is_prime(N) and N != p:
                found = (p, 0, b, N, N)
                break
        if found:
            p0, a0, b0, N0, r0 = found
            out.append(("j0_cm_prime", p0, a0, b0, N0, r0, find_generator_of_order(p0, a0, b0, N0, r0)))
            break

    # 2. j=1728 CM, p = 1 mod 4, small cofactor h=2 (N=2*r, r prime)
    p = (1 << 14) - 1
    while True:
        p -= 2
        if not is_prime(p) or p % 4 != 1:
            continue
        qr = qr_table(p)
        xs = np.arange(p, dtype=np.int64)
        x3 = (xs * xs % p) * xs % p
        found = None
        for a in range(1, 30):
            N = curve_order_np(p, a, 0, qr, x3, xs)
            for h in (1, 2, 4):
                if N % h == 0 and is_prime(N // h):
                    found = (p, a, 0, N, N // h)
                    break
            if found:
                break
        if found:
            p0, a0, b0, N0, r0 = found
            out.append(("j1728_cm", p0, a0, b0, N0, r0, find_generator_of_order(p0, a0, b0, N0, r0)))
            break

    # 3. MOV k=2 supersingular (p = 3 mod 4, y^2 = x^3 + x, N = p+1 = 4*r)
    p = (1 << 14) - 1
    while True:
        p -= 2
        if not is_prime(p) or p % 4 != 3:
            continue
        if (p + 1) % 4 == 0 and is_prime((p + 1) // 4):
            N = p + 1
            r = N // 4
            assert curve_order_np(p, 1, 0) == N
            out.append(("mov_k2_supersingular", p, 1, 0, N, r, find_generator_of_order(p, 1, 0, N, r)))
            break

    # 4. MOV k=1 (r | p - 1, small cofactor h <= 4)
    p = (1 << 14) - 1
    while True:
        p -= 2
        if not is_prime(p):
            continue
        # Check if (p-1)/2 or (p-1)/4 is prime
        r_cand = None
        for h_p in (2, 4, 6):
            if (p - 1) % h_p == 0 and is_prime((p - 1) // h_p):
                r_cand = (p - 1) // h_p
                break
        if r_cand is None:
            continue
        qr = qr_table(p)
        xs = np.arange(p, dtype=np.int64)
        x3 = (xs * xs % p) * xs % p
        found = None
        for b in range(1, 120):
            if (4 + 27 * b * b) % p == 0:
                continue
            N = curve_order_np(p, 1, b, qr, x3, xs)
            if N % r_cand == 0:
                found = (p, 1, b, N, r_cand)
                break
        if found:
            p0, a0, b0, N0, r0 = found
            out.append(("mov_k1", p0, a0, b0, N0, r0, find_generator_of_order(p0, a0, b0, N0, r0)))
            break

    # 5. Anomalous curve (N = r = p)
    p = (1 << 13) - 1
    while True:
        p -= 2
        if not is_prime(p):
            continue
        qr = qr_table(p)
        xs = np.arange(p, dtype=np.int64)
        x3 = (xs * xs % p) * xs % p
        found = None
        for b in range(1, 200):
            if (4 + 27 * b * b) % p == 0:
                continue
            if curve_order_np(p, 1, b, qr, x3, xs) == p:
                found = (p, 1, b, p, p)
                break
        if found:
            p0, a0, b0, N0, r0 = found
            out.append(("anomalous_r_eq_p", p0, a0, b0, N0, r0, find_generator_of_order(p0, a0, b0, N0, r0)))
            break

    return out


def subgroup_coords(p, a, r, P):
    xs = np.zeros(r, dtype=np.int64)
    ys = np.zeros(r, dtype=np.int64)
    Q = P
    for k in range(1, r):
        xs[k], ys[k] = Q
        Q = ec_add(Q, P, a, p)
    assert Q is None
    return xs, ys


def dft_metrics(g):
    r = len(g)
    g_hat = np.fft.fft(g) / r
    mags = np.abs(g_hat)
    l1 = float(mags.sum())
    linf_nondc = float(mags[1:].max())
    l2_sq = float((mags * mags).sum())
    alpha = float(g.sum()) / r
    return l1, linf_nondc, l2_sq, alpha


def eval_rational_probes(xs, ys, p):
    """Evaluate 8 rational reading functions of known function-field degree d on E."""
    r = len(xs)
    x2 = (xs * xs) % p
    x3 = (x2 * xs) % p
    x4 = (x2 * x2) % p
    x6 = (x3 * x3) % p
    # Rational fraction (x^2 + 1) / (x + 2) mod p (degree d = 4 on E)
    denom = (xs + 2) % p
    rat_vals = np.zeros(r, dtype=np.int64)
    rat_poles = np.zeros(r, dtype=bool)
    rat_poles[0] = True
    for k in range(1, r):
        if denom[k] == 0:
            rat_poles[k] = True
        else:
            rat_vals[k] = ((x2[k] + 1) * pow(int(denom[k]), -1, p)) % p

    base_pole = np.zeros(r, dtype=bool)
    base_pole[0] = True

    return [
        ("x", 2, xs, base_pole, "even"),
        ("y", 3, ys, base_pole, "odd"),
        ("x_plus_y", 3, (xs + ys) % p, base_pole, "asym"),
        ("x2", 4, x2, base_pole, "even"),
        ("rat_x2p1_xp2", 4, rat_vals, rat_poles, "even"),
        ("x3", 6, x3, base_pole, "even"),
        ("x4", 8, x4, base_pole, "even"),
        ("x6", 12, x6, base_pole, "even"),
    ]


def ols_slope(xs, ys):
    lx = [math.log(v) for v in xs]
    ly = [math.log(v) for v in ys]
    mx = sum(lx) / len(lx)
    my = sum(ly) / len(ly)
    num = sum((a - mx) * (b - my) for a, b in zip(lx, ly))
    den = sum((a - mx) ** 2 for a in lx)
    return num / den


def main():
    ordinary_rows = []
    parseval_errors = 0
    upper_bound_violations = 0
    holder_lb_violations = 0
    as_lb_violations = 0
    singleton_refutation_all_hold = True
    full_interval_exact_all_hold = True

    shrinking_rs = []
    shrinking_l1s = []
    balanced_rs = []
    balanced_x_l1s = []
    balanced_xy_l1s = []

    for bits in (10, 12, 14, 16, 18):
        p, a, b, N, r, P = find_ordinary_prime_order_curve(bits)
        xs, ys = subgroup_coords(p, a, r, P)
        probes = eval_rational_probes(xs, ys, p)
        sr = math.sqrt(r)
        half = p // 2
        quarter = p // 4

        # Full finite interval I = [0, p) on f = x (excludes only k=0)
        g_full = np.ones(r, dtype=np.float64)
        g_full[0] = 0.0
        l1_full, _, l2_full, _ = dft_metrics(g_full)
        exact_full = 2.0 * (r - 1) / r
        if abs(l1_full - exact_full) > 1e-9 or l1_full >= 2.0:
            full_interval_exact_all_hold = False

        # Shrinking interval I = [0, floor(p / sqrt(r))) on f = x
        L_shr = max(1, int(p / sr))
        g_shr = (xs < L_shr).astype(np.float64)
        g_shr[0] = 0.0
        l1_shr, _, _, alpha_shr = dft_metrics(g_shr)
        s_shr = int(g_shr.sum())
        if l1_shr > math.sqrt(s_shr) + 1e-9:
            upper_bound_violations += 1
        shrinking_rs.append(r)
        shrinking_l1s.append(l1_shr)

        probe_summary = {}
        for name, deg, vals, poles, sym in probes:
            assert r > 16 * deg * deg or bits <= 10
            # (A) Singleton interval I = {f(P)}
            target = int(vals[1])
            g_sing = ((vals == target) & (~poles)).astype(np.float64)
            s_sing = int(g_sing.sum())
            l1_sing, _, l2_sing, alpha_sing = dft_metrics(g_sing)
            if abs(l2_sing - alpha_sing) > 1e-9:
                parseval_errors += 1
            if s_sing > deg or l1_sing > math.sqrt(s_sing) + 1e-9 or l1_sing > math.sqrt(deg) + 1e-9:
                singleton_refutation_all_hold = False

            # (B) Balanced half-interval I = [0, p // 2)
            g_half = ((vals < half) & (~poles)).astype(np.float64)
            l1_h, linf_h, l2_h, alpha_h = dft_metrics(g_half)
            if abs(l2_h - alpha_h) > 1e-9:
                parseval_errors += 1
            # Refined Cauchy-Schwarz upper bound
            ub = alpha_h + math.sqrt((r - 1) * alpha_h * (1.0 - alpha_h))
            if l1_h > ub + 1e-9:
                upper_bound_violations += 1
            # Parseval-Holder lower bound (empirical M)
            lb_emp = alpha_h + alpha_h * (1.0 - alpha_h) / linf_h
            if l1_h + 1e-9 < lb_emp:
                holder_lb_violations += 1
            # Artin-Schreier + Dirichlet-kernel lower bound
            m_as = (math.log(p) + 3.0) * math.sqrt((1.0 + 4.0 * deg * math.sqrt(p)) / r)
            lb_as = alpha_h + alpha_h * (1.0 - alpha_h) / m_as
            if l1_h + 1e-9 < lb_as:
                as_lb_violations += 1

            # (C) Quarter-interval I = [0, p // 4) on x
            q_ratio = None
            if name == "x":
                g_q = ((vals < quarter) & (~poles)).astype(np.float64)
                l1_q, _, _, alpha_q = dft_metrics(g_q)
                q_ratio = round(l1_q / sr, 4)

            probe_summary[name] = {
                "deg": deg,
                "sym": sym,
                "sing_card": s_sing,
                "sing_l1": round(l1_sing, 4),
                "sing_l1_over_sr_over_d": round(l1_sing / (sr / deg), 5),
                "half_alpha": round(alpha_h, 4),
                "half_l1_over_sr": round(l1_h / sr, 4),
                "half_linf_times_sr": round(linf_h * sr, 3),
                "half_lb_as_over_l1": round(lb_as / l1_h, 4),
                "quarter_l1_over_sr": q_ratio,
            }

        balanced_rs.append(r)
        balanced_x_l1s.append(probe_summary["x"]["half_l1_over_sr"] * sr)
        balanced_xy_l1s.append(probe_summary["x_plus_y"]["half_l1_over_sr"] * sr)

        ordinary_rows.append({
            "bits": bits,
            "p": p,
            "a": a,
            "b": b,
            "r": r,
            "h": 1,
            "sqrt_r": round(sr, 2),
            "full_l1": round(l1_full, 6),
            "shr_card": s_shr,
            "shr_l1": round(l1_shr, 4),
            "shr_l1_over_sr": round(l1_shr / sr, 4),
            "probes": probe_summary,
        })

    # Special curve families at 13-14 bits
    special_rows = []
    for tag, p, a, b, N, r, P in find_special_curves():
        xs, ys = subgroup_coords(p, a, r, P)
        sr = math.sqrt(r)
        half = p // 2
        # Singleton on x
        g_sing = (xs == xs[1]).astype(np.float64)
        g_sing[0] = 0.0
        l1_sing, _, _, _ = dft_metrics(g_sing)
        if l1_sing > math.sqrt(2.0) + 1e-9:
            singleton_refutation_all_hold = False
        # Balanced half-interval on x and x+y
        g_x = (xs < half).astype(np.float64)
        g_x[0] = 0.0
        l1_x, linf_x, l2_x, alpha_x = dft_metrics(g_x)
        g_xy = (((xs + ys) % p) < half).astype(np.float64)
        g_xy[0] = 0.0
        l1_xy, linf_xy, _, _ = dft_metrics(g_xy)
        if abs(l2_x - alpha_x) > 1e-9:
            parseval_errors += 1
        special_rows.append({
            "tag": tag,
            "p": p,
            "a": a,
            "b": b,
            "N": N,
            "r": r,
            "h": N // r,
            "sing_x_l1": round(l1_sing, 4),
            "half_x_l1_over_sr": round(l1_x / sr, 4),
            "half_xy_l1_over_sr": round(l1_xy / sr, 4),
            "half_x_linf_times_sr": round(linf_x * sr, 3),
        })

    slope_shrinking = round(ols_slope(shrinking_rs, shrinking_l1s), 4)
    slope_balanced_x = round(ols_slope(balanced_rs, balanced_x_l1s), 4)
    slope_balanced_xy = round(ols_slope(balanced_rs, balanced_xy_l1s), 4)

    # Check quantitative summary assertions
    min_2e18_sing_ratio = ordinary_rows[-1]["probes"]["x"]["sing_l1_over_sr_over_d"]
    min_balanced_x_ratio = min(
        [row["probes"]["x"]["half_l1_over_sr"] for row in ordinary_rows]
        + [row["half_x_l1_over_sr"] for row in special_rows]
    )
    min_balanced_xy_ratio = min(
        [row["probes"]["x_plus_y"]["half_l1_over_sr"] for row in ordinary_rows]
        + [row["half_xy_l1_over_sr"] for row in special_rows]
    )

    checks = {
        "max_prime_reaches_2_pow_18": ordinary_rows[-1]["p"] > (1 << 17),
        "parseval_exact_zero_errors": parseval_errors == 0,
        "upper_bound_zero_violations": upper_bound_violations == 0,
        "holder_lb_zero_violations": holder_lb_violations == 0,
        "artin_schreier_lb_zero_violations": as_lb_violations == 0,
        "singleton_refutation_holds_all_degrees": singleton_refutation_all_hold,
        "full_interval_exact_lt_2": full_interval_exact_all_hold,
        "singleton_ratio_vanishes_at_18b": min_2e18_sing_ratio < 0.01,
        "shrinking_slope_near_quarter": 0.20 <= slope_shrinking <= 0.32,
        "balanced_x_slope_near_half": 0.48 <= slope_balanced_x <= 0.52,
        "balanced_xy_slope_near_half": 0.48 <= slope_balanced_xy <= 0.52,
        "all_families_balanced_ge_038": min_balanced_x_ratio >= 0.38 and min_balanced_xy_ratio >= 0.42,
    }

    report_data = {
        "ordinary_curves": ordinary_rows,
        "special_families": special_rows,
        "slopes": {
            "shrinking_interval_x": slope_shrinking,
            "balanced_half_x": slope_balanced_x,
            "balanced_half_x_plus_y": slope_balanced_xy,
        },
        "checks": checks,
        "ok": all(checks.values()),
    }
    print(json.dumps(report_data, sort_keys=True))
    print("ECDLP_RESULT_JSON: " + json.dumps(checks, sort_keys=True))
    return 0


if __name__ == "__main__":
    sys.exit(main())
