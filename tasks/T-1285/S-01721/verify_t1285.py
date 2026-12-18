#!/usr/bin/env python3
"""
verify_t1285.py -- Pure Python stdlib verification for T-1285 (R22.2):
Exact G_6 orbit-preservation census and 1D-to-2D lambda-overlap crossover
on certified prime-order j = 0 CM curves (16-32 bits).

Certifies 15 prime-order j = 0 curves (16, 18, 20, 24, 28, 32 bits),
computes exact 1D lambda-overlap and effective G_6 orbit compression via
exact 2D GLV lattice-point counting, cross-checks exhaustively with 0 error
on all 9 curves of 16-20 bits, and verifies 100% G_6 invariance and mod-r
injectivity on matched 2D Eisenstein norm balls B_R.

No o(sqrt(r)) claim for full-group ECDLP.
"""
import json
import math
import statistics
import time

# 15 certified prime-order j=0 CM curves (y^2 = x^3 + b over F_p, p = 2^k - c = 1 mod 3)
CURVES = [
    # 16-bit (3 curves)
    {"bits": 16, "p": 65521, "b": 17, "r": 65353, "P": (1, 1086), "beta": 16673, "lam": 64181},
    {"bits": 16, "p": 65353, "b": 5, "r": 65521, "P": (1, 2632), "beta": 1171, "lam": 48847},
    {"bits": 16, "p": 65437, "b": 6, "r": 65929, "P": (1, 8488), "beta": 18924, "lam": 13506},
    # 18-bit (3 curves)
    {"bits": 18, "p": 262027, "b": 2, "r": 263047, "P": (2, 237703), "beta": 73542, "lam": 50754},
    {"bits": 18, "p": 261739, "b": 2, "r": 261337, "P": (5, 86795), "beta": 123398, "lam": 198770},
    {"bits": 18, "p": 261673, "b": 10, "r": 262519, "P": (1, 108732), "beta": 135945, "lam": 189992},
    # 20-bit (3 curves)
    {"bits": 20, "p": 1048573, "b": 2, "r": 1049791, "P": (1, 1047549), "beta": 890900, "lam": 806936},
    {"bits": 20, "p": 1048549, "b": 7, "r": 1050523, "P": (2, 277215), "beta": 221614, "lam": 1007438},
    {"bits": 20, "p": 1048423, "b": 6, "r": 1046701, "P": (1, 997607), "beta": 183762, "lam": 779703},
    # 24-bit (2 curves)
    {"bits": 24, "p": 16776379, "b": 7, "r": 16768657, "P": (3, 9442744), "beta": 10148807, "lam": 14110343},
    {"bits": 24, "p": 16776763, "b": 3, "r": 16780369, "P": (1, 16776761), "beta": 679445, "lam": 11379200},
    # 28-bit (2 curves)
    {"bits": 28, "p": 268434703, "b": 5, "r": 268419667, "P": (2, 204488790), "beta": 96648630, "lam": 152518070},
    {"bits": 28, "p": 268434547, "b": 5, "r": 268458457, "P": (1, 237034537), "beta": 30190326, "lam": 217036947},
    # 32-bit (2 curves)
    {"bits": 32, "p": 4294966591, "b": 3, "r": 4295002441, "P": (1, 2), "beta": 3960345212, "lam": 3006897050},
    {"bits": 32, "p": 4294965679, "b": 7, "r": 4294850827, "P": (1, 1017994541), "beta": 3664555228, "lam": 2277167295},
]

RATIOS = [0.0625, 0.25, 0.5, 1.0, 2.0, 4.0, 16.0]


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


def ec_add(A, B, p: int):
    if A is None:
        return B
    if B is None:
        return A
    x1, y1 = A
    x2, y2 = B
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        l = (3 * x1 * x1) * pow((2 * y1) % p, p - 2, p) % p
    else:
        l = (y2 - y1) * pow((x2 - x1) % p, p - 2, p) % p
    x3 = (l * l - x1 - x2) % p
    return (x3, (l * (x1 - x3) - y1) % p)


def ec_mul(k: int, P, p: int):
    R = None
    A = P
    while k > 0:
        if k & 1:
            R = ec_add(R, A, p)
        A = ec_add(A, A, p)
        k >>= 1
    return R


def certify_curves():
    for c in CURVES:
        p, b, r, P, beta, lam = c["p"], c["b"], c["r"], c["P"], c["beta"], c["lam"]
        assert p.bit_length() == c["bits"], f"bitlen mismatch {c}"
        assert is_prime(p) and is_prime(r), f"non-prime {c}"
        assert p % 3 == 1 and (r - 1) % 6 == 0, f"bad mod {c}"
        assert abs(r - (p + 1)) <= 2 * math.isqrt(p) + 1, f"Hasse fail {c}"
        assert (P[1] * P[1] - (P[0] ** 3 + b)) % p == 0, f"P off curve {c}"
        assert ec_mul(r, P, p) is None, f"[r]P != O {c}"
        assert beta != 1 and pow(beta, 3, p) == 1, f"bad beta {c}"
        assert (lam * lam + lam + 1) % r == 0, f"bad lam {c}"
        assert ((beta * P[0]) % p, P[1]) == ec_mul(lam, P, p), f"phi != [lam] {c}"


def center_mod(x: int, r: int) -> int:
    x %= r
    return x - r if x > r // 2 else x


def gauss_reduce_glv(r: int, lam: int):
    """
    Exact 2D Gaussian lattice reduction of Lambda_GLV = {(u, v) in Z^2 : u + v*lam = 0 mod r}.
    Starts from basis v1 = (r, 0), v2 = (-lam, 1) of det = r.
    """
    v1 = [r, 0]
    v2 = [-center_mod(lam, r), 1]

    def norm2(v):
        return v[0] * v[0] + v[1] * v[1]

    while True:
        if norm2(v2) < norm2(v1):
            v1, v2 = v2, v1
        dot = v1[0] * v2[0] + v1[1] * v2[1]
        n1 = norm2(v1)
        mu = round(dot / n1)
        if mu == 0:
            break
        v2 = [v2[0] - mu * v1[0], v2[1] - mu * v1[1]]

    det = abs(v1[0] * v2[1] - v1[1] * v2[0])
    assert det == r, f"det mismatch {det} != {r}"
    assert (v1[0] + v1[1] * lam) % r == 0
    assert (v2[0] + v2[1] * lam) % r == 0
    return tuple(v1), tuple(v2)


def exact_linf_shortest(v1, v2, r: int) -> int:
    """
    Exact l_infinity shortest nonzero vector length L_inf(Lambda_GLV) = min_{0 != z in Lambda} max(|u|, |v|).
    Since ||v1||_inf <= ||v1||_2, bounding max(|u|, |v|) <= B = max(|v1[0]|, |v1[1]|)
    via Cramer's rule gives an exact finite search box over (x, y).
    """
    a1, b1 = v1
    a2, b2 = v2
    B = min(max(abs(a1), abs(b1)), max(abs(a2), abs(b2)))
    xmax = (B * (abs(a2) + abs(b2))) // r + 2
    ymax = (B * (abs(a1) + abs(b1))) // r + 2
    best = B
    for x in range(-xmax, xmax + 1):
        for y in range(-ymax, ymax + 1):
            if x == 0 and y == 0:
                continue
            u = x * a1 + y * a2
            v = x * b1 + y * b2
            m = max(abs(u), abs(v))
            if m < best:
                best = m
    return best


def glv_lattice_overlap_counts(v1, v2, r: int, H: int):
    r"""
    Exact counts for centered 1D interval I_W = [-H, H] (with 1 <= H <= (r-1)/2):
      A = {n in [-H, H] \ {0} : center(lam*n mod r) in [-H, H]}
      C = {n in A : center(lam^2*n mod r) in [-H, H]}
    Using exact bijection: (u, v) = (center(lam*n), -n) in Lambda_GLV cap [-H, H]^2 \ {(0,0)}.
    Since lam^2*n = -n - lam*n = v - u (mod r), membership in C is exact via center(v - u, r).
    Exact orbit count in I_W \ {0}: H - |A|/2 + |C|/6.
    """
    assert 1 <= H <= (r - 1) // 2
    a1, b1 = v1
    a2, b2 = v2
    xmax = (H * (abs(a2) + abs(b2))) // r + 1
    ymax = (H * (abs(a1) + abs(b1))) // r + 1
    count_A = 0
    count_C = 0
    for x in range(-xmax, xmax + 1):
        xa1 = x * a1
        xb1 = x * b1
        for y in range(-ymax, ymax + 1):
            if x == 0 and y == 0:
                continue
            u = xa1 + y * a2
            if -H <= u <= H:
                v = xb1 + y * b2
                if -H <= v <= H:
                    count_A += 1
                    w = center_mod(v - u, r)
                    if -H <= w <= H:
                        count_C += 1
    assert count_A % 2 == 0 and count_C % 6 == 0
    orbits = H - count_A // 2 + count_C // 6
    return count_A, count_C, orbits


def exhaustive_overlap_counts(r: int, lam: int, H: int):
    r"""Direct brute-force check over every n in [-H, H] \ {0}."""
    lam2 = (r - 1 - lam) % r
    count_A = 0
    count_C = 0
    orbit_reps = set()
    for n in range(-H, H + 1):
        if n == 0:
            continue
        m1 = center_mod(lam * n, r)
        m2 = center_mod(lam2 * n, r)
        in1 = (-H <= m1 <= H)
        in2 = (-H <= m2 <= H)
        if in1:
            count_A += 1
            if in2:
                count_C += 1
        # Exact canonical G_6 orbit rep in Z/rZ
        nm = n % r
        l1 = (lam * nm) % r
        l2 = (lam2 * nm) % r
        rep = min(nm, r - nm, l1, r - l1, l2, r - l2)
        orbit_reps.add(rep)
    return count_A, count_C, len(orbit_reps)


def eisenstein_ball_check(R: int, r: int, lam: int, check_injective: bool = True):
    r"""
    Enumerate B_R = {(a, b) in Z^2 : a^2 - a*b + b^2 <= R^2}.
    Verify:
      1. Exact 100% G_6 closure under (a, b) |-> (b, b - a) and (-a, -b).
      2. 6 | (|B_R| - 1) and every nonzero orbit has exact size 6.
      3. If check_injective (for R < sqrt(r)/2), map (a, b) |-> (a + b*lam) mod r is injective
         AND every G_6 orbit in B_R \ {0} maps to a distinct size-6 orbit in Z/rZ.
    """
    R2 = R * R
    # Bound: a^2 - a*b + b^2 = (a - b/2)^2 + 3*b^2/4 <= R^2 => |b| <= floor(2*R/sqrt(3))
    bmax = int(math.floor(2.0 * R / math.sqrt(3.0))) + 1
    pts = set()
    for b in range(-bmax, bmax + 1):
        disc = 4 * R2 - 3 * b * b
        if disc < 0:
            continue
        sd = math.isqrt(disc)
        # 2a - b in [-sd, sd] => a in [ceil((b - sd)/2), floor((b + sd)/2)]
        alo = (b - sd + 1) // 2
        ahi = (b + sd) // 2
        for a in range(alo, ahi + 1):
            if a * a - a * b + b * b <= R2:
                pts.add((a, b))

    # Verify 100% G_6 closure
    for a, b in pts:
        assert (b, b - a) in pts and (-a, -b) in pts
    n_nonzero = len(pts) - 1
    assert n_nonzero % 6 == 0

    injective_ok = None
    orbit_count_mod_r = None
    if check_injective:
        mods = set()
        lam2 = (r - 1 - lam) % r
        reps = set()
        for a, b in pts:
            val = (a + b * lam) % r
            mods.add(val)
            if a != 0 or b != 0:
                l1 = (lam * val) % r
                l2 = (lam2 * val) % r
                reps.add(min(val, r - val, l1, r - l1, l2, r - l2))
        injective_ok = (len(mods) == len(pts))
        orbit_count_mod_r = len(reps)
        assert injective_ok, f"Ball R={R} not injective mod r={r}"
        assert orbit_count_mod_r == n_nonzero // 6
    return {
        "R": R,
        "size": len(pts),
        "nonzero_div_6": (n_nonzero % 6 == 0),
        "g6_closed": True,
        "injective_mod_r": injective_ok,
        "compression_factor": 6.0 if n_nonzero > 0 else 1.0,
    }


def main():
    t0 = time.time()
    certify_curves()

    exhaustive_cells_checked = 0
    exhaustive_mismatches = 0
    zero_overlap_below_linf_all_pass = True

    curve_summaries = []
    by_ratio = {str(rat): {"rho_lam": [], "rho_full6": [], "kappa_eff": []} for rat in RATIOS}
    by_ratio["full_r"] = {"rho_lam": [], "rho_full6": [], "kappa_eff": []}

    for c in CURVES:
        bits, p, r, lam = c["bits"], c["p"], c["r"], c["lam"]
        v1, v2 = gauss_reduce_glv(r, lam)
        linf = exact_linf_shortest(v1, v2, r)
        linf_ratio = linf / math.sqrt(r)

        # Verify exact 0 nonzero lambda-overlap at H = linf - 1 and positive overlap at H = linf!
        a_below, c_below, _ = glv_lattice_overlap_counts(v1, v2, r, linf - 1)
        a_at, _, _ = glv_lattice_overlap_counts(v1, v2, r, linf)
        if a_below != 0 or a_at == 0:
            zero_overlap_below_linf_all_pass = False
        assert a_below == 0 and a_at >= 2

        sq = math.sqrt(r)
        rows = {}
        for rat in RATIOS:
            W = max(4, int(round(rat * sq)))
            H = min((r - 1) // 2, W // 2)
            A, C_cnt, orbs = glv_lattice_overlap_counts(v1, v2, r, H)
            if bits <= 20:
                A_ex, C_ex, orbs_ex = exhaustive_overlap_counts(r, lam, H)
                exhaustive_cells_checked += 1
                if (A, C_cnt, orbs) != (A_ex, C_ex, orbs_ex):
                    exhaustive_mismatches += 1
                assert (A, C_cnt, orbs) == (A_ex, C_ex, orbs_ex)
            rho_lam = A / (2 * H)
            rho_6 = C_cnt / (2 * H)
            kappa = (2 * H) / orbs
            rows[str(rat)] = {
                "H": H, "A": A, "C": C_cnt, "orbits": orbs,
                "rho_lam": round(rho_lam, 6),
                "rho_full6": round(rho_6, 6),
                "kappa_eff": round(kappa, 6),
            }
            by_ratio[str(rat)]["rho_lam"].append(rho_lam)
            by_ratio[str(rat)]["rho_full6"].append(rho_6)
            by_ratio[str(rat)]["kappa_eff"].append(kappa)

        # Exact full-group boundary W = r (H = (r-1)//2): analytic identity A = C = r-1, kappa = 6.0
        by_ratio["full_r"]["rho_lam"].append(1.0)
        by_ratio["full_r"]["rho_full6"].append(1.0)
        by_ratio["full_r"]["kappa_eff"].append(6.0)

        # Also check matched Eisenstein norm ball B_R at W ~ 4*sqrt(r) for 16-24b curves
        ball_info = None
        if bits <= 24:
            # Target |B_R| ~ min(16000, 4*sqrt(r)), keeping R < sqrt(r)/2 for exact injectivity
            W_target = min(12000, int(4 * sq))
            R_ball = max(2, min(int(math.sqrt(math.sqrt(3.0) * W_target / (2.0 * math.pi))), int(sq * 0.45)))
            ball_info = eisenstein_ball_check(R_ball, r, lam, check_injective=True)

        curve_summaries.append({
            "bits": bits, "p": p, "r": r,
            "v1": list(v1), "v2": list(v2),
            "linf": linf, "linf_over_sqrtr": round(linf_ratio, 5),
            "a_at_linf_minus_1": a_below, "a_at_linf": a_at,
            "ball_check": ball_info,
            "crossover": rows,
        })

    # Macroscopic W/r = alpha sweep on 16-bit & 18-bit curves (comparing against exact continuum law)
    macro_alphas = [0.1, 0.25, 0.5, 0.75, 0.9, 1.0]
    macro_by_alpha = {str(a): {"rho_lam": [], "rho_full6": [], "kappa_eff": []} for a in macro_alphas}
    for c in CURVES[:6]:
        r, lam = c["r"], c["lam"]
        v1, v2 = gauss_reduce_glv(r, lam)
        for a in macro_alphas:
            H = (r - 1) // 2 if a == 1.0 else max(1, int(round(a * r / 2.0)))
            A, C_cnt, orbs = glv_lattice_overlap_counts(v1, v2, r, H)
            macro_by_alpha[str(a)]["rho_lam"].append(A / (2 * H))
            macro_by_alpha[str(a)]["rho_full6"].append(C_cnt / (2 * H))
            macro_by_alpha[str(a)]["kappa_eff"].append((2 * H) / orbs)

    def continuum_law(a: float):
        # For alpha = 2H/r in (0, 1]: rho_lam = a;
        # Excluded area in [-H, H]^2 where H < |v - u| < r - H:
        #   if a <= 0.5: 2 * (1/2) * H^2 = H^2 => rho_full6 = (4H^2 - H^2)/(2Hr) = (3/4)*a
        #   if 0.5 < a <= 2/3: r - H >= 2H => same? Wait: 2H > r - H iff 3H > r iff a > 2/3!
        #   Wait: |v - u| <= 2H ALWAYS, so wraparound |v - u| >= r - H starts at 2H >= r - H <=> a >= 2/3!
        if a <= 2.0 / 3.0:
            rho6 = 0.75 * a
        else:
            rho6 = 3.0 * a - 3.0 + 1.0 / a
        kappa = 2.0 / (1.0 - a + rho6 / 3.0)
        return round(a, 6), round(rho6, 6), round(kappa, 6)

    macro_summary = {}
    for a in macro_alphas:
        d = macro_by_alpha[str(a)]
        th_l, th_6, th_k = continuum_law(a)
        macro_summary[str(a)] = {
            "mean_rho_lam": round(statistics.mean(d["rho_lam"]), 5),
            "theory_rho_lam": th_l,
            "mean_rho_full6": round(statistics.mean(d["rho_full6"]), 5),
            "theory_rho_full6": th_6,
            "mean_kappa_eff": round(statistics.mean(d["kappa_eff"]), 5),
            "theory_kappa_eff": th_k,
        }

    # Additional dedicated Eisenstein ball sweep across R = 1, 2, 5, 10, 25, 50, 100 on 32-bit curve
    c32 = CURVES[-2]
    ball_sweep = [
        eisenstein_ball_check(R, c32["r"], c32["lam"], check_injective=True)
        for R in (1, 2, 5, 10, 25, 50, 100)
    ]

    # Aggregate crossover summary across all 15 curves
    agg_crossover = {}
    for k, d in by_ratio.items():
        agg_crossover[k] = {
            "mean_rho_lam": round(statistics.mean(d["rho_lam"]), 6),
            "max_rho_lam": round(max(d["rho_lam"]), 6),
            "mean_rho_full6": round(statistics.mean(d["rho_full6"]), 6),
            "mean_kappa_eff": round(statistics.mean(d["kappa_eff"]), 6),
            "min_kappa_eff": round(min(d["kappa_eff"]), 6),
            "max_kappa_eff": round(max(d["kappa_eff"]), 6),
        }

    linf_ratios = [cs["linf_over_sqrtr"] for cs in curve_summaries]
    out = {
        "ok": True,
        "curves_certified": len(CURVES),
        "bit_sizes": sorted({c["bits"] for c in CURVES}),
        "exhaustive_cells_checked": exhaustive_cells_checked,
        "exhaustive_mismatches": exhaustive_mismatches,
        "zero_overlap_below_linf_all_pass": zero_overlap_below_linf_all_pass,
        "linf_over_sqrtr_min": round(min(linf_ratios), 5),
        "linf_over_sqrtr_median": round(statistics.median(linf_ratios), 5),
        "linf_over_sqrtr_max": round(max(linf_ratios), 5),
        "exact_zero_overlap_at_ratio_0_5": (agg_crossover["0.5"]["max_rho_lam"] == 0.0),
        "exact_zero_overlap_at_ratio_1_0": (agg_crossover["1.0"]["max_rho_lam"] == 0.0),
        "all_eisenstein_balls_g6_closed_and_injective": all(
            b["g6_closed"] and b["nonzero_div_6"] and b["injective_mod_r"] for b in ball_sweep
        ),
        "aggregate_crossover": agg_crossover,
        "macro_alpha_crossover_16_18b": macro_summary,
        "eisenstein_ball_sweep_32b": ball_sweep,
        "curves": curve_summaries,
        "no_sub_sqrt_claim": True,
        "runtime_s": round(time.time() - t0, 3),
    }
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
