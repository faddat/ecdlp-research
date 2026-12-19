#!/usr/bin/env python3
"""
T-1733 Verification & Refutation Benchmark:
Fruitless-cycle restart overhead of phi-class Pollard rho on j=0 CM curves.

Tests the exact T-1733 protocol (r-adding walk, J=8 branches, DP fraction
theta = 4/sqrt(r), canonical orbit representative min x, restart on degenerate
collisions) on certified prime-order j=0 curves y^2 = x^3 + b (p = 1 mod 3)
across r ~ 2^20, 2^22, 2^24 (60 fresh instances/size) plus 2^26 scaling check,
comparing against plain rho and a J ~ r^(1/4) constant-overhead control arm.

Pure Python 3 stdlib; deterministic; verifies [n]P == Q on 100% of solves.
"""
import json
import math
import random
import time

# ---------------------------------------------------------------------------
# Number theory & certified j=0 elliptic curve generation
# ---------------------------------------------------------------------------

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


def tonelli_shanks(n: int, p: int):
    n %= p
    if n == 0:
        return 0
    if pow(n, (p - 1) // 2, p) != 1:
        return None
    if p % 4 == 3:
        return pow(n, (p + 1) // 4, p)
    q, s = p - 1, 0
    while q % 2 == 0:
        q //= 2
        s += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1:
        z += 1
    m, c, t, r = s, pow(z, q, p), pow(n, q, p), pow(n, (q + 1) // 2, p)
    while t != 1:
        i, tmp = 0, t
        while tmp != 1:
            tmp = (tmp * tmp) % p
            i += 1
        b = pow(c, 1 << (m - i - 1), p)
        m, c, t, r = i, (b * b) % p, (t * b * b) % p, (r * b) % p
    return r


def cornacchia_3(p: int):
    """Solve 4p = t^2 + 3 v^2 for prime p = 1 mod 3."""
    r0 = tonelli_shanks(-3, p)
    if r0 is None:
        return None
    x0 = r0 if r0 % 2 == 1 else p - r0
    a, b = 2 * p, x0
    lim = math.isqrt(4 * p)
    while b > lim:
        a, b = b, a % b
    rem = 4 * p - b * b
    if rem % 3 != 0:
        return None
    v = math.isqrt(rem // 3)
    return (b, v) if v * v == rem // 3 else None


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
        lam = (3 * x1 * x1) * pow(2 * y1, -1, p) % p
    else:
        lam = (y2 - y1) * pow(x2 - x1, -1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def ec_mul(k: int, P, p: int):
    R = None
    Q = P
    while k > 0:
        if k & 1:
            R = ec_add(R, Q, p)
        Q = ec_add(Q, Q, p)
        k >>= 1
    return R


def find_certified_j0_curves(target: int, count: int = 6):
    """Find count distinct certified prime-order j=0 curves with r near target."""
    curves = []
    p = target - (target % 6) + 1
    while len(curves) < count:
        p += 6
        if p <= 37 or not is_prime(p):
            continue
        cv = cornacchia_3(p)
        if not cv:
            continue
        t, v = cv
        cands = [p + 1 - t, p + 1 + t]
        for s1 in (-1, 1):
            for s2 in (-1, 1):
                if (t + s2 * 3 * v) % 2 == 0:
                    cands.append(p + 1 + s1 * (t + s2 * 3 * v) // 2)
        porders = [
            r for r in set(cands)
            if is_prime(r) and abs(r - (p + 1)) < 2 * math.isqrt(p) and r != p and r % 3 == 1
        ]
        if not porders:
            continue
        beta = next(
            pow(g, (p - 1) // 3, p)
            for g in range(2, 200)
            if pow(g, (p - 1) // 3, p) != 1
        )
        for b in range(1, 40):
            if (27 * b * b) % p == 0:
                continue
            P = None
            for x in range(1, 100):
                y = tonelli_shanks(x * x * x + b, p)
                if y is not None and y != 0:
                    P = (x, y)
                    break
            if P is None:
                continue
            found = False
            for r in porders:
                if ec_mul(r, P, p) is None:
                    # Hasse uniqueness certifies #E(F_p) = r because 2r > p+1+2*sqrt(p)
                    assert 2 * r > p + 1 + 2 * math.isqrt(p) + 2
                    assert (P[1] * P[1] - (P[0] ** 3 + b)) % p == 0
                    phiP = ((beta * P[0]) % p, P[1])
                    for g in range(2, 200):
                        cand = pow(g, (r - 1) // 3, r)
                        if cand != 1:
                            for lam in (cand, (cand * cand) % r):
                                if ec_mul(lam, P, p) == phiP:
                                    assert (beta * beta + beta + 1) % p == 0
                                    assert (lam * lam + lam + 1) % r == 0
                                    curves.append({
                                        "p": p, "b": b, "r": r,
                                        "P": P, "beta": beta, "lam": lam,
                                    })
                                    found = True
                                    break
                            if found:
                                break
                if found:
                    break
            if found:
                break
    return curves


# ---------------------------------------------------------------------------
# Walk & DP Pollard rho solvers
# ---------------------------------------------------------------------------

def h_hash(x: int, y: int, J: int) -> int:
    z = (x * 0x9E3779B97F4A7C15 ^ (y * 0xBF58476D1CE4E5B9)) & 0xFFFFFFFFFFFFFFFF
    z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & 0xFFFFFFFFFFFFFFFF
    z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & 0xFFFFFFFFFFFFFFFF
    return ((z ^ (z >> 31)) & 0xFFFFFFFFFFFFFFFF) % J


def is_dp(x: int, y: int, thresh_64: int) -> bool:
    z = (x * 0x517CC1B727220A95 ^ (y * 0x2545F4914F6CDD1D)) & 0xFFFFFFFFFFFFFFFF
    z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & 0xFFFFFFFFFFFFFFFF
    z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & 0xFFFFFFFFFFFFFFFF
    return ((z ^ (z >> 31)) & 0xFFFFFFFFFFFFFFFF) < thresh_64


def canonicalize(pt, p: int, beta: int, lam: int, lam2: int, r: int, mode: str):
    if mode == "plain":
        return pt, 1
    x, y = pt
    x1 = (beta * x) % p
    x2 = (beta * x1) % p
    if x <= x1 and x <= x2:
        cx, cy, mult = x, y, 1
    elif x1 <= x and x1 <= x2:
        cx, cy, mult = x1, y, lam
    else:
        cx, cy, mult = x2, y, lam2
    if mode == "G6" and cy > p - cy:
        cy = p - cy
        mult = (-mult) % r
    return (cx, cy), mult


def solve_dp_rho(
    curve: dict,
    n_secret: int,
    *,
    mode: str = "G3",          # "plain" | "G3" | "G6"
    branch_mode: str = "hash", # "hash" | "xmod"
    J: int = 8,
    deg_before_trail_restart: int = 1,
    walk_reset_after_deg: int = 0,  # 0 = keep DP table; >0 = reset walk & DP table after k deg collisions
    max_ops: int = 0,
    seed: int = 1,
):
    p = curve["p"]
    r = curve["r"]
    P = curve["P"]
    beta = curve["beta"]
    lam = curve["lam"]
    lam2 = (lam * lam) % r
    Q = ec_mul(n_secret, P, p)
    rng = random.Random(seed)

    theta = 4.0 / math.sqrt(r)
    thresh_64 = int(theta * (1 << 64))

    def make_branches():
        pts, abs_ = [], []
        for _ in range(J):
            u = rng.randrange(1, r)
            v = rng.randrange(1, r)
            pts.append(ec_add(ec_mul(u, P, p), ec_mul(v, Q, p), p))
            abs_.append((u, v))
        return pts, abs_

    steps_pts, steps_ab = make_branches()
    dp_table = {}
    total_ops = 0
    trails_started = 0
    trails_fc = 0
    trails_dp = 0
    deg_since_walk_reset = 0
    walk_resets = 0
    fc_periods = {}

    while True:
        if max_ops and total_ops >= max_ops:
            return {
                "solved": False, "ops": total_ops,
                "trails": trails_started, "trails_fc": trails_fc,
                "trails_dp": trails_dp, "walk_resets": walk_resets,
                "fc_periods": fc_periods,
            }
        trails_started += 1
        a = rng.randrange(1, r)
        b = rng.randrange(1, r)
        X0 = ec_add(ec_mul(a, P, p), ec_mul(b, Q, p), p)
        if X0 is None:
            continue
        X, mult = canonicalize(X0, p, beta, lam, lam2, r, mode)
        a = (a * mult) % r
        b = (b * mult) % r

        seen = {X: (0, a, b)}
        step_in_trail = 0
        deg_in_trail = 0

        while True:
            if max_ops and total_ops >= max_ops:
                break
            if is_dp(X[0], X[1], thresh_64):
                trails_dp += 1
                if X in dp_table:
                    a0, b0 = dp_table[X]
                    db = (b - b0) % r
                    if db != 0:
                        sol = ((a0 - a) * pow(db, -1, r)) % r
                        assert sol == n_secret and ec_mul(sol, P, p) == Q
                        return {
                            "solved": True, "ops": total_ops,
                            "trails": trails_started, "trails_fc": trails_fc,
                            "trails_dp": trails_dp, "walk_resets": walk_resets,
                            "fc_periods": fc_periods,
                        }
                    else:
                        trails_fc += 1
                        deg_since_walk_reset += 1
                        if walk_reset_after_deg and deg_since_walk_reset >= walk_reset_after_deg:
                            dp_table.clear()
                            steps_pts, steps_ab = make_branches()
                            deg_since_walk_reset = 0
                            walk_resets += 1
                        break
                else:
                    dp_table[X] = (a, b)
                    break

            j = (X[0] % J) if branch_mode == "xmod" else h_hash(X[0], X[1], J)
            u, v = steps_ab[j]
            Y = ec_add(X, steps_pts[j], p)
            total_ops += 1
            step_in_trail += 1
            a = (a + u) % r
            b = (b + v) % r
            if Y is None:
                trails_fc += 1
                break
            X, mult = canonicalize(Y, p, beta, lam, lam2, r, mode)
            a = (a * mult) % r
            b = (b * mult) % r

            if X in seen:
                prev_step, pa, pb = seen[X]
                db = (b - pb) % r
                if db != 0:
                    sol = ((pa - a) * pow(db, -1, r)) % r
                    assert sol == n_secret and ec_mul(sol, P, p) == Q
                    return {
                        "solved": True, "ops": total_ops,
                        "trails": trails_started, "trails_fc": trails_fc,
                        "trails_dp": trails_dp, "walk_resets": walk_resets,
                        "fc_periods": fc_periods,
                    }
                else:
                    deg_in_trail += 1
                    period = step_in_trail - prev_step
                    if deg_in_trail == 1:
                        fc_periods[period] = fc_periods.get(period, 0) + 1
                    if deg_in_trail >= deg_before_trail_restart:
                        trails_fc += 1
                        deg_since_walk_reset += 1
                        if walk_reset_after_deg and deg_since_walk_reset >= walk_reset_after_deg:
                            dp_table.clear()
                            steps_pts, steps_ab = make_branches()
                            deg_since_walk_reset = 0
                            walk_resets += 1
                        break
                    else:
                        # Continue traversing the cycle until deg_before_trail_restart hits
                        seen[X] = (step_in_trail, a, b)
            else:
                seen[X] = (step_in_trail, a, b)


# ---------------------------------------------------------------------------
# Exact statistics (pure Python stdlib)
# ---------------------------------------------------------------------------

def t_cdf_two_sided_p(t_abs: float, df: int) -> float:
    """Two-sided Student-t p-value via adaptive Simpson integration on [0, t_abs]."""
    if df <= 0 or math.isnan(t_abs):
        return 1.0
    if t_abs == 0.0:
        return 1.0
    # Log-constant of Student-t PDF
    log_c = math.lgamma((df + 1) / 2.0) - math.lgamma(df / 2.0) - 0.5 * math.log(df * math.pi)
    c = math.exp(log_c)
    def pdf(u):
        return c * ((1.0 + (u * u) / df) ** (-(df + 1) / 2.0))
    # Integrate tail [t_abs, inf) via u = t_abs + tan(theta), theta in [0, pi/2)
    n = 2000
    a, b = 0.0, math.pi / 2.0 - 1e-12
    h = (b - a) / n
    s = 0.0
    for i in range(n + 1):
        th = a + i * h
        ct = math.cos(th)
        if ct < 1e-12:
            val = 0.0
        else:
            u = t_abs + math.tan(th)
            val = pdf(u) / (ct * ct)
        w = 1 if (i == 0 or i == n) else (4 if i % 2 == 1 else 2)
        s += w * val
    tail = s * h / 3.0
    return max(0.0, min(1.0, 2.0 * tail))


def t_crit_95(df: int) -> float:
    """95% two-sided Student-t critical value via bisection."""
    lo, hi = 1.9, 13.0
    for _ in range(50):
        mid = 0.5 * (lo + hi)
        if t_cdf_two_sided_p(mid, df) > 0.05:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def ols_regression(xs, ys):
    n = len(xs)
    mx = sum(xs) / n
    my = sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    slope = sxy / sxx
    intercept = my - slope * mx
    rss = sum((y - (intercept + slope * x)) ** 2 for x, y in zip(xs, ys))
    df = n - 2
    se_slope = math.sqrt((rss / df) / sxx)
    if se_slope == 0.0:
        t_stat = 0.0
        p_two = 1.0
    else:
        t_stat = slope / se_slope
        p_two = t_cdf_two_sided_p(abs(t_stat), df)
    tc = t_crit_95(df)
    return {
        "n": n, "df": df,
        "slope": round(slope, 6),
        "intercept": round(intercept, 6),
        "se_slope": round(se_slope, 6),
        "ci95_low": round(slope - tc * se_slope, 6),
        "ci95_high": round(slope + tc * se_slope, 6),
        "t_stat": round(t_stat, 3),
        "p_two_sided": float(f"{p_two:.3e}"),
        "sig_positive_95": bool((slope - tc * se_slope) > 0.0),
    }


def summarize_samples(vals):
    n = len(vals)
    mean = sum(vals) / n
    svals = sorted(vals)
    med = svals[n // 2] if n % 2 == 1 else 0.5 * (svals[n // 2 - 1] + svals[n // 2])
    var = sum((v - mean) ** 2 for v in vals) / (n - 1) if n > 1 else 0.0
    se = math.sqrt(var / n)
    tc = t_crit_95(n - 1) if n > 1 else 1.96
    return {
        "n": n,
        "mean": round(mean, 4),
        "median": round(med, 4),
        "se": round(se, 4),
        "ci95": [round(mean - tc * se, 4), round(mean + tc * se, 4)],
    }


# ---------------------------------------------------------------------------
# Main experiment
# ---------------------------------------------------------------------------

def main():
    t0 = time.time()
    sizes_main = [20, 22, 24]
    sizes_ext = [20, 22, 24, 26]
    curves_by_bits = {bits: find_certified_j0_curves(1 << bits, count=6) for bits in sizes_ext}

    # Build deterministic fresh instances (60/size for 20,22,24; 30 for 26)
    instances_by_bits = {}
    for bits in sizes_ext:
        n_inst = 60 if bits <= 24 else 30
        insts = []
        rng = random.Random(20261219 + bits * 1009)
        cs = curves_by_bits[bits]
        for idx in range(n_inst):
            c = cs[idx % len(cs)]
            n_sec = rng.randrange(2, c["r"] - 1)
            walk_seed = rng.randrange(1, 1 << 31)
            insts.append((c, n_sec, walk_seed))
        instances_by_bits[bits] = insts

    arms = [
        ("G3_dp_restart_1",    dict(mode="G3",    branch_mode="hash", J_fn=lambda r: 8, deg=1, wreset=0), sizes_ext),
        ("G3_dp_3deg_trail",   dict(mode="G3",    branch_mode="hash", J_fn=lambda r: 8, deg=3, wreset=0), sizes_ext),
        ("G3_xmod_restart_1",  dict(mode="G3",    branch_mode="xmod", J_fn=lambda r: 8, deg=1, wreset=0), sizes_main),
        ("G6_dp_restart_1",    dict(mode="G6",    branch_mode="hash", J_fn=lambda r: 8, deg=1, wreset=0), sizes_main),
        ("plain_rho_J8",       dict(mode="plain", branch_mode="hash", J_fn=lambda r: 8, deg=1, wreset=0), sizes_ext),
        ("G3_control_scaled_J",dict(mode="G3",    branch_mode="hash", J_fn=lambda r: max(8, math.ceil(0.5 * (r ** 0.25))), deg=1, wreset=0), sizes_ext),
    ]

    report = {
        "curves": {
            str(b): [{"p": c["p"], "b": c["b"], "r": c["r"], "beta": c["beta"], "lam": c["lam"]} for c in cs]
            for b, cs in curves_by_bits.items()
        },
        "arms": {},
    }

    total_verified_solves = 0
    for name, cfg, bit_list in arms:
        arm_out = {"by_bits": {}}
        reg_log2r, reg_r, reg_r14 = [], [], []
        reg_ops, reg_rr, reg_rpd = [], [], []

        for bits in bit_list:
            ops_norm = []
            ops_over_floor = []
            rr_inst = []
            dp_succ_inst = []
            rpd_inst = []
            restarts_per_solve = []
            sum_trails = 0
            sum_fc = 0
            sum_dp = 0
            agg_periods = {}
            J_used = None
            solved_cnt = 0

            for (c, n_sec, wseed) in instances_by_bits[bits]:
                J_val = cfg["J_fn"](c["r"])
                J_used = J_val
                res = solve_dp_rho(
                    c, n_sec,
                    mode=cfg["mode"], branch_mode=cfg["branch_mode"], J=J_val,
                    deg_before_trail_restart=cfg["deg"],
                    walk_reset_after_deg=cfg["wreset"],
                    seed=wseed,
                )
                assert res["solved"]
                solved_cnt += 1
                total_verified_solves += 1
                sr = math.sqrt(c["r"])
                on = res["ops"] / sr
                ops_norm.append(on)
                ops_over_floor.append(res["ops"] / math.sqrt(math.pi * c["r"] / 6.0))
                rr = res["trails_fc"] / res["trails"]
                rr_inst.append(rr)
                dp_succ_inst.append(res["trails_dp"] / res["trails"])
                rpd = res["trails_fc"] / max(1, res["trails_dp"])
                rpd_inst.append(rpd)
                restarts_per_solve.append(res["trails_fc"])
                sum_trails += res["trails"]
                sum_fc += res["trails_fc"]
                sum_dp += res["trails_dp"]
                for k, v in res["fc_periods"].items():
                    agg_periods[k] = agg_periods.get(k, 0) + v

                if bits in sizes_main:
                    reg_log2r.append(math.log2(c["r"]))
                    reg_r.append(c["r"] / 1e6)
                    reg_r14.append(c["r"] ** 0.25)
                    reg_ops.append(on)
                    reg_rr.append(rr)
                    reg_rpd.append(rpd)

            top_p = sorted(agg_periods.items(), key=lambda kv: -kv[1])[:5]
            arm_out["by_bits"][str(bits)] = {
                "instances": solved_cnt,
                "J": J_used,
                "ops_per_sqrt_r": summarize_samples(ops_norm),
                "ops_over_sqrt_pi_r_6": summarize_samples(ops_over_floor),
                "restart_rate_inst": summarize_samples(rr_inst),
                "restart_rate_pooled": round(sum_fc / sum_trails, 4),
                "dp_success_rate_pooled": round(sum_dp / sum_trails, 4),
                "restarts_per_dp_pooled": round(sum_fc / max(1, sum_dp), 4),
                "restarts_per_solve": summarize_samples(restarts_per_solve),
                "top_fc_periods": top_p,
            }

        arm_out["regression_20_24"] = {
            "ops_vs_log2r": ols_regression(reg_log2r, reg_ops),
            "ops_vs_r_millions": ols_regression(reg_r, reg_ops),
            "ops_vs_r_quarter": ols_regression(reg_r14, reg_ops),
            "restart_rate_vs_log2r": ols_regression(reg_log2r, reg_rr),
            "restarts_per_dp_vs_r_quarter": ols_regression(reg_r14, reg_rpd),
        }
        report["arms"][name] = arm_out

    # Dedicated check: full walk+DP-table reset after 3 degenerate collisions (capped at 40*sqrt(r))
    wreset_out = {}
    for bits in sizes_main:
        solved_c, capped_c = 0, 0
        ops_all, resets_all = [], []
        for (c, n_sec, wseed) in instances_by_bits[bits][:30]:
            cap = int(40 * math.sqrt(c["r"]))
            res = solve_dp_rho(
                c, n_sec, mode="G3", branch_mode="hash", J=8,
                deg_before_trail_restart=1, walk_reset_after_deg=3,
                max_ops=cap, seed=wseed,
            )
            if res["solved"]:
                solved_c += 1
                total_verified_solves += 1
            else:
                capped_c += 1
            ops_all.append(res["ops"] / math.sqrt(c["r"]))
            resets_all.append(res["walk_resets"])
        wreset_out[str(bits)] = {
            "trials": 30, "solved_before_40sqrtr": solved_c, "capped": capped_c,
            "mean_ops_per_sqrt_r_lower_bound": round(sum(ops_all) / len(ops_all), 3),
            "mean_walk_resets": round(sum(resets_all) / len(resets_all), 2),
        }
    report["full_walk_reset_after_3deg"] = wreset_out
    report["total_verified_solves"] = total_verified_solves
    report["elapsed_s"] = round(time.time() - t0, 2)

    # Human-readable summary table
    print("=== T-1733 EXPERIMENTAL RESULTS ===")
    for name, arm in report["arms"].items():
        print(f"\nArm: {name}")
        for bits, row in arm["by_bits"].items():
            o = row["ops_per_sqrt_r"]
            print(
                f"  2^{bits} (n={row['instances']}, J={row['J']:2d}): "
                f"ops/sqrt(r)={o['mean']:.3f} {o['ci95']} | "
                f"ops/sqrt(pi*r/6)={row['ops_over_sqrt_pi_r_6']['mean']:.3f} | "
                f"rr_pool={row['restart_rate_pooled']:.3f} | "
                f"dp_succ={row['dp_success_rate_pooled']:.3f} | "
                f"fc/dp={row['restarts_per_dp_pooled']:.3f} | "
                f"fc/solve={row['restarts_per_solve']['mean']:.1f} | "
                f"periods={row['top_fc_periods'][:3]}"
            )
        reg = arm["regression_20_24"]
        rl = reg["ops_vs_log2r"]
        rr_lin = reg["ops_vs_r_millions"]
        rrr = reg["restart_rate_vs_log2r"]
        print(
            f"  OLS 2^20..2^24 ops/sqrt(r) vs log2(r): slope={rl['slope']:.4f} "
            f"[{rl['ci95_low']:.4f}, {rl['ci95_high']:.4f}], t={rl['t_stat']}, p={rl['p_two_sided']:.2e}, sig_pos={rl['sig_positive_95']}"
        )
        print(
            f"  OLS 2^20..2^24 ops/sqrt(r) vs r(M):    slope={rr_lin['slope']:.4f} "
            f"[{rr_lin['ci95_low']:.4f}, {rr_lin['ci95_high']:.4f}], t={rr_lin['t_stat']}, p={rr_lin['p_two_sided']:.2e}, sig_pos={rr_lin['sig_positive_95']}"
        )
        print(
            f"  OLS 2^20..2^24 restart_rate vs log2(r): slope={rrr['slope']:.4f} "
            f"[{rrr['ci95_low']:.4f}, {rrr['ci95_high']:.4f}], t={rrr['t_stat']}, p={rrr['p_two_sided']:.2e}"
        )

    print("\nFull-walk+DP-table reset after 3 degenerate collisions (cap 40*sqrt(r)):")
    for bits, row in wreset_out.items():
        print(f"  2^{bits}: solved={row['solved_before_40sqrtr']}/{row['trials']}, capped={row['capped']}, lower_bound_ops/sqrt(r)={row['mean_ops_per_sqrt_r_lower_bound']}, mean_walk_resets={row['mean_walk_resets']}")

    print(f"\nTotal verified solves: {total_verified_solves}, elapsed: {report['elapsed_s']}s")

    import sys
    if "--save" in sys.argv:
        idx = sys.argv.index("--save")
        with open(sys.argv[idx + 1], "w") as f:
            json.dump(report, f, indent=2)

    # Compact machine-readable final line for sandbox reproduction
    compact = {
        "ok": True,
        "hypothesis_refuted": bool(
            report["arms"]["G3_dp_restart_1"]["regression_20_24"]["ops_vs_log2r"]["sig_positive_95"]
            and report["arms"]["G3_dp_restart_1"]["regression_20_24"]["ops_vs_r_millions"]["sig_positive_95"]
            and report["arms"]["G3_dp_3deg_trail"]["regression_20_24"]["ops_vs_log2r"]["sig_positive_95"]
            and report["arms"]["G3_xmod_restart_1"]["regression_20_24"]["ops_vs_log2r"]["sig_positive_95"]
            and report["arms"]["G6_dp_restart_1"]["regression_20_24"]["ops_vs_log2r"]["sig_positive_95"]
            and not report["arms"]["plain_rho_J8"]["regression_20_24"]["ops_vs_log2r"]["sig_positive_95"]
            and not report["arms"]["G3_control_scaled_J"]["regression_20_24"]["ops_vs_log2r"]["sig_positive_95"]
        ),
        "total_verified_solves": total_verified_solves,
        "g3_restart1_ops_20_22_24": [
            report["arms"]["G3_dp_restart_1"]["by_bits"][b]["ops_per_sqrt_r"]["mean"]
            for b in ("20", "22", "24")
        ],
        "g3_restart1_rr_20_22_24": [
            report["arms"]["G3_dp_restart_1"]["by_bits"][b]["restart_rate_pooled"]
            for b in ("20", "22", "24")
        ],
        "g6_restart1_ops_20_22_24": [
            report["arms"]["G6_dp_restart_1"]["by_bits"][b]["ops_per_sqrt_r"]["mean"]
            for b in ("20", "22", "24")
        ],
        "control_scaled_J_ops_20_22_24": [
            report["arms"]["G3_control_scaled_J"]["by_bits"][b]["ops_per_sqrt_r"]["mean"]
            for b in ("20", "22", "24")
        ],
    }
    print("ECDLP_RESULT_JSON: " + json.dumps(compact))


if __name__ == "__main__":
    main()
