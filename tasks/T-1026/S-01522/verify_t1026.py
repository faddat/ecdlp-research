#!/usr/bin/env python3
"""
Pure-stdlib verification and calibration script for T-1026 (R16.3):
Multi-target preprocessing lower bounds vs measured R4.1 Hellman tradeoff and R4.2 batch rho.

Runs in < 20s using only the Python standard library.
- Re-verifies primality of p, r and curve order [r]G = O on the S-01188 24-bit curve.
- Recomputes the exact S-01188 (R4.1) bivariate OLS fit and 95% CIs from scratch.
- Live-runs Experiment 1 (shared-table multi-target amortization for M in {1, 4, 16, 64}
  at fixed W_pre = 512 * 150 = 76800) with every recovered log verified by [n]G == Q.
- Live-runs Experiment 2 (unconfounded 2x2 factorial: L in {50, 150} x {16x75, 4x300}
  at matched T_tot = 1200 and matched W_pre per L-slice) with every log verified by [n]G == Q.
"""

import json
import math
import random
import time

# ---------------------------------------------------------------------------
# 1. Curve arithmetic on the certified S-01188 24-bit prime-order j=0 curve
# ---------------------------------------------------------------------------
P = 16777213
A_COEFF = 0
B_COEFF = 7
R = 16770451  # prime group order of y^2 = x^3 + 7 over F_16777213


def is_prime(n: int) -> bool:
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = 3
    while d * d <= n:
        if n % d == 0:
            return False
        d += 2
    return True


def ec_add(p1, p2):
    if p1 is None:
        return p2
    if p2 is None:
        return p1
    x1, y1 = p1
    x2, y2 = p2
    if x1 == x2:
        if (y1 + y2) % P == 0:
            return None
        lam = (3 * x1 * x1 + A_COEFF) * pow(2 * y1, P - 2, P) % P
    else:
        lam = (y2 - y1) * pow(x2 - x1, P - 2, P) % P
    x3 = (lam * lam - x1 - x2) % P
    y3 = (lam * (x1 - x3) - y1) % P
    return (x3, y3)


def ec_mul(k: int, pt):
    k %= R
    res = None
    acc = pt
    while k:
        if k & 1:
            res = ec_add(res, acc)
        acc = ec_add(acc, acc)
        k >>= 1
    return res


def mod_sqrt(n: int, p: int):
    """Tonelli-Shanks square root mod odd prime p."""
    n %= p
    if n == 0:
        return 0
    if pow(n, (p - 1) // 2, p) != 1:
        return None
    q, s = p - 1, 0
    while q % 2 == 0:
        q //= 2
        s += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1:
        z += 1
    m, c, t, r = s, pow(z, q, p), pow(n, q, p), pow(n, (q + 1) // 2, p)
    while t != 1:
        i = 1
        t2i = (t * t) % p
        while t2i != 1:
            t2i = (t2i * t2i) % p
            i += 1
        b = pow(c, 1 << (m - i - 1), p)
        m = i
        c = (b * b) % p
        t = (t * c) % p
        r = (r * b) % p
    return r


def find_generator():
    for x in range(1, 200):
        rhs = (x * x * x + B_COEFF) % P
        y = mod_sqrt(rhs, P)
        if y is not None and (y * y) % P == rhs:
            G = (x, y)
            if ec_mul(R, G) is None:
                return G
    raise RuntimeError("Generator not found")


# ---------------------------------------------------------------------------
# 2. Exact R4.1 (S-01188) bivariate OLS fit & 95% confidence intervals
# ---------------------------------------------------------------------------
S01188_CELLS = [
    # (bits, r, S_entries, T_hunt, successes, trials, T50_est)
    (24, 16770451, 256, 213, 15, 30, 213.0),
    (24, 16770451, 512, 150, 24, 30, 98.4),
    (24, 16770451, 1024, 106, 17, 30, 96.5),
    (26, 67096069, 406, 338, 16, 30, 322.3),
    (26, 67096069, 812, 239, 17, 30, 217.6),
    (26, 67096069, 1624, 169, 19, 30, 140.5),
    (28, 268402669, 645, 537, 13, 30, 593.2),
    (28, 268402669, 1290, 379, 12, 30, 441.5),
    (28, 268402669, 2580, 268, 23, 30, 185.0),
    (30, 1073678797, 1024, 852, 18, 30, 741.0),
    (30, 1073678797, 2048, 602, 17, 30, 548.1),
    (30, 1073678797, 4096, 426, 17, 30, 387.8),
]


def solve_linear_system(mat, vec):
    n = len(vec)
    M = [row[:] + [vec[i]] for i, row in enumerate(mat)]
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(M[r][col]))
        M[col], M[piv] = M[piv], M[col]
        d = M[col][col]
        for j in range(col, n + 1):
            M[col][j] /= d
        for r in range(n):
            if r != col:
                f = M[r][col]
                for j in range(col, n + 1):
                    M[r][j] -= f * M[col][j]
    return [M[i][n] for i in range(n)]


def invert_3x3(A):
    cols = []
    for i in range(3):
        e = [1.0 if j == i else 0.0 for j in range(3)]
        cols.append(solve_linear_system(A, e))
    return [[cols[j][i] for j in range(3)] for i in range(3)]


def recompute_r41_ols():
    xs = []
    ys = []
    for _bits, r, s_ent, t_hunt, succ, trials, _t50_rep in S01188_CELLS:
        p_hat = succ / trials
        t50 = t_hunt * math.sqrt(math.log(2.0) / (-math.log(1.0 - p_hat)))
        xs.append([1.0, math.log(s_ent), math.log(r)])
        ys.append(math.log(t50))
    n = len(ys)
    df = n - 3
    xtx = [[sum(xs[k][i] * xs[k][j] for k in range(n)) for j in range(3)] for i in range(3)]
    xty = [sum(xs[k][i] * ys[k] for k in range(n)) for i in range(3)]
    beta = solve_linear_system(xtx, xty)
    resid = [ys[k] - sum(xs[k][j] * beta[j] for j in range(3)) for k in range(n)]
    rss = sum(e * e for e in resid)
    sigma2 = rss / df
    cov = invert_3x3(xtx)
    se = [math.sqrt(sigma2 * cov[j][j]) for j in range(3)]
    # Exact two-sided 95% Student-t critical value for df = 9
    t_crit = 2.2621571627409915
    return {
        "n_cells": n,
        "df": df,
        "intercept": round(beta[0], 4),
        "b_S": round(beta[1], 4),
        "b_S_ci95": [round(beta[1] - t_crit * se[1], 4), round(beta[1] + t_crit * se[1], 4)],
        "c_r": round(beta[2], 4),
        "c_r_ci95": [round(beta[2] - t_crit * se[2], 4), round(beta[2] + t_crit * se[2], 4)],
        "residual_sd": round(math.sqrt(sigma2), 4),
        "ci_b_contains_neg_half": (beta[1] - t_crit * se[1] <= -0.5 <= beta[1] + t_crit * se[1]),
        "ci_c_contains_pos_half": (beta[2] - t_crit * se[2] <= 0.5 <= beta[2] + t_crit * se[2]),
    }


# ---------------------------------------------------------------------------
# 3. Hellman / rainbow-style r-adding table builder & online solver
# ---------------------------------------------------------------------------
def build_walk_steps(G, seed: int):
    rng = random.Random(seed)
    cs = [rng.randrange(1, R) for _ in range(8)]
    pts = [ec_mul(c, G) for c in cs]
    return cs, pts


def build_hellman_table(G, cs, pts, S_entries: int, L: int, seed: int):
    rng = random.Random(seed)
    table = {}
    for _ in range(S_entries):
        x0 = rng.randrange(1, R)
        cur = ec_mul(x0, G)
        acc = x0
        for _step in range(L):
            if cur is None:
                j = 0
            else:
                j = (cur[0] * 31 + cur[1] * 17) & 7
            cur = ec_add(cur, pts[j])
            acc = (acc + cs[j]) % R
        if cur is not None:
            table[cur] = acc
    return table


def solve_target_online(G, Q, cs, pts, table, max_steps: int):
    """Run up to max_steps of the r-adding walk from Q; return (recovered_log, steps_used)."""
    cur = Q
    offset = 0
    for step in range(1, max_steps + 1):
        if cur in table:
            cand = (table[cur] - offset) % R
            if ec_mul(cand, G) == Q:
                return cand, step
        if cur is None:
            j = 0
        else:
            j = (cur[0] * 31 + cur[1] * 17) & 7
        cur = ec_add(cur, pts[j])
        offset = (offset + cs[j]) % R
    if cur in table:
        cand = (table[cur] - offset) % R
        if ec_mul(cand, G) == Q:
            return cand, max_steps
    return None, max_steps


def main():
    t0 = time.time()
    # 0. Certify curve
    assert is_prime(P), "p not prime"
    assert is_prime(R), "r not prime"
    G = find_generator()
    assert (G[1] * G[1] - (G[0] ** 3 + B_COEFF)) % P == 0
    assert ec_mul(R, G) is None
    assert ec_mul(1, G) == G

    # 1. Recompute R4.1 OLS fit
    r41_fit = recompute_r41_ols()
    assert r41_fit["ci_b_contains_neg_half"]
    assert r41_fit["ci_c_contains_pos_half"]

    cs, pts = build_walk_steps(G, seed=20261217)
    verified_logs_total = 0

    # 2. Experiment 1: Shared-table multi-target amortization (fixed S_entries=512, L=150)
    S_ent = 512
    L_exp1 = 150
    W_pre_exp1 = S_ent * L_exp1  # 76,800 group ops
    # Each stored endpoint (24-bit x + 1-bit y + 24-bit dlog = 49 bits) -> S_bits ~ 25,088
    S_bits_exp1 = S_ent * 49
    T_cap_exp1 = 300  # T_hunt = 150, plus up to L = 150 chain completion steps
    table_150 = build_hellman_table(G, cs, pts, S_ent, L_exp1, seed=102601)

    exp1_rows = []
    rng_exp1 = random.Random(102602)
    batch_counts = {1: 40, 4: 25, 16: 12, 64: 5}
    for M in (1, 4, 16, 64):
        n_batches = batch_counts[M]
        solved_per_batch = []
        steps_per_batch = []
        for _ in range(n_batches):
            solved_b = 0
            steps_b = 0
            for _j in range(M):
                sec = rng_exp1.randrange(1, R)
                Q = ec_mul(sec, G)
                cand, used = solve_target_online(G, Q, cs, pts, table_150, T_cap_exp1)
                steps_b += used
                if cand is not None:
                    assert cand == sec, "Discrete log mismatch"
                    assert ec_mul(cand, G) == Q, "[n]G != Q"
                    verified_logs_total += 1
                    solved_b += 1
            solved_per_batch.append(solved_b)
            steps_per_batch.append(steps_b)
        mean_solved = sum(solved_per_batch) / n_batches
        p_hat = mean_solved / M
        mean_on_steps = sum(steps_per_batch) / n_batches
        total_work_avg = W_pre_exp1 + mean_on_steps
        work_per_target = total_work_avg / M
        # Model A online upper bound (with S = S_bits_exp1 and T_per = T_cap_exp1)
        modelA_ub_per_target = min(1.0, (2.0 * S_bits_exp1 * (T_cap_exp1 + 2) ** 2) / R)
        assert p_hat <= modelA_ub_per_target + 1e-12
        # Hellman heuristic p_hell = 1 - exp(-S_ent * L * T_hunt / R) at T_hunt = 150
        p_hellman_pred = 1.0 - math.exp(-(S_ent * L_exp1 * 150) / R)
        exp1_rows.append({
            "M": M,
            "batches": n_batches,
            "W_pre": W_pre_exp1,
            "T_cap_per_target": T_cap_exp1,
            "mean_solved": round(mean_solved, 3),
            "p_hat": round(p_hat, 4),
            "p_hellman_pred": round(p_hellman_pred, 4),
            "modelA_online_ub_per_target": round(modelA_ub_per_target, 4),
            "mean_online_work": round(mean_on_steps, 1),
            "mean_total_work": round(total_work_avg, 1),
            "total_work_over_sqrt_Mr": round(total_work_avg / math.sqrt(M * R), 3),
            "work_per_target_over_sqrt_r": round(work_per_target / math.sqrt(R), 3),
        })

    # 3. Experiment 2: Clean unconfounded 2x2 design (L in {50, 150} x {16x75, 4x300})
    #    Matched T_tot = 1200 in all 4 arms; matched W_pre within each L-slice!
    table_50 = build_hellman_table(G, cs, pts, S_ent, 50, seed=102603)
    exp2_arms = {}
    n_pairs = 25
    rng_exp2 = random.Random(102604)
    # Generate 25 paired target pools of 16 targets each so arms are compared on identical targets
    target_pools = [
        [(sec, ec_mul(sec, G)) for sec in (rng_exp2.randrange(1, R) for _ in range(16))]
        for _ in range(n_pairs)
    ]

    for L_val, tbl in ((50, table_50), (150, table_150)):
        W_pre_val = S_ent * L_val
        for arm_name, M_arm, cap_arm in (("even_16x75", 16, 75), ("conc_4x300", 4, 300)):
            solved_counts = []
            steps_counts = []
            for pool in target_pools:
                s_cnt = 0
                st_cnt = 0
                for sec, Q in pool[:M_arm]:
                    cand, used = solve_target_online(G, Q, cs, pts, tbl, cap_arm)
                    st_cnt += used
                    if cand is not None:
                        assert cand == sec
                        assert ec_mul(cand, G) == Q
                        verified_logs_total += 1
                        s_cnt += 1
                solved_counts.append(s_cnt)
                steps_counts.append(st_cnt)
            key = f"L{L_val}_{arm_name}"
            exp2_arms[key] = {
                "L": L_val,
                "S_entries": S_ent,
                "W_pre": W_pre_val,
                "M_targets": M_arm,
                "T_per_target_cap": cap_arm,
                "T_tot_cap": M_arm * cap_arm,
                "batches": n_pairs,
                "total_solved": sum(solved_counts),
                "mean_solved_per_batch": round(sum(solved_counts) / n_pairs, 3),
                "mean_online_steps_per_batch": round(sum(steps_counts) / n_pairs, 1),
            }

    ratio_alloc_L50 = round(
        exp2_arms["L50_conc_4x300"]["total_solved"] / max(1, exp2_arms["L50_even_16x75"]["total_solved"]), 3
    )
    ratio_alloc_L150 = round(
        exp2_arms["L150_conc_4x300"]["total_solved"] / max(1, exp2_arms["L150_even_16x75"]["total_solved"]), 3
    )
    ratio_depth_even = round(
        exp2_arms["L150_even_16x75"]["total_solved"] / max(1, exp2_arms["L50_even_16x75"]["total_solved"]), 3
    )
    ratio_depth_conc = round(
        exp2_arms["L150_conc_4x300"]["total_solved"] / max(1, exp2_arms["L50_conc_4x300"]["total_solved"]), 3
    )

    elapsed = round(time.time() - t0, 2)
    out = {
        "ok": True,
        "curve_verified": True,
        "p": P,
        "r": R,
        "generator": list(G),
        "r41_ols_b_S": r41_fit["b_S"],
        "r41_ols_c_r": r41_fit["c_r"],
        "r41_ci_covers_theory": r41_fit["ci_b_contains_neg_half"] and r41_fit["ci_c_contains_pos_half"],
        "verified_logs_total": verified_logs_total,
        "exp1_M1_p_hat": exp1_rows[0]["p_hat"],
        "exp1_M64_work_per_target_over_sqrt_r": exp1_rows[-1]["work_per_target_over_sqrt_r"],
        "exp2_alloc_ratio_L50": ratio_alloc_L50,
        "exp2_alloc_ratio_L150": ratio_alloc_L150,
        "exp2_depth_ratio_even": ratio_depth_even,
        "exp2_depth_ratio_conc": ratio_depth_conc,
        "all_total_work_above_sqrt_r": all(row["mean_total_work"] > math.sqrt(R) for row in exp1_rows),
        "seconds": elapsed,
        "details": {
            "r41_fit": r41_fit,
            "exp1_amortization": exp1_rows,
            "exp2_factorial_2x2": exp2_arms,
        },
    }
    print("ECDLP_RESULT_JSON: " + json.dumps({k: v for k, v in out.items() if k != "details"}))
    with open("t1026_calibration.json", "w") as f:
        json.dump(out, f, indent=2)


if __name__ == "__main__":
    main()
