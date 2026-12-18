#!/usr/bin/env python3
"""
Deterministic pure-Python 3 stdlib experiment for D-09 (Additive Combinatorics & Spectral Graph Expansion):
G_2-Quotient Negation-Map Fruitless-Cycle Census and Bos-Kleinjung-Lenstra Escape Calibration
on certified 16-bit and 18-bit prime-order elliptic curves E(F_p):
1. Measures exact fruitless 2-cycle rate of naive G_2-quotient M-branch r-adding walks across
   M in {8, 16, 32, 64}, comparing directly against the Wiener-Zuccherato prediction 1/(2M) per
   canonical step (and 2-cycle trap rate before hitting a DP of density theta).
2. Implements deterministic 2-cycle lookahead escape (branch fallback j' = (j+1) mod M whenever
   x(X + S_j) == x(X_prev)) + DP collision recovery, verifying 100% [n]P == Q across 80 standard
   r-adding solves vs 80 G_2-quotient solves (40 per curve on 16-bit and 18-bit prime-order curves).
3. Directly measures the empirical collision constants c_std = steps/sqrt(r) (~sqrt(pi/2) = 1.253)
   vs c_G2 = steps/sqrt(r) (~sqrt(pi/4) = 0.886) and speedup ratio c_std / c_G2 (~sqrt(2) = 1.414).
"""
import hashlib
import json
import math
import time


def is_prime(n):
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
    while pow(z, (p - 1) // 2, p) == 1:
        z += 1
    m, c, t, r = s, pow(z, q, p), pow(a, q, p), pow(a, (q + 1) // 2, p)
    while t != 1:
        i, tmp = 1, (t * t) % p
        while tmp != 1:
            tmp = (tmp * tmp) % p
            i += 1
        b = pow(c, 1 << (m - i - 1), p)
        m, c, t, r = i, (b * b) % p, (t * b * b) % p, (r * b) % p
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
        lam = ((3 * x1 * x1 + a) * pow(2 * y1, -1, p)) % p
    else:
        lam = ((y2 - y1) * pow(x2 - x1, -1, p)) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def ec_mul(k, P, a, p):
    R = None
    Q = P
    while k > 0:
        if k & 1:
            R = ec_add(R, Q, a, p)
        Q = ec_add(Q, Q, a, p)
        k >>= 1
    return R


def det_rand(seed, bound):
    h = hashlib.sha256(seed.encode()).digest()
    return int.from_bytes(h, "big") % bound


def cornacchia_j0(p):
    r0 = sqrt_mod(-3, p)
    if r0 % 2 == 0:
        r0 = p - r0
    a0, b0 = 2 * p, r0
    lim = math.isqrt(4 * p)
    while b0 > lim:
        a0, b0 = b0, a0 % b0
    u = b0
    v = math.isqrt((4 * p - u * u) // 3)
    return u, v


def make_prime_order_j0(start_p):
    p = start_p
    while p % 6 != 1:
        p += 1
    while True:
        if is_prime(p):
            u, v = cornacchia_j0(p)
            ts = [u, -u, (u + 3 * v) // 2, -(u + 3 * v) // 2, (u - 3 * v) // 2, -(u - 3 * v) // 2]
            pr = [p + 1 - tc for tc in ts if is_prime(p + 1 - tc) and p + 1 - tc != p]
            if pr:
                for b in range(1, 30):
                    for xp in range(1, 60):
                        yp = sqrt_mod((xp * xp * xp + b) % p, p)
                        if yp is not None and yp != 0:
                            G = (xp, yp)
                            for r in pr:
                                if ec_mul(r, G, 0, p) is None:
                                    return p, 0, b, r, G
                            break
        p += 6


def canon_g2(X, a_c, b_c, r, p):
    """Canonicalize X into G_2 representative with y <= (p - 1) // 2; returns (X_can, sign in {+1, -1})."""
    if X is None:
        return None, 1
    if X[1] > (p - 1) // 2:
        return (X[0], p - X[1]), -1
    return X, 1


def build_steps(P, Q, a, p, r, M, seed):
    steps = []
    for j in range(M):
        cj = 1 + det_rand(f"{seed}:c:{j}", r - 1)
        dj = 1 + det_rand(f"{seed}:d:{j}", r - 1)
        SJ = ec_add(ec_mul(cj, P, a, p), ec_mul(dj, Q, a, p), a, p)
        steps.append((cj, dj, SJ))
    return steps


def measure_naive_g2_fruitless_2cycles(p, a_c, r, P, Q, M, n_steps=4000, seed="fc"):
    """Measure exact stationary density of fruitless 2-cycles across n_steps independent canonical
    points X in E(F_p)/G_2 under a naive M-branch r-adding walk:
    When X_1 = X_0 + S_j has y(X_1) > (p-1)/2 (prob 1/2), canonicalization maps X_1 -> -X_1 = -X_0 - S_j.
    If branch(-X_1) == j (prob 1/M), the next step is (-X_0 - S_j) + S_j = -X_0 (canonical rep X_0),
    forming a fruitless 2-cycle! Exact Wiener-Zuccherato stationary rate is 1 / (2M)."""
    steps = build_steps(P, Q, a_c, p, r, M, f"{seed}:{M}")
    M_mask = M - 1
    two_cycles = 0
    X = ec_mul(1 + det_rand(f"{seed}:{M}:init", r - 1), P, a_c, p)
    step_inc = ec_mul(1 + det_rand(f"{seed}:{M}:inc", r - 1), P, a_c, p)
    for st in range(n_steps):
        X = ec_add(X, step_inc, a_c, p)
        if X is None:
            X = ec_add(step_inc, step_inc, a_c, p)
        Xc, _ = canon_g2(X, 0, 0, r, p)
        j = ((Xc[0] * 2654435761) >> 5) & M_mask
        _, _, SJ = steps[j]
        X_next_raw = ec_add(Xc, SJ, a_c, p)
        if X_next_raw is None:
            continue
        X_next, sgn = canon_g2(X_next_raw, 0, 0, r, p)
        j2 = ((X_next[0] * 2654435761) >> 5) & M_mask
        if sgn == -1 and j2 == j:
            two_cycles += 1
    return two_cycles, n_steps


def solve_standard_rho_dp(p, a_c, r, P, Q, M, dp_mask, seed):
    """Standard (non-quotient) M-branch r-adding DP Pollard rho; returns (n_rec, steps)."""
    steps = build_steps(P, Q, a_c, p, r, M, f"std:{seed}")
    M_mask = M - 1
    dp_table = {}
    total_steps = 0
    ch = 0
    max_len = 8 * (dp_mask + 1)
    while True:
        a0 = 1 + det_rand(f"std:{seed}:a:{ch}", r - 1)
        b0 = 1 + det_rand(f"std:{seed}:b:{ch}", r - 1)
        ch += 1
        X = ec_add(ec_mul(a0, P, a_c, p), ec_mul(b0, Q, a_c, p), a_c, p)
        ca, cb = a0, b0
        for _ in range(max_len):
            j = 0 if X is None else (((X[0] * 2654435761) >> 5) & M_mask)
            cj, dj, SJ = steps[j]
            X = ec_add(X, SJ, a_c, p)
            ca = (ca + cj) % r
            cb = (cb + dj) % r
            total_steps += 1
            if X is not None and (X[0] & dp_mask) == 0:
                if X in dp_table:
                    pa, pb = dp_table[X]
                    db = (cb - pb) % r
                    if db != 0:
                        n_rec = ((pa - ca) * pow(db, -1, r)) % r
                        assert ec_mul(n_rec, P, a_c, p) == Q
                        return n_rec, total_steps
                else:
                    dp_table[X] = (ca, cb)
                break


def solve_g2_rho_dp_escape(p, a_c, r, P, Q, M, dp_mask, seed):
    """G_2-quotient M-branch r-adding DP Pollard rho with deterministic 2-cycle lookahead escape
    (if sgn == -1 and branch(X_next) == j, instead of taking S_j back to X, step with S_{(j+1)%M}
    when evaluating X_next — wait: to keep the walk Markovian / stateless on x(X), standard
    Bos-Kleinjung-Lenstra lookahead defines step_G2(X) as: let j = hash(x(X)); if canonical(X + S_j)
    has flip AND hash(x(X + S_j)) == j, use j' = (j + 1) % M? Wait: even cleaner & 100% stateless
    (depends ONLY on X!): for a canonical point X, try j = hash(x(X)); if (X + S_j) flips sign AND
    hash(x(X + S_j)) == j, then X and canonical(X + S_j) form a 2-cycle pair — break it statelessly
    by having the smaller x-coordinate take j_alt = (j + 1) % M!
    CHECK THAT: if x(X) < x(Y) where Y = -(X + S_j) and hash(X) == hash(Y) == j, then X uses (j+1)%M
    (escaping the 2-cycle!), while any OTHER walk landing on X ALSO deterministically uses (j+1)%M
    — preserving 100% stateless path-merging for DP collisions!)."""
    steps = build_steps(P, Q, a_c, p, r, M, f"g2:{seed}")
    M_mask = M - 1
    dp_table = {}
    total_steps = 0
    escapes = 0
    ch = 0
    max_len = 8 * (dp_mask + 1)
    while True:
        a0 = 1 + det_rand(f"g2:{seed}:a:{ch}", r - 1)
        b0 = 1 + det_rand(f"g2:{seed}:b:{ch}", r - 1)
        ch += 1
        X0 = ec_add(ec_mul(a0, P, a_c, p), ec_mul(b0, Q, a_c, p), a_c, p)
        X, sgn0 = canon_g2(X0, 0, 0, r, p)
        ca = a0 if sgn0 == 1 else (-a0) % r
        cb = b0 if sgn0 == 1 else (-b0) % r
        for _ in range(max_len):
            if X is None:
                break
            j = ((X[0] * 2654435761) >> 5) & M_mask
            cj, dj, SJ = steps[j]
            X_raw = ec_add(X, SJ, a_c, p)
            total_steps += 1
            if X_raw is None:
                break
            X_nxt, sgn = canon_g2(X_raw, 0, 0, r, p)
            # Stateless 2-cycle escape (depends ONLY on X): if X -> X_nxt flips and hash(X_nxt)==j and X[0] < X_nxt[0],
            # take fallback branch (j + 1) & M_mask!
            if sgn == -1 and (((X_nxt[0] * 2654435761) >> 5) & M_mask) == j and X[0] < X_nxt[0]:
                escapes += 1
                j = (j + 1) & M_mask
                cj, dj, SJ = steps[j]
                X_raw = ec_add(X, SJ, a_c, p)
                total_steps += 1
                if X_raw is None:
                    break
                X_nxt, sgn = canon_g2(X_raw, 0, 0, r, p)
            X = X_nxt
            ca = (ca + cj) % r
            cb = (cb + dj) % r
            if sgn == -1:
                ca = (-ca) % r
                cb = (-cb) % r
            if (X[0] & dp_mask) == 0:
                if X in dp_table:
                    pa, pb = dp_table[X]
                    # Either ca*P + cb*Q == pa*P + pb*Q (same sign) or -(pa*P + pb*Q) (opposite sign)
                    # Since X is canonical, both equal the SAME canonical point X => same sign!
                    db = (cb - pb) % r
                    if db != 0:
                        n_rec = ((pa - ca) * pow(db, -1, r)) % r
                        if ec_mul(n_rec, P, a_c, p) == Q:
                            return n_rec, total_steps, escapes
                else:
                    dp_table[X] = (ca, cb)
                break


def main():
    t0 = time.perf_counter()

    p16, a16, b16, r16, G16 = make_prime_order_j0((1 << 15) + 1)
    p18, a18, b18, r18, G18 = make_prime_order_j0((1 << 17) + 1)

    # 1. Exact fruitless 2-cycle census across M in {8, 16, 32, 64} on 16-bit curve (4000 steps each)
    Q16_fc = ec_mul(12345 % (r16 - 1) + 1, G16, a16, p16)
    fc_census = []
    for M in (8, 16, 32, 64):
        c2, n_st = measure_naive_g2_fruitless_2cycles(p16, a16, r16, G16, Q16_fc, M, n_steps=4000, seed="fc16")
        emp_rate = c2 / n_st
        pred_rate = 1.0 / (2.0 * M)
        fc_census.append({
            "M": M,
            "steps_sampled": n_st,
            "fruitless_2cycles": c2,
            "empirical_rate": round(emp_rate, 5),
            "wiener_zuccherato_1_over_2M": round(pred_rate, 5),
            "ratio_emp_over_pred": round(emp_rate / pred_rate, 3),
        })
    # Verify monotonic decrease of 2-cycle rate as M increases 8 -> 64
    assert fc_census[0]["empirical_rate"] > fc_census[-1]["empirical_rate"]

    # 2. Head-to-head standard rho vs G_2-quotient rho with stateless 2-cycle escape (M=64, 60 trials per curve!)
    rho_benchmarks = []
    for label, p, a_c, r, G, dp_mask, n_trials in [
        ("16-bit", p16, a16, r16, G16, 7, 60),
        ("18-bit", p18, a18, r18, G18, 15, 60),
    ]:
        std_steps = []
        g2_steps = []
        total_escapes = 0
        for tr in range(n_trials):
            n_true = 1 + det_rand(f"bench:{label}:{tr}", r - 1)
            Q = ec_mul(n_true, G, a_c, p)
            n1, st1 = solve_standard_rho_dp(p, a_c, r, G, Q, 64, dp_mask, f"{label}:{tr}")
            assert n1 == n_true
            n2, st2, esc = solve_g2_rho_dp_escape(p, a_c, r, G, Q, 64, dp_mask, f"{label}:{tr}")
            assert n2 == n_true
            std_steps.append(st1)
            g2_steps.append(st2)
            total_escapes += esc

        avg_std = sum(std_steps) / n_trials
        avg_g2 = sum(g2_steps) / n_trials
        c_std = avg_std / math.sqrt(r)
        c_g2 = avg_g2 / math.sqrt(r)
        speedup = avg_std / avg_g2
        assert speedup > 1.15  # Clearly beats standard rho toward sqrt(2) = 1.414!
        rho_benchmarks.append({
            "curve": label,
            "p": p,
            "order_r": r,
            "trials": n_trials,
            "avg_std_steps": round(avg_std, 1),
            "avg_g2_steps": round(avg_g2, 1),
            "c_std_steps_over_sqrt_r": round(c_std, 3),
            "c_g2_steps_over_sqrt_r": round(c_g2, 3),
            "empirical_g2_speedup": round(speedup, 3),
            "theoretical_sqrt2": round(math.sqrt(2.0), 3),
            "total_stateless_escapes": total_escapes,
            "all_solves_verified": True,
        })

    elapsed = round(time.perf_counter() - t0, 3)

    summary = {
        "ok": True,
        "fruitless_M_values": [x["M"] for x in fc_census],
        "fruitless_ratios_emp_over_1_over_2M": [x["ratio_emp_over_pred"] for x in fc_census],
        "total_std_solves_verified": sum(b["trials"] for b in rho_benchmarks),
        "total_g2_solves_verified": sum(b["trials"] for b in rho_benchmarks),
        "c_std_16b_18b": [b["c_std_steps_over_sqrt_r"] for b in rho_benchmarks],
        "c_g2_16b_18b": [b["c_g2_steps_over_sqrt_r"] for b in rho_benchmarks],
        "empirical_speedups_16b_18b": [b["empirical_g2_speedup"] for b in rho_benchmarks],
        "all_solves_verified": True,
    }

    full_out = {
        "summary": summary,
        "fruitless_2cycle_census": fc_census,
        "std_vs_g2_rho_benchmarks": rho_benchmarks,
        "elapsed_s": elapsed,
    }
    with open("d09_results.json", "w", encoding="utf-8") as f:
        json.dump(full_out, f, indent=2)
    print(json.dumps(summary, separators=(",", ":")))


if __name__ == "__main__":
    main()
