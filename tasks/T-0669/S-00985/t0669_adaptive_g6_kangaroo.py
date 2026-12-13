#!/usr/bin/env python3
"""
T-0669: Adaptive Jump-Radius Scaling R_jump(W, theta) and Parallel M-Kangaroo
Overhead for Low-Memory DP G_6 Eisenstein-Disk 2D Kangaroo (stdlib-only Python).

Sweeps:
  1. R_jump / R in {0.08, 0.15, 0.25, 0.40} across W in {2^18, 2^20} and
     theta in {2^-4, 2^-6, 2^-8} (gamma=0.35, 50 verified [n]P==Q solves/cell)
     on verified pseudo-Mersenne j=0 prime-order curves (k=24, k=28).
  2. Center-weighted gamma in {0.35, 0.50} and parallel M-kangaroo round-robin
     execution (M in {2, 4, 8}: M/2 tame + M/2 wild) at W=2^20 across
     theta in {2^-4, 2^-6, 2^-8} (50 verified solves/cell).
"""

import json
import math
import time


def is_prime(n: int) -> bool:
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n == p:
            return True
        if n % p == 0:
            return False
    d = n - 1
    s = 0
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
    q = p - 1
    s = 0
    while q % 2 == 0:
        q //= 2
        s += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1:
        z += 1
    m = s
    c = pow(z, q, p)
    t = pow(n, q, p)
    r = pow(n, (q + 1) // 2, p)
    while t != 1:
        i = 1
        t2 = (t * t) % p
        while t2 != 1:
            t2 = (t2 * t2) % p
            i += 1
        b = pow(c, 1 << (m - i - 1), p)
        m = i
        c = (b * b) % p
        t = (t * c) % p
        r = (r * b) % p
    return r


def cube_root_unity(p: int) -> int:
    for g in range(2, p):
        b = pow(g, (p - 1) // 3, p)
        if b != 1 and (b * b + b + 1) % p == 0:
            return b
    raise RuntimeError("No cube root of unity")


def ec_add_j0(P, Q, p: int):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        lam = (3 * x1 * x1 * pow(2 * y1, -1, p)) % p
    else:
        lam = ((y2 - y1) * pow(x2 - x1, -1, p)) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def ec_mul_j0(k: int, P, p: int):
    R = None
    A = P
    while k > 0:
        if k & 1:
            R = ec_add_j0(R, A, p)
        A = ec_add_j0(A, A, p)
        k >>= 1
    return R


def verify_j0_curve(p: int, b: int, r: int):
    assert is_prime(p) and is_prime(r) and p % 3 == 1
    beta = cube_root_unity(p)
    P = None
    for x in range(1, 80):
        y = tonelli_shanks((pow(x, 3, p) + b) % p, p)
        if y is not None and y != 0:
            P = (x, y)
            break
    assert P is not None and ec_mul_j0(r, P, p) is None
    assert abs(r - (p + 1)) <= 2 * math.isqrt(p) + 1
    phiP = ((beta * P[0]) % p, P[1])
    lam1 = cube_root_unity(r)
    lam2 = (-1 - lam1) % r
    lam = lam1 if ec_mul_j0(lam1, P, p) == phiP else lam2
    assert ec_mul_j0(lam, P, p) == phiP
    beta2 = (beta * beta) % p
    lam2_r = (lam * lam) % r
    units_r = [1, lam, lam2_r, r - 1, (r - lam) % r, (r - lam2_r) % r]
    return beta, beta2, lam, units_r, P


class SplitMix64:
    def __init__(self, seed: int):
        self.state = seed & ((1 << 64) - 1)

    def next_u64(self) -> int:
        self.state = (self.state + 0x9E3779B97F4A7C15) & ((1 << 64) - 1)
        z = self.state
        z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & ((1 << 64) - 1)
        z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & ((1 << 64) - 1)
        return z ^ (z >> 31)

    def randrange(self, lo: int, hi: int) -> int:
        return lo + (self.next_u64() % (hi - lo))


def sample_eisenstein_disk(R: float, rng: SplitMix64):
    R2 = int(R * R)
    if R2 <= 0:
        return (0, 0)
    B = int(math.ceil(2.0 * R / math.sqrt(3.0))) + 1
    span = 2 * B + 1
    while True:
        a = rng.randrange(0, span) - B
        b = rng.randrange(0, span) - B
        if a * a - a * b + b * b <= R2:
            return (a, b)


def canon_g6(pt, beta: int, beta2: int, p: int, half_p: int):
    x, y = pt
    x1 = (beta * x) % p
    x2 = (beta2 * x) % p
    if x <= x1:
        bx, phi_k = (x, 0) if x <= x2 else (x2, 2)
    else:
        bx, phi_k = (x1, 1) if x1 <= x2 else (x2, 2)
    if y > half_p:
        return (bx, p - y), phi_k + 3
    return (bx, y), phi_k


def build_eisenstein_jump_table(P, p: int, r: int, lam: int, R_jump: float, L: int, rng: SplitMix64):
    jx, jy, jd = [], [], []
    for _ in range(L):
        while True:
            a_e, b_e = sample_eisenstein_disk(max(2.0, R_jump), rng)
            if a_e == 0 and b_e == 0:
                continue
            d_sc = (a_e + b_e * lam) % r
            if d_sc == 0:
                continue
            J = ec_mul_j0(d_sc, P, p)
            if J is not None:
                jx.append(J[0])
                jy.append(J[1])
                jd.append(d_sc)
                break
    return jx, jy, jd


def solve_parallel_M_g6_dp_kangaroo(
    P, Q, p: int, r: int, beta: int, beta2: int, lam: int, units_r,
    W: int, d_bits: int, jx, jy, jd, L_mask: int, gamma_start: float, M_kangaroos: int, rng: SplitMix64
):
    """
    Parallel M-kangaroo (M/2 Tame + M/2 Wild, round-robin synchronous stepping)
    G_6-equivariant DP 2D Eisenstein-disk kangaroo.
    Each kangaroo runs a Gaudry-Schost trail until hitting a DP or max_t = 4 / theta,
    then immediately respawns in D(gamma_start * R).
    """
    half_p = p >> 1
    dp_mask = (1 << d_bits) - 1
    R = math.sqrt((math.sqrt(3.0) / (2.0 * math.pi)) * W)
    R_start = gamma_start * R
    max_t = 4 * (1 << d_bits)

    def spawn(kind: int):
        while True:
            a0, b0 = sample_eisenstein_disk(R_start, rng)
            off = (a0 + b0 * lam) % r
            if kind == 0:
                if off == 0:
                    off = 1
                pt = ec_mul_j0(off, P, p)
                zeta = 0
            else:
                pt = Q if off == 0 else ec_add_j0(Q, ec_mul_j0(off, P, p), p)
                zeta = 1
            if pt is not None:
                bar, uid = canon_g6(pt, beta, beta2, p, half_p)
                usc = units_r[uid]
                return [bar, kind, (off * usc) % r, (zeta * usc) % r, 0]

    # M/2 Tame (kind=0) + M/2 Wild (kind=1)
    kangaroos = [spawn(i & 1) for i in range(M_kangaroos)]
    dp_table = {}
    shadow_seen = {}

    total_ops = 0
    first_coll_op = None
    esc2 = 0
    esc3 = 0
    aborts = 0
    rounds = 0

    while True:
        rounds += 1
        for k_idx in range(M_kangaroos):
            ks = kangaroos[k_idx]
            bar, kind, alpha, zsc, tlen = ks
            bx = bar[0]
            if first_coll_op is None:
                pk = shadow_seen.get(bx)
                if pk is not None and pk != kind:
                    first_coll_op = total_ops
                else:
                    shadow_seen[bx] = kind

            j = ((bx * 0x9E3779B1) >> 16) & L_mask
            nxt = None
            for _tries in range(4):
                nxt = ec_add_j0(bar, (jx[j], jy[j]), p)
                total_ops += 1
                if nxt is None:
                    break
                nbar, uid = canon_g6(nxt, beta, beta2, p, half_p)
                nj = ((nbar[0] * 0x9E3779B1) >> 16) & L_mask
                if nj == j and uid in (1, 2, 3):
                    if uid == 3:
                        esc2 += 1
                    else:
                        esc3 += 1
                    j = (j + 1) & L_mask
                    continue
                break
            else:
                aborts += 1
                kangaroos[k_idx] = spawn(kind)
                continue
            if nxt is None:
                kangaroos[k_idx] = spawn(kind)
                continue

            usc = units_r[uid]
            alpha = ((alpha + jd[j]) * usc) % r
            zsc = (zsc * usc) % r
            tlen += 1
            nbx = nbar[0]

            if first_coll_op is None:
                pk = shadow_seen.get(nbx)
                if pk is not None and pk != kind:
                    first_coll_op = total_ops
                else:
                    shadow_seen[nbx] = kind

            if (nbx & dp_mask) == 0:
                prev = dp_table.get(nbx)
                if prev is not None and prev[0] != kind:
                    aT, aW, zW = (alpha, prev[1], prev[2]) if kind == 0 else (prev[1], alpha, zsc)
                    k_sol = ((aT - aW) * pow(zW, -1, r)) % r
                    if ec_mul_j0(k_sol, P, p) == Q:
                        coll_op = first_coll_op if first_coll_op is not None else total_ops
                        dp_tail = max(0, total_ops - coll_op)
                        walk_ops = max(0, total_ops - dp_tail - esc2 - esc3)
                        return {
                            "k": k_sol,
                            "total_ops": total_ops,
                            "parallel_depth": rounds,
                            "walk_ops": walk_ops,
                            "dp_tail_ops": dp_tail,
                            "esc2": esc2,
                            "esc3": esc3,
                            "stored_dps": len(dp_table),
                            "aborts": aborts,
                        }
                dp_table[nbx] = (kind, alpha, zsc)
                kangaroos[k_idx] = spawn(kind)
            elif tlen >= max_t:
                aborts += 1
                kangaroos[k_idx] = spawn(kind)
            else:
                ks[0] = nbar
                ks[2] = alpha
                ks[3] = zsc
                ks[4] = tlen


def run_cell(P, p, r, beta, beta2, lam, units_r, W, d_bits, frac, gamma, M_k, n_trials, rng):
    R = math.sqrt((math.sqrt(3.0) / (2.0 * math.pi)) * W)
    sqrt_W = math.sqrt(W)
    L = 64
    jx, jy, jd = build_eisenstein_jump_table(P, p, r, lam, frac * R, L, rng)
    tot_l, dep_l, walk_l, tail_l, e2_l, e3_l, dp_l, ab_l = [], [], [], [], [], [], [], []
    for _ in range(n_trials):
        a_n, b_n = sample_eisenstein_disk(R, rng)
        while a_n == 0 and b_n == 0:
            a_n, b_n = sample_eisenstein_disk(R, rng)
        n_true = (a_n + b_n * lam) % r
        Q = ec_mul_j0(n_true, P, p)
        res = solve_parallel_M_g6_dp_kangaroo(
            P, Q, p, r, beta, beta2, lam, units_r, W, d_bits, jx, jy, jd, L - 1, gamma, M_k, rng
        )
        assert res["k"] == n_true
        tot_l.append(res["total_ops"])
        dep_l.append(res["parallel_depth"])
        walk_l.append(res["walk_ops"])
        tail_l.append(res["dp_tail_ops"])
        e2_l.append(res["esc2"])
        e3_l.append(res["esc3"])
        dp_l.append(res["stored_dps"])
        ab_l.append(res["aborts"])
    m_tot = sum(tot_l) / n_trials
    return {
        "W_bits": W.bit_length() - 1,
        "d_bits": d_bits,
        "theta": f"2^-{d_bits}",
        "frac": frac,
        "gamma": gamma,
        "M": M_k,
        "c_DP": round(m_tot / sqrt_W, 4),
        "mean_ops": round(m_tot, 1),
        "mean_par_depth": round(sum(dep_l) / n_trials, 1),
        "mean_walk": round(sum(walk_l) / n_trials, 1),
        "mean_tail": round(sum(tail_l) / n_trials, 1),
        "mean_esc": round((sum(e2_l) + sum(e3_l)) / n_trials, 2),
        "mean_dps": round(sum(dp_l) / n_trials, 1),
        "mean_aborts": round(sum(ab_l) / n_trials, 2),
    }


def main():
    t0 = time.perf_counter()
    rng = SplitMix64(0x70669001)

    # Verified pseudo-Mersenne j=0 prime-order curves from S-00980
    p24, b24, r24 = 16777213, 7, 16770451
    p28, b28, r28 = 268435147, 3, 268402669
    beta24, beta24_2, lam24, u24, P24 = verify_j0_curve(p24, b24, r24)
    beta28, beta28_2, lam28, u28, P28 = verify_j0_curve(p28, b28, r28)

    N_TRIALS = 50
    total_verified = 0

    # 1) Jump-radius sweep: R_jump / R in {0.08, 0.15, 0.25, 0.40} x theta in {2^-4, 2^-6, 2^-8}
    #    at W=2^18 (k=24) and W=2^20 (k=28), gamma=0.35, M=2
    rjump_sweep = []
    for (p, r, beta, beta2, lam, u, P, W) in [
        (p24, r24, beta24, beta24_2, lam24, u24, P24, 1 << 18),
        (p28, r28, beta28, beta28_2, lam28, u28, P28, 1 << 20),
    ]:
        for d_bits in [4, 6, 8]:
            for frac in [0.08, 0.15, 0.25, 0.40]:
                row = run_cell(P, p, r, beta, beta2, lam, u, W, d_bits, frac, 0.35, 2, N_TRIALS, rng)
                total_verified += N_TRIALS
                rjump_sweep.append(row)

    # Find optimal frac at W=2^20 for each theta
    opt_w20 = {}
    for d_bits in [4, 6, 8]:
        sub = [x for x in rjump_sweep if x["W_bits"] == 20 and x["d_bits"] == d_bits]
        best = min(sub, key=lambda x: x["c_DP"])
        opt_w20[f"2^-{d_bits}"] = {"best_frac": best["frac"], "best_c_DP": best["c_DP"], "dps": best["mean_dps"]}

    # 2) Parallel M-kangaroo (M in {2, 4, 8}) and gamma in {0.35, 0.50} at W=2^20, using optimal frac per theta
    par_sweep = []
    for d_bits in [4, 6, 8]:
        best_f = opt_w20[f"2^-{d_bits}"]["best_frac"]
        for M_k in [2, 4, 8]:
            row = run_cell(P28, p28, r28, beta28, beta28_2, lam28, u28, 1 << 20, d_bits, best_f, 0.35, M_k, N_TRIALS, rng)
            total_verified += N_TRIALS
            par_sweep.append(row)

    gamma_sweep = []
    for gamma in [0.35, 0.50]:
        row = run_cell(P28, p28, r28, beta28, beta28_2, lam28, u28, 1 << 20, 6, opt_w20["2^-6"]["best_frac"], gamma, 2, N_TRIALS, rng)
        total_verified += N_TRIALS
        gamma_sweep.append(row)

    elapsed = round(time.perf_counter() - t0, 3)

    print("# Jump-Radius Sweep (gamma=0.35, M=2, 50 verified solves/cell):")
    for row in rjump_sweep:
        print(
            f"#   W=2^{row['W_bits']} theta={row['theta']:4s} frac={row['frac']:.2f}: "
            f"c_DP={row['c_DP']:.4f} (ops={row['mean_ops']:6.1f}, walk={row['mean_walk']:6.1f}, "
            f"tail={row['mean_tail']:6.1f}, esc={row['mean_esc']:5.2f}, DPs={row['mean_dps']:5.1f}, aborts={row['mean_aborts']:.2f})"
        )
    print("# Parallel M-Kangaroo Sweep at W=2^20 (gamma=0.35, optimal frac, 50 solves/cell):")
    for row in par_sweep:
        print(
            f"#   theta={row['theta']:4s} frac={row['frac']:.2f} M={row['M']}: "
            f"c_DP={row['c_DP']:.4f} (total_ops={row['mean_ops']:6.1f}, par_depth={row['mean_par_depth']:6.1f}, "
            f"tail={row['mean_tail']:6.1f}, DPs={row['mean_dps']:5.1f})"
        )
    print("# Center-Weighted Gamma Comparison (W=2^20, theta=2^-6, M=2):")
    for row in gamma_sweep:
        print(f"#   gamma={row['gamma']:.2f}: c_DP={row['c_DP']:.4f}, ops={row['mean_ops']:.1f}")
    print("# Optimal R_jump/R at W=2^20:", opt_w20)

    out = {
        "ok": (total_verified == (24 + 9 + 2) * N_TRIALS and opt_w20["2^-8"]["best_c_DP"] < 5.0955),
        "total_verified_solves": total_verified,
        "w20_opt_2m4_frac": opt_w20["2^-4"]["best_frac"],
        "w20_opt_2m4_c_DP": opt_w20["2^-4"]["best_c_DP"],
        "w20_opt_2m6_frac": opt_w20["2^-6"]["best_frac"],
        "w20_opt_2m6_c_DP": opt_w20["2^-6"]["best_c_DP"],
        "w20_opt_2m8_frac": opt_w20["2^-8"]["best_frac"],
        "w20_opt_2m8_c_DP": opt_w20["2^-8"]["best_c_DP"],
        "w20_m8_2m6_par_depth": next(x["mean_par_depth"] for x in par_sweep if x["d_bits"] == 6 and x["M"] == 8),
        "w20_m2_2m6_par_depth": next(x["mean_par_depth"] for x in par_sweep if x["d_bits"] == 6 and x["M"] == 2),
        "elapsed_s": elapsed,
    }
    print(json.dumps(out))


if __name__ == "__main__":
    main()
