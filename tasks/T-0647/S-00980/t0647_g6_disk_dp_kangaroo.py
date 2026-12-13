#!/usr/bin/env python3
"""
T-0647: Low-Memory Distinguished-Point G_6 Eisenstein-Disk 2D Kangaroo on
Verified Pseudo-Mersenne j = 0 Prime-Order Curves (k in {24, 28}, stdlib-only Python).

Implements a Gaudry-Schost / Galbraith-Ruprai trail-merging G_6-equivariant 2D
Eisenstein-disk kangaroo with distinguished points (DP) and strictly stateless
fruitless 2-cycle and 3-cycle escape.

Measures across W in {2^16, 2^18, 2^20} and theta in {1 (full-memory), 2^-4, 2^-6, 2^-8}:
  - 50 verified [n]P == Q solves per cell (100% verified),
  - Exact step constant c_DP(theta) = E[total_ops] / sqrt(W),
  - Exact op decomposition: pre-collision walk ops + DP tail ops + fruitless 2-/3-cycle escape ops,
  - Memory footprint (stored DPs) and trail abort rate,
  - Comparison of Galbraith-Ruprai center-weighted tame/wild launch disk sizing
    gamma in {0.0 (point start), 0.5, 0.75, 1.0 (full disk)},
  - Comparison against full-range G_6 DP Pollard rho on the same k=24 curve.
"""

import json
import math
import time


# ---------------------------------------------------------------------------
# 1. Exact number theory & j = 0 curve generation (p = 2^k - c = 1 mod 3, h = 1)
# ---------------------------------------------------------------------------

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
    assert (p - 1) % 3 == 0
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


def cornacchia_3(p: int):
    s = tonelli_shanks(-3, p)
    if s % 2 == 0:
        s = p - s
    r0, r1 = 2 * p, s
    limit = math.isqrt(4 * p)
    while r1 > limit:
        r0, r1 = r1, r0 % r1
    y2 = (4 * p - r1 * r1) // 3
    y = math.isqrt(y2)
    assert y * y == y2
    return r1, y


def find_pseudo_mersenne_j0_curve(k: int):
    """Find and verify a prime-order j=0 curve y^2 = x^3 + b with p = 2^k - c = 1 mod 3, h = 1."""
    base = 1 << k
    for c in range(1, 2000):
        p = base - c
        if p % 3 != 1 or not is_prime(p):
            continue
        t0, y0 = cornacchia_3(p)
        traces = [t0, -t0]
        if (t0 + 3 * y0) % 2 == 0:
            traces.extend([(t0 + 3 * y0) // 2, -(t0 + 3 * y0) // 2])
        if (t0 - 3 * y0) % 2 == 0:
            traces.extend([(t0 - 3 * y0) // 2, -(t0 - 3 * y0) // 2])
        orders = [p + 1 - tr for tr in dict.fromkeys(traces) if is_prime(p + 1 - tr)]
        if not orders:
            continue
        beta = cube_root_unity(p)
        for b in range(1, 20):
            P = None
            for x in range(1, 80):
                y = tonelli_shanks((pow(x, 3, p) + b) % p, p)
                if y is not None and y != 0:
                    P = (x, y)
                    break
            if P is None:
                continue
            for r in orders:
                if ec_mul_j0(r, P, p) is None:
                    phiP = ((beta * P[0]) % p, P[1])
                    lam1 = cube_root_unity(r)
                    lam2 = (-1 - lam1) % r
                    lam = lam1 if ec_mul_j0(lam1, P, p) == phiP else lam2
                    assert ec_mul_j0(lam, P, p) == phiP
                    assert abs(r - (p + 1)) <= 2 * math.isqrt(p) + 1
                    return p, c, b, r, beta, lam, P
    raise RuntimeError(f"No curve for k={k}")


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


# ---------------------------------------------------------------------------
# 2. G_6-Equivariant 2D Eisenstein-Disk DP Kangaroo (Gaudry-Schost trails)
# ---------------------------------------------------------------------------

def sample_eisenstein_disk(R: float, rng: SplitMix64):
    """Uniformly sample (a, b) in Z[omega] with N(a + b*omega) = a^2 - a*b + b^2 <= R^2."""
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


def build_g6_units(beta: int, lam: int, p: int, r: int):
    beta2 = (beta * beta) % p
    lam2 = (lam * lam) % r
    units_r = [1, lam, lam2, r - 1, (r - lam) % r, (r - lam2) % r]
    return beta2, units_r


def canon_g6(pt, beta: int, beta2: int, p: int, half_p: int):
    """
    Canonicalize P = (x, y) under G_6 = <-1, phi>:
    unique (bx, by) in G_6 * P with bx = min(x, beta*x, beta^2*x) and by = min(y, p - y).
    Returns ((bx, by), uid) where bar = [units_r[uid]] * pt.
    uid in {0: 1, 1: omega, 2: omega^2, 3: -1, 4: -omega, 5: -omega^2}.
    """
    x, y = pt
    x1 = (beta * x) % p
    x2 = (beta2 * x) % p
    if x <= x1:
        if x <= x2:
            bx, phi_k = x, 0
        else:
            bx, phi_k = x2, 2
    else:
        if x1 <= x2:
            bx, phi_k = x1, 1
        else:
            bx, phi_k = x2, 2
    if y > half_p:
        return (bx, p - y), phi_k + 3
    return (bx, y), phi_k


def build_eisenstein_jump_table(P, p: int, r: int, lam: int, R_jump: float, L: int, rng: SplitMix64):
    jx, jy, jd = [], [], []
    for _ in range(L):
        while True:
            a_e, b_e = sample_eisenstein_disk(R_jump, rng)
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


def solve_g6_disk_dp_kangaroo(
    P, Q, p: int, r: int, beta: int, beta2: int, lam: int, units_r,
    W: int, d_bits: int, jx, jy, jd, L_mask: int, gamma_start: float, rng: SplitMix64
):
    """
    Gaudry-Schost / Galbraith-Ruprai G_6-equivariant DP 2D Eisenstein-disk kangaroo.
    - For d_bits == 0 (full memory, theta = 1): samples alternating Tame/Wild points
      inside D(gamma_start * R) (1 EC op per point via incremental walk inside disk).
    - For d_bits > 0 (theta = 2^{-d_bits}): launches alternating Tame/Wild trails from
      D(gamma_start * R) until each trail hits a G_6-invariant DP (bx & dp_mask == 0)
      or reaches max_t = 4 / theta (aborting fruitless higher-order cycles).
    Passive shadow tracker records exact first Tame-Wild orbit collision to separate
    pre-collision walk ops from post-collision DP tail ops.
    """
    half_p = p >> 1
    dp_mask = (1 << d_bits) - 1
    R = math.sqrt((math.sqrt(3.0) / (2.0 * math.pi)) * W)
    R_start = gamma_start * R
    max_t = 4 * (1 << d_bits) if d_bits > 0 else 1

    dp_table = {}
    shadow_seen = {}

    total_ops = 0
    first_collision_op = None
    esc_2_ops = 0
    esc_3_ops = 0
    aborts = 0
    kind = 0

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
        if pt is None:
            continue
        bar, uid = canon_g6(pt, beta, beta2, p, half_p)
        u_sc = units_r[uid]
        alpha = (off * u_sc) % r
        z_sc = (zeta * u_sc) % r

        if d_bits == 0:
            total_ops += 1
            bx = bar[0]
            prev = dp_table.get(bx)
            if prev is not None and prev[0] != kind:
                aT, aW, zW = (alpha, prev[1], prev[2]) if kind == 0 else (prev[1], alpha, z_sc)
                k_sol = ((aT - aW) * pow(zW, -1, r)) % r
                if ec_mul_j0(k_sol, P, p) == Q:
                    return {
                        "k": k_sol,
                        "total_ops": total_ops,
                        "walk_ops": total_ops,
                        "dp_tail_ops": 0,
                        "esc_2_ops": 0,
                        "esc_3_ops": 0,
                        "stored_dps": len(dp_table),
                        "aborts": 0,
                    }
            dp_table[bx] = (kind, alpha, z_sc)
            kind ^= 1
            continue

        # DP trail mode (d_bits > 0)
        if first_collision_op is None:
            pk = shadow_seen.get(bar[0])
            if pk is not None and pk != kind:
                first_collision_op = total_ops
            else:
                shadow_seen[bar[0]] = kind

        tlen = 0
        while tlen < max_t:
            bx = bar[0]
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
                        esc_2_ops += 1
                    else:
                        esc_3_ops += 1
                    j = (j + 1) & L_mask
                    continue
                break
            else:
                aborts += 1
                break
            if nxt is None:
                break

            u_sc = units_r[uid]
            alpha = ((alpha + jd[j]) * u_sc) % r
            z_sc = (z_sc * u_sc) % r
            bar = nbar
            tlen += 1
            nbx = bar[0]

            if first_collision_op is None:
                pk = shadow_seen.get(nbx)
                if pk is not None and pk != kind:
                    first_collision_op = total_ops
                else:
                    shadow_seen[nbx] = kind

            if (nbx & dp_mask) == 0:
                prev = dp_table.get(nbx)
                if prev is not None and prev[0] != kind:
                    aT, aW, zW = (alpha, prev[1], prev[2]) if kind == 0 else (prev[1], alpha, z_sc)
                    k_sol = ((aT - aW) * pow(zW, -1, r)) % r
                    if ec_mul_j0(k_sol, P, p) == Q:
                        coll_op = first_collision_op if first_collision_op is not None else total_ops
                        dp_tail = max(0, total_ops - coll_op)
                        walk_ops = max(0, total_ops - dp_tail - esc_2_ops - esc_3_ops)
                        return {
                            "k": k_sol,
                            "total_ops": total_ops,
                            "walk_ops": walk_ops,
                            "dp_tail_ops": dp_tail,
                            "esc_2_ops": esc_2_ops,
                            "esc_3_ops": esc_3_ops,
                            "stored_dps": len(dp_table),
                            "aborts": aborts,
                        }
                dp_table[nbx] = (kind, alpha, z_sc)
                break
        else:
            aborts += 1

        kind ^= 1


def solve_g6_full_range_dp_rho(
    P, Q, p: int, r: int, beta: int, beta2: int, lam: int, units_r,
    d_bits: int, L: int, rng: SplitMix64
):
    """Full-range G_6 DP Pollard rho baseline on the same j=0 curve."""
    half_p = p >> 1
    dp_mask = (1 << d_bits) - 1
    L_mask = L - 1
    max_len = 20 * (1 << d_bits)

    sx, sy, su, sv = [], [], [], []
    for _ in range(L):
        while True:
            u = rng.randrange(1, r)
            v = rng.randrange(1, r)
            S = ec_add_j0(ec_mul_j0(u, P, p), ec_mul_j0(v, Q, p), p)
            if S is not None:
                sx.append(S[0])
                sy.append(S[1])
                su.append(u)
                sv.append(v)
                break

    def new_walk():
        while True:
            a0 = rng.randrange(1, r)
            b0 = rng.randrange(1, r)
            pt = ec_add_j0(ec_mul_j0(a0, P, p), ec_mul_j0(b0, Q, p), p)
            if pt is not None:
                bar, uid = canon_g6(pt, beta, beta2, p, half_p)
                u_sc = units_r[uid]
                return bar, (a0 * u_sc) % r, (b0 * u_sc) % r

    dp_table = {}
    ops = 0
    bar, aa, bb = new_walk()
    tlen = 0
    while True:
        bx = bar[0]
        j = ((bx * 0x9E3779B1) >> 16) & L_mask
        nxt = None
        for _tries in range(4):
            nxt = ec_add_j0(bar, (sx[j], sy[j]), p)
            ops += 1
            if nxt is None:
                break
            nbar, uid = canon_g6(nxt, beta, beta2, p, half_p)
            nj = ((nbar[0] * 0x9E3779B1) >> 16) & L_mask
            if nj == j and uid in (1, 2, 3):
                j = (j + 1) & L_mask
                continue
            break
        else:
            bar, aa, bb = new_walk()
            tlen = 0
            continue
        if nxt is None:
            bar, aa, bb = new_walk()
            tlen = 0
            continue
        u_sc = units_r[uid]
        aa = ((aa + su[j]) * u_sc) % r
        bb = ((bb + sv[j]) * u_sc) % r
        bar = nbar
        tlen += 1
        nbx = bar[0]
        if (nbx & dp_mask) == 0:
            prev = dp_table.get(nbx)
            if prev is not None:
                db = (bb - prev[1]) % r
                if db != 0:
                    k_sol = ((prev[0] - aa) * pow(db, -1, r)) % r
                    if ec_mul_j0(k_sol, P, p) == Q:
                        return ops, len(dp_table)
            dp_table[nbx] = (aa, bb)
            bar, aa, bb = new_walk()
            tlen = 0
        elif tlen >= max_len:
            bar, aa, bb = new_walk()
            tlen = 0


def main():
    t0 = time.perf_counter()
    rng = SplitMix64(0x70647002)

    p24, c24, b24, r24, beta24, lam24, P24 = find_pseudo_mersenne_j0_curve(24)
    p28, c28, b28, r28, beta28, lam28, P28 = find_pseudo_mersenne_j0_curve(28)
    beta24_2, u24 = build_g6_units(beta24, lam24, p24, r24)
    beta28_2, u28 = build_g6_units(beta28, lam28, p28, r28)

    L = 64
    L_mask = L - 1
    N_TRIALS = 50

    configs = [
        (24, p24, r24, beta24, beta24_2, lam24, u24, P24, 1 << 16),
        (24, p24, r24, beta24, beta24_2, lam24, u24, P24, 1 << 18),
        (28, p28, r28, beta28, beta28_2, lam28, u28, P28, 1 << 20),
    ]

    sweep_results = []
    total_verified = 0

    for (k_bits, p, r, beta, beta2, lam, units_r, P, W) in configs:
        sqrt_W = math.sqrt(W)
        R = math.sqrt((math.sqrt(3.0) / (2.0 * math.pi)) * W)
        # Single balanced jump table per W (R_jump = 0.25 * R) for apples-to-apples DP sweep
        jx, jy, jd = build_eisenstein_jump_table(P, p, r, lam, 0.25 * R, L, rng)

        for d_bits in [0, 4, 6, 8]:
            tot_l, walk_l, tail_l, e2_l, e3_l, dp_l, ab_l = [], [], [], [], [], [], []
            for _ in range(N_TRIALS):
                a_n, b_n = sample_eisenstein_disk(R, rng)
                while a_n == 0 and b_n == 0:
                    a_n, b_n = sample_eisenstein_disk(R, rng)
                n_true = (a_n + b_n * lam) % r
                Q = ec_mul_j0(n_true, P, p)
                res = solve_g6_disk_dp_kangaroo(
                    P, Q, p, r, beta, beta2, lam, units_r,
                    W, d_bits, jx, jy, jd, L_mask, gamma_start=0.75, rng=rng
                )
                assert res["k"] == n_true
                total_verified += 1
                tot_l.append(res["total_ops"])
                walk_l.append(res["walk_ops"])
                tail_l.append(res["dp_tail_ops"])
                e2_l.append(res["esc_2_ops"])
                e3_l.append(res["esc_3_ops"])
                dp_l.append(res["stored_dps"])
                ab_l.append(res["aborts"])

            mean_tot = sum(tot_l) / N_TRIALS
            sweep_results.append({
                "k_bits": k_bits,
                "W_bits": W.bit_length() - 1,
                "d_bits": d_bits,
                "theta": f"2^-{d_bits}" if d_bits > 0 else "1",
                "c_DP": round(mean_tot / sqrt_W, 4),
                "mean_total_ops": round(mean_tot, 1),
                "mean_walk_ops": round(sum(walk_l) / N_TRIALS, 1),
                "mean_dp_tail_ops": round(sum(tail_l) / N_TRIALS, 1),
                "mean_esc2_ops": round(sum(e2_l) / N_TRIALS, 2),
                "mean_esc3_ops": round(sum(e3_l) / N_TRIALS, 2),
                "esc_pct": round(100.0 * (sum(e2_l) + sum(e3_l)) / sum(tot_l), 3),
                "mean_stored_dps": round(sum(dp_l) / N_TRIALS, 1),
                "mean_aborts": round(sum(ab_l) / N_TRIALS, 2),
            })

    # Galbraith-Ruprai center-weighted tame/wild launch disk sizing (W=2^18, theta=2^-4, gamma in {0.35, 0.50, 0.75, 1.00})
    W_gr = 1 << 18
    sqrt_W_gr = math.sqrt(W_gr)
    R_gr = math.sqrt((math.sqrt(3.0) / (2.0 * math.pi)) * W_gr)
    jx_gr, jy_gr, jd_gr = build_eisenstein_jump_table(P24, p24, r24, lam24, 0.25 * R_gr, L, rng)
    gr_comparison = []
    for gamma in [0.35, 0.50, 0.75, 1.00]:
        ops_g = []
        for _ in range(N_TRIALS):
            a_n, b_n = sample_eisenstein_disk(R_gr, rng)
            while a_n == 0 and b_n == 0:
                a_n, b_n = sample_eisenstein_disk(R_gr, rng)
            n_true = (a_n + b_n * lam24) % r24
            Q = ec_mul_j0(n_true, P24, p24)
            res = solve_g6_disk_dp_kangaroo(
                P24, Q, p24, r24, beta24, beta24_2, lam24, u24,
                W_gr, 4, jx_gr, jy_gr, jd_gr, L_mask, gamma_start=gamma, rng=rng
            )
            assert res["k"] == n_true
            total_verified += 1
            ops_g.append(res["total_ops"])
        gr_comparison.append({
            "gamma": gamma,
            "c_DP": round((sum(ops_g) / N_TRIALS) / sqrt_W_gr, 4),
            "mean_ops": round(sum(ops_g) / N_TRIALS, 1),
        })

    # Full-range G_6 DP Pollard rho baseline on k=24 curve (15 verified solves, theta=2^-6)
    rho_ops, rho_dps = [], []
    for _ in range(15):
        n_true = rng.randrange(1, r24)
        Q = ec_mul_j0(n_true, P24, p24)
        ops_r, dps_r = solve_g6_full_range_dp_rho(P24, Q, p24, r24, beta24, beta24_2, lam24, u24, d_bits=6, L=64, rng=rng)
        total_verified += 1
        rho_ops.append(ops_r)
        rho_dps.append(dps_r)
    rho_mean_ops = sum(rho_ops) / len(rho_ops)
    rho_c_vs_sqrt_r = rho_mean_ops / math.sqrt(r24)
    rho_mean_dps = sum(rho_dps) / len(rho_dps)

    elapsed = round(time.perf_counter() - t0, 3)

    print(f"# Curves: k=24 p={p24} (2^24-{c24}) b={b24} r={r24} | k=28 p={p28} (2^28-{c28}) b={b28} r={r28}")
    print("# Main DP Sweep (gamma=0.75, R_jump=0.25*R, 50 verified solves/cell):")
    for row in sweep_results:
        print(
            f"#   k={row['k_bits']} W=2^{row['W_bits']} theta={row['theta']:4s}: "
            f"c_DP={row['c_DP']:.4f} (tot={row['mean_total_ops']:6.1f}, walk={row['mean_walk_ops']:6.1f}, "
            f"tail={row['mean_dp_tail_ops']:5.1f}, esc2={row['mean_esc2_ops']:4.2f}, esc3={row['mean_esc3_ops']:4.2f} "
            f"[{row['esc_pct']:.2f}%], DPs={row['mean_stored_dps']:6.1f}, aborts={row['mean_aborts']:.2f})"
        )
    print("# Galbraith-Ruprai Center-Weighted Launch Sizing (W=2^18, theta=2^-4, 50 solves/cell):")
    for g in gr_comparison:
        print(f"#   gamma={g['gamma']:.2f}: c_DP={g['c_DP']:.4f}, mean_ops={g['mean_ops']:.1f}")
    print(f"# Full-Range G_6 DP Pollard Rho (k=24, theta=2^-6, 15 solves): mean_ops={rho_mean_ops:.1f}, ops/sqrt(r)={rho_c_vs_sqrt_r:.4f} (ideal sqrt(pi/12)=0.5117), mean_DPs={rho_mean_dps:.1f}")

    w20_t1 = next(x for x in sweep_results if x["W_bits"] == 20 and x["d_bits"] == 0)
    w20_t4 = next(x for x in sweep_results if x["W_bits"] == 20 and x["d_bits"] == 4)
    w20_t6 = next(x for x in sweep_results if x["W_bits"] == 20 and x["d_bits"] == 6)
    w20_t8 = next(x for x in sweep_results if x["W_bits"] == 20 and x["d_bits"] == 8)
    mem_red_t8 = round(w20_t1["mean_stored_dps"] / max(1.0, w20_t8["mean_stored_dps"]), 1)

    out = {
        "ok": (total_verified == 12 * N_TRIALS + 4 * N_TRIALS + 15 and mem_red_t8 > 50.0),
        "total_verified_solves": total_verified,
        "curves_k": [24, 28],
        "W_bits_tested": [16, 18, 20],
        "dp_densities_tested": ["1", "2^-4", "2^-6", "2^-8"],
        "w20_c_theta_1": w20_t1["c_DP"],
        "w20_c_theta_2m4": w20_t4["c_DP"],
        "w20_c_theta_2m6": w20_t6["c_DP"],
        "w20_c_theta_2m8": w20_t8["c_DP"],
        "w20_memory_reduction_2m8_vs_1": mem_red_t8,
        "rho_24b_c_vs_sqrt_r": round(rho_c_vs_sqrt_r, 4),
        "elapsed_s": elapsed,
    }
    print(json.dumps(out))


if __name__ == "__main__":
    main()
