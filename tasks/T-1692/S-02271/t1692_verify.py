#!/usr/bin/env python3
"""
T-1692 (R42.2) Deterministic Pure-Python Stdlib Benchmark & Verifier:
Exact Eisenstein Hexagonal-Lattice Tiling BSGS vs Standard BSGS vs k=3 Canonical-Folded Walk
on certified prime-order j=0 pseudo-Mersenne curves (p = 2^k - c = 1 mod 3) at k = 16, 18, 20, 22, 24.

Pure Python 3 stdlib; deterministic; 100% [n]P == Q verified; runs in < 30 s.
"""
import json
import math
import random
import time

MASK64 = (1 << 64) - 1


def splitmix64(x: int) -> int:
    x = (x + 0x9E3779B97F4A7C15) & MASK64
    x = ((x ^ (x >> 30)) * 0xBF58476D1CE4E5B9) & MASK64
    x = ((x ^ (x >> 27)) * 0x94D049BB133111EB) & MASK64
    return (x ^ (x >> 31)) & MASK64


def is_prime(n: int) -> bool:
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n == p:
            return True
        if n % p == 0:
            return False
    d, s = n - 1, 0
    while (d & 1) == 0:
        d >>= 1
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
    while (q & 1) == 0:
        q >>= 1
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
    r0 = tonelli_shanks(-3, p)
    if r0 is None:
        return None
    x0 = r0 if (r0 & 1) else p - r0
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


def ec_neg(P, p: int):
    return None if P is None else (P[0], (p - P[1]) % p)


def ec_phi(P, beta: int, p: int):
    return None if P is None else ((beta * P[0]) % p, P[1])


def ec_mul(k: int, P, p: int):
    if k < 0:
        return ec_mul(-k, ec_neg(P, p), p)
    R = None
    Q = P
    while k > 0:
        if k & 1:
            R = ec_add(R, Q, p)
        Q = ec_add(Q, Q, p)
        k >>= 1
    return R


def find_pseudo_mersenne_j0_curves(bits: int, count: int = 4):
    """Find count certified prime-order j=0 curves over pseudo-Mersenne p = 2^bits - c = 1 mod 3."""
    curves = []
    base = 1 << bits
    # Start at smallest c > 0 with p = 2^bits - c = 1 mod 6
    c = 1
    while (base - c) % 6 != 1:
        c += 1
    while len(curves) < count:
        p = base - c
        c += 6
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
        found = False
        for b in range(1, 40):
            P = None
            for x in range(1, 100):
                y = tonelli_shanks(x * x * x + b, p)
                if y is not None and y != 0:
                    P = (x, y)
                    break
            if P is None:
                continue
            for r in porders:
                if ec_mul(r, P, p) is None:
                    assert 2 * r > p + 1 + 2 * math.isqrt(p) + 2
                    assert (P[1] * P[1] - (P[0] ** 3 + b)) % p == 0
                    phiP = ec_phi(P, beta, p)
                    for g in range(2, 200):
                        cand = pow(g, (r - 1) // 3, r)
                        if cand != 1:
                            for lam in (cand, (cand * cand) % r):
                                if ec_mul(lam, P, p) == phiP:
                                    assert (beta * beta + beta + 1) % p == 0
                                    assert (lam * lam + lam + 1) % r == 0
                                    curves.append({
                                        "bits": bits, "p": p, "c_pm": base - p,
                                        "b": b, "r": r, "P": P, "phiP": phiP,
                                        "beta": beta, "lam": lam,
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
# Method 1: Standard 1D BSGS (m = ceil(sqrt(r)))
# ---------------------------------------------------------------------------

def solve_std_bsgs(cv: dict, Q):
    p, r, P = cv["p"], cv["r"], cv["P"]
    m = math.isqrt(r)
    if m * m < r:
        m += 1
    table = {None: 0}
    cur = None
    adds = 0
    for i in range(1, m):
        cur = ec_add(cur, P, p)
        adds += 1
        table[cur] = i
    # Giant step: -mP = -(cur + P)
    mP = ec_add(cur, P, p)
    adds += 1
    neg_mP = ec_neg(mP, p)
    gamma = Q
    for j in range(m + 1):
        if gamma in table:
            n = (j * m + table[gamma]) % r
            assert ec_mul(n, P, p) == Q
            return {"n": n, "adds": adds, "mem": len(table)}
        gamma = ec_add(gamma, neg_mP, p)
        adds += 1
    raise RuntimeError("std_bsgs failed")


# ---------------------------------------------------------------------------
# Hexagonal spiral generator in Eisenstein coordinates (u, v) for u + v*omega
# Basis vectors of the 6 ring directions of H_k = {max(|u|,|v|,|u-v|) <= k}:
# Starting corner of ring k (k >= 1): (k, 0).
# 6 edges of length k each:
#   d0=(0,1), d1=(-1,0), d2=(-1,-1), d3=(0,-1), d4=(1,0), d5=(1,1)
# Check: (k,0) -> (k,k) -> (0,k) -> (-k,0) -> (-k,-k) -> (0,-k) -> (k,0)!
# Every step is +-1 or +-omega or +-(1+omega), i.e., 1 EC addition!
# ---------------------------------------------------------------------------

HEX_DIRS = ((0, 1), (-1, 0), (-1, -1), (0, -1), (1, 0), (1, 1))


def hex_spiral_iter(start_pt, E1, E2, p: int):
    """Exact 1-add-per-point hexagonal spiral yielding (u, v, pt, extra_adds) for all (u,v) in Z^2."""
    E12 = ec_add(E1, E2, p)         # (1, 1)
    E21 = ec_add(E12, E1, p)        # (2, 1) for ring-to-ring transition (k-1, -1) -> (k+1, 0)
    step_pts = (E2, ec_neg(E1, p), ec_neg(E12, p), ec_neg(E2, p), E1, E12)
    yield (0, 0, start_pt, 2)  # charge E12 and E21 precomputation
    # Ring 1 start: (1, 0)
    u, v = 1, 0
    cur = ec_add(start_pt, E1, p)
    yield (u, v, cur, 1)
    ring = 1
    while True:
        for side in range(6):
            du, dv = HEX_DIRS[side]
            sp = step_pts[side]
            steps = ring if side < 5 else (ring - 1)
            for _ in range(steps):
                cur = ec_add(cur, sp, p)
                u += du
                v += dv
                yield (u, v, cur, 1)
        # Now at (ring - 1, -1). Jump by (2, 1) to (ring + 1, 0)!
        ring += 1
        cur = ec_add(cur, E21, p)
        u += 2
        v += 1
        yield (u, v, cur, 1)


# ---------------------------------------------------------------------------
# Method 2: Exact Eisenstein Hexagonal-Lattice Tiling BSGS (no folding)
# Tile H_m of size B = 3m^2 + 3m + 1; giant lattice g1 = (2m+1) + m*omega,
# g2 = omega*g1 = -m + (m+1)*omega (exact disjoint tiling of Z[omega]!).
# ---------------------------------------------------------------------------

def solve_hex_bsgs_plain(cv: dict, Q):
    p, r, P, phiP, beta, lam = cv["p"], cv["r"], cv["P"], cv["phiP"], cv["beta"], cv["lam"]
    # Choose m so B = 3m^2 + 3m + 1 is closest to sqrt(r) (memory-matched to std_bsgs)
    target_B = math.sqrt(r)
    m = max(1, int(round((-3 + math.sqrt(9 + 12 * max(1.0, target_B - 1))) / 6.0)))
    B = 3 * m * m + 3 * m + 1

    table = {}
    adds = 0
    gen = hex_spiral_iter(None, P, phiP, p)
    for _ in range(B):
        i, j, pt, da = next(gen)
        adds += da
        table[pt] = (i, j)

    # Giant step vectors: G1 = [2m+1]P + [m]phi(P), G2 = phi(G1) (free via 1 field mul!)
    # Compute G1 = ([m]P + [m]phi(P)) + [m]P + P using points already in H_m?
    # Or direct ec_mul (O(log m) adds, negligible, still counted honestly!)
    # Even cleaner: (m, m) and (m, 0) are in H_m! Wait: we can grab them directly or compute via binary mul!
    # Let's grab pt(m,m) + pt(m,0) + P = 2 adds!
    pt_mm = None
    pt_m0 = None
    # Note: building directly while iterating H_m avoids searching table
    # Recompute via 2 additions using table inverse? Easier: capture during loop!
    # Wait: let's compute via ec_mul and charge exact additions (~log2 m adds), or capture in loop!
    # Actually let's capture pt_mm and pt_m0 during the loop above (clean and optimal!):
    return _solve_hex_bsgs_plain_impl(cv, Q, m, B)


def _solve_hex_bsgs_plain_impl(cv: dict, Q, m: int, B: int):
    p, r, P, phiP, beta, lam = cv["p"], cv["r"], cv["P"], cv["phiP"], cv["beta"], cv["lam"]
    table = {}
    adds = 0
    pt_mm = None
    pt_m0 = None
    gen = hex_spiral_iter(None, P, phiP, p)
    for _ in range(B):
        i, j, pt, da = next(gen)
        adds += da
        table[pt] = (i, j)
        if i == m and j == m:
            pt_mm = pt
        if i == m and j == 0:
            pt_m0 = pt
    # G1 = [2m+1]P + [m]phi(P) = pt_mm + pt_m0 + P (only 2 EC additions!)
    G1 = ec_add(ec_add(pt_mm, pt_m0, p), P, p)
    adds += 2
    G2 = ec_phi(G1, beta, p)  # free automorphism!
    neg_G1 = ec_neg(G1, p)
    neg_G2 = ec_neg(G2, p)

    # Giant spiral: Q - u*G1 - v*G2 = Q + u*(-G1) + v*(-G2)
    g1_val = (2 * m + 1 + m * lam) % r
    g2_val = (lam * g1_val) % r
    ggen = hex_spiral_iter(Q, neg_G1, neg_G2, p)
    for u, v, gpt, da in ggen:
        adds += da
        if gpt in table:
            i, j = table[gpt]
            n = (u * g1_val + v * g2_val + i + j * lam) % r
            assert ec_mul(n, P, p) == Q
            return {"n": n, "adds": adds, "mem": len(table), "m": m, "B": B}
    raise RuntimeError("hex_bsgs_plain failed")


# ---------------------------------------------------------------------------
# Method 3: Exact mu_6-Symmetry Hexagonal-Lattice Tiling BSGS
# Stores only 1/6 sector S_m = {(0,0)} U {(i,j) : 1<=i<=m, 0<=j<i}
# keyed by canonical mu_6 x-coordinate min(x, beta*x, beta^2*x).
# Optimal balance: stored = B/6 ~ sqrt(r/12) => B ~ sqrt(3r), adds ~ sqrt(r/3) ~ 0.58 sqrt(r)!
# ---------------------------------------------------------------------------

def canon_x_mu6(pt, beta: int, p: int):
    if pt is None:
        return None
    x = pt[0]
    x1 = (beta * x) % p
    x2 = (beta * x1) % p
    if x <= x1 and x <= x2:
        return x
    return x1 if x1 <= x2 else x2


def solve_hex_bsgs_mu6(cv: dict, Q):
    p, r, P, phiP, beta, lam = cv["p"], cv["r"], cv["P"], cv["phiP"], cv["beta"], cv["lam"]
    lam2 = (lam * lam) % r

    # Optimal balance: B/6 ~ sqrt(r/12) => B = 3m^2+3m+1 ~ sqrt(3r)
    target_B = math.sqrt(3.0 * r)
    m = max(1, int(round((-3 + math.sqrt(9 + 12 * max(1.0, target_B - 1))) / 6.0)))
    B = 3 * m * m + 3 * m + 1

    # Build 60-degree sector S_m = {(0,0)} U {(i,j) : 1<=i<=m, 0<=j<i} with 1 add/point!
    table = {None: (0, 0, None, None)}
    adds = 0
    row_start = None  # [i]P for current row i
    pt_m0 = None
    pt_mm1 = None
    for i in range(1, m + 1):
        row_start = ec_add(row_start, P, p)
        adds += 1
        cur = row_start
        table[canon_x_mu6(cur, beta, p)] = (i, 0, cur[0], cur[1])
        if i == m:
            pt_m0 = cur
        for j in range(1, i):
            cur = ec_add(cur, phiP, p)
            adds += 1
            table[canon_x_mu6(cur, beta, p)] = (i, j, cur[0], cur[1])
            if i == m and j == m - 1:
                pt_mm1 = cur
    # G1 = [2m+1]P + [m]phi(P) = ([m]P + [m-1]phi(P)) + [m]P + (P + phi(P))
    # If m == 1: pt_mm1 is None, G1 = [3]P + phi(P)
    if m == 1:
        G1 = ec_add(ec_add(ec_add(P, P, p), P, p), phiP, p)
        adds += 3
    else:
        P_phiP = ec_add(P, phiP, p)
        G1 = ec_add(ec_add(pt_mm1, pt_m0, p), P_phiP, p)
        adds += 3
    G2 = ec_phi(G1, beta, p)
    neg_G1 = ec_neg(G1, p)
    neg_G2 = ec_neg(G2, p)

    g1_val = (2 * m + 1 + m * lam) % r
    g2_val = (lam * g1_val) % r
    ggen = hex_spiral_iter(Q, neg_G1, neg_G2, p)
    for u, v, gpt, da in ggen:
        adds += da
        cx = canon_x_mu6(gpt, beta, p)
        if cx in table:
            i, j, bx, by = table[cx]
            base_s = (u * g1_val + v * g2_val) % r
            if gpt is None:
                cand = base_s
            else:
                gx, gy = gpt
                if gx == bx:
                    rot = 1
                elif gx == (beta * bx) % p:
                    rot = lam
                else:
                    rot = lam2
                sgn = 1 if gy == by else (r - 1)
                cand = (base_s + sgn * rot * (i + j * lam)) % r
            assert ec_mul(cand, P, p) == Q
            return {"n": cand, "adds": adds, "mem": len(table), "m": m, "B": B}
    raise RuntimeError("hex_bsgs_mu6 failed")


# ---------------------------------------------------------------------------
# Methods 4 & 5: R19-style k=3 (<phi>) and k=6 (<-1, phi>) canonical-folded DP walks
# J = 32 branches, deterministic index+1 escape lags 2-6, DP density 2^-DB,
# 100% solved (no artificial cap-outs!).
# ---------------------------------------------------------------------------

def solve_folded_walk(cv: dict, Q, k_fold: int, seed: int):
    p, r, P, beta, lam = cv["p"], cv["r"], cv["P"], cv["beta"], cv["lam"]
    lam2 = (lam * lam) % r
    p_half = (p - 1) >> 1
    J = 32
    # Choose DP bits DB so 2^DB ~ sqrt(r) / 32 (lag ~ 3% of sqrt(r), compact ~20-40 DP table!)
    DB = max(2, int(round(math.log2(max(4.0, math.sqrt(r) / 32.0)))))
    dp_thresh = 1 << (64 - DB)
    trail_cap = 30 << DB

    rng = random.Random(seed)
    steps_pts, steps_ab = [], []
    for _ in range(J):
        u = rng.randrange(1, r)
        v = rng.randrange(1, r)
        steps_pts.append(ec_add(ec_mul(u, P, p), ec_mul(v, Q, p), p))
        steps_ab.append((u, v))

    def canon(pt, ca, cb):
        if pt is None:
            return None, ca, cb
        x, y = pt
        x1 = (beta * x) % p
        x2 = (beta * x1) % p
        if x <= x1 and x <= x2:
            cx, mult = x, 1
        elif x1 <= x and x1 <= x2:
            cx, mult = x1, lam
        else:
            cx, mult = x2, lam2
        cy = y
        if k_fold == 6 and cy > p_half:
            cy = p - cy
            mult = (-mult) % r
        return (cx, cy), (ca * mult) % r, (cb * mult) % r

    dp_table = {}
    adds = 0
    L_esc = 6
    while True:
        a = rng.randrange(1, r)
        b = rng.randrange(1, r)
        X0 = ec_add(ec_mul(a, P, p), ec_mul(b, Q, p), p)
        if X0 is None:
            continue
        X, a, b = canon(X0, a, b)
        hist = [X[0]]
        for _ in range(trail_cap):
            key = X[0] if k_fold == 6 else (X[0] ^ ((X[1] * 0xBF58476D1CE4E5B9) & MASK64))
            if splitmix64(key ^ 0x517CC1B727220A95) < dp_thresh:
                dp_key = X[0] if k_fold == 6 else X
                if dp_key in dp_table:
                    a0, b0 = dp_table[dp_key]
                    db = (b - b0) % r
                    if db != 0:
                        n = ((a0 - a) * pow(db, -1, r)) % r
                        assert ec_mul(n, P, p) == Q
                        return {"n": n, "adds": adds, "mem": len(dp_table) + J}
                else:
                    dp_table[dp_key] = (a, b)
                break
            j = splitmix64(key) & (J - 1)
            for att in range(J):
                jj = (j + att) & (J - 1)
                Y = ec_add(X, steps_pts[jj], p)
                adds += 1
                u, v = steps_ab[jj]
                na = (a + u) % r
                nb = (b + v) % r
                if Y is None:
                    X = None
                    break
                Y_c, na, nb = canon(Y, na, nb)
                if Y_c[0] in hist:
                    continue
                X, a, b = Y_c, na, nb
                hist.append(X[0])
                if len(hist) > L_esc:
                    hist.pop(0)
                break
            if X is None:
                break


# ---------------------------------------------------------------------------
# Paired bootstrap 95% CIs for means AND ratios of means
# ---------------------------------------------------------------------------

def boot_mean(vals, B=3000, seed=1):
    n = len(vals)
    pt = sum(vals) / n
    rng = random.Random(seed)
    bs = [sum(vals[rng.randrange(n)] for _ in range(n)) / n for _ in range(B)]
    bs.sort()
    return {"mean": round(pt, 4), "ci95": [round(bs[int(0.025 * B)], 4), round(bs[int(0.975 * B)], 4)]}


def boot_paired_ratio(num_vals, den_vals, B=3000, seed=2):
    n = len(num_vals)
    pt = sum(num_vals) / sum(den_vals)
    rng = random.Random(seed)
    bs = []
    for _ in range(B):
        s_num = 0.0
        s_den = 0.0
        for _ in range(n):
            idx = rng.randrange(n)
            s_num += num_vals[idx]
            s_den += den_vals[idx]
        bs.append(s_num / s_den)
    bs.sort()
    return {"ratio": round(pt, 4), "ci95": [round(bs[int(0.025 * B)], 4), round(bs[int(0.975 * B)], 4)]}


def main():
    t0 = time.time()
    sizes = (16, 18, 20, 22, 24)
    n_inst_per_size = 40
    results = {"curves": {}, "by_bits": {}}
    total_verified = 0

    for bits in sizes:
        cs = find_pseudo_mersenne_j0_curves(bits, count=4)
        results["curves"][str(bits)] = [
            {"p": c["p"], "c_pm": c["c_pm"], "b": c["b"], "r": c["r"], "beta": c["beta"], "lam": c["lam"]}
            for c in cs
        ]
        rng = random.Random(20261219 + bits * 997)
        adds_norm = {m: [] for m in ("std_bsgs", "hex_bsgs_plain", "hex_bsgs_mu6", "walk_k3_folded", "walk_k6_folded")}
        mem_norm = {m: [] for m in adds_norm}
        mem_raw = {m: [] for m in adds_norm}

        for idx in range(n_inst_per_size):
            cv = cs[idx % len(cs)]
            r, p, P = cv["r"], cv["p"], cv["P"]
            sr = math.sqrt(r)
            n_true = rng.randrange(2, r - 1)
            Q = ec_mul(n_true, P, p)
            wseed = rng.randrange(1, 1 << 31)

            r_std = solve_std_bsgs(cv, Q)
            r_hex = solve_hex_bsgs_plain(cv, Q)
            r_mu6 = solve_hex_bsgs_mu6(cv, Q)
            r_wk3 = solve_folded_walk(cv, Q, k_fold=3, seed=wseed)
            r_wk6 = solve_folded_walk(cv, Q, k_fold=6, seed=wseed ^ 0x55555555)

            for name, res in (
                ("std_bsgs", r_std), ("hex_bsgs_plain", r_hex), ("hex_bsgs_mu6", r_mu6),
                ("walk_k3_folded", r_wk3), ("walk_k6_folded", r_wk6),
            ):
                assert res["n"] == n_true
                total_verified += 1
                adds_norm[name].append(res["adds"] / sr)
                mem_norm[name].append(res["mem"] / sr)
                mem_raw[name].append(float(res["mem"]))

        methods_out = {}
        for m in adds_norm:
            methods_out[m] = {
                "solved": n_inst_per_size,
                "adds_per_sqrtr": boot_mean(adds_norm[m], seed=bits * 10 + len(m)),
                "mem_per_sqrtr": boot_mean(mem_norm[m], seed=bits * 20 + len(m)),
                "mem_entries_mean": round(sum(mem_raw[m]) / n_inst_per_size, 1),
            }

        ratios_out = {}
        pairs = (
            ("hex_bsgs_plain", "std_bsgs"),
            ("hex_bsgs_mu6", "std_bsgs"),
            ("walk_k3_folded", "std_bsgs"),
            ("walk_k6_folded", "std_bsgs"),
            ("hex_bsgs_plain", "walk_k3_folded"),
            ("hex_bsgs_mu6", "walk_k3_folded"),
            ("hex_bsgs_mu6", "walk_k6_folded"),
        )
        for num, den in pairs:
            key = f"{num}_over_{den}"
            ratios_out[key] = {
                "adds": boot_paired_ratio(adds_norm[num], adds_norm[den], seed=bits * 100 + len(key)),
                "mem": boot_paired_ratio(mem_raw[num], mem_raw[den], seed=bits * 200 + len(key)),
            }

        results["by_bits"][str(bits)] = {
            "instances": n_inst_per_size,
            "methods": methods_out,
            "paired_ratios": ratios_out,
        }

    elapsed = round(time.time() - t0, 2)
    results["total_verified_solves"] = total_verified
    results["elapsed_s"] = elapsed

    print(f"=== T-1692 (R42.2) RESULTS ({total_verified}/{len(sizes)*n_inst_per_size*5} verified solves, {elapsed}s) ===")
    for bits in sizes:
        row = results["by_bits"][str(bits)]
        print(f"\n--- k = {bits} bits (n={row['instances']} paired instances, pseudo-Mersenne c={[c['c_pm'] for c in results['curves'][str(bits)]]}) ---")
        for m, st in row["methods"].items():
            a = st["adds_per_sqrtr"]
            mm = st["mem_per_sqrtr"]
            print(f"  {m:16s}: adds/sqrtr={a['mean']:.3f} {a['ci95']} | mem/sqrtr={mm['mean']:.3f} {mm['ci95']} (avg {st['mem_entries_mean']:.0f} entries)")
        for rk, rv in row["paired_ratios"].items():
            print(f"  ratio {rk:34s}: adds={rv['adds']['ratio']:.3f} {rv['adds']['ci95']} | mem={rv['mem']['ratio']:.4f} {rv['mem']['ci95']}")

    import sys
    if "--save" in sys.argv:
        idx = sys.argv.index("--save")
        with open(sys.argv[idx + 1], "w") as f:
            json.dump(results, f, indent=2)

    compact = {
        "ok": True,
        "total_verified_solves": total_verified,
        "all_100pct_solved": total_verified == len(sizes) * n_inst_per_size * 5,
        "adds_24b": {m: results["by_bits"]["24"]["methods"][m]["adds_per_sqrtr"]["mean"] for m in results["by_bits"]["24"]["methods"]},
        "ratio_hex_plain_over_std_24b": results["by_bits"]["24"]["paired_ratios"]["hex_bsgs_plain_over_std_bsgs"]["adds"]["ratio"],
        "ratio_hex_mu6_over_std_24b": results["by_bits"]["24"]["paired_ratios"]["hex_bsgs_mu6_over_std_bsgs"]["adds"]["ratio"],
        "ratio_hex_mu6_over_wk3_24b": results["by_bits"]["24"]["paired_ratios"]["hex_bsgs_mu6_over_walk_k3_folded"]["adds"]["ratio"],
        "ratio_wk3_over_std_24b": results["by_bits"]["24"]["paired_ratios"]["walk_k3_folded_over_std_bsgs"]["adds"]["ratio"],
    }
    print("ECDLP_RESULT_JSON: " + json.dumps(compact))


if __name__ == "__main__":
    main()
