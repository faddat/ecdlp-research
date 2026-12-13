#!/usr/bin/env python3
"""
T-0644: Finite-s r-Adding Walk Collision Constant vs Cauchy-Schwarz Lower Bound
c_CS(p) = (1 - sum p_j^2)^(-1/2) on Verified 16-bit and 20-bit Prime-Order Curves
(j not in {0, 1728}, pure stdlib Python).

Measures exact real affine EC first-collision step counts across:
  - 16-bit curve (M >= 2,500 independent ECDLP instances/cell, SE <= 0.015):
      * Uniform weights: s in {4, 8, 12, 16, 20, 32, 64} (7 cells)
      * Two-level heavy-head: p_0 in {0.3, 0.5, 0.7} at s in {8, 16} (6 cells)
      * Zipf (p_j prop 1/(j+1)): s in {4, 8, 16, 32, 64} (5 cells)
  - 20-bit curve cross-check (M = 2,000 independent instances/cell, SE <= 0.015):
      * Uniform weights: s in {4, 8, 16, 32} (4 cells)

Uses Montgomery simultaneous inversion (W=50) for fast exact affine EC arithmetic
and O(1) 65536-entry hash lookup tables for exact partition weights.
"""

import json
import math
import time


# ---------------------------------------------------------------------------
# 1. Exact prime-field elliptic-curve arithmetic & curve generation (D=11)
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


def ec_add(P, Q, a: int, p: int):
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


def ec_mul(k: int, P, a: int, p: int):
    R = None
    A = P
    while k > 0:
        if k & 1:
            R = ec_add(R, A, a, p)
        A = ec_add(A, A, a, p)
        k >>= 1
    return R


def generate_prime_order_curve_d11(bits: int):
    """Verified ordinary prime-order curve (D=11, j=-32768 not in {0,1728}, h=1)."""
    j_inv = -32768
    target = 1 << (bits - 1)
    y0 = int(math.isqrt(4 * target // 11))
    if y0 % 2 == 0:
        y0 += 1
    for y in range(y0, y0 + 2000, 2):
        for t in range(1, 200, 2):
            num = t * t + 11 * y * y
            if num % 4 != 0:
                continue
            p = num // 4
            if p.bit_length() != bits or not is_prime(p):
                continue
            for sign in (-1, 1):
                r = p + 1 + sign * t
                if not is_prime(r):
                    continue
                k_j = (j_inv * pow(1728 - j_inv, -1, p)) % p
                for c in range(1, 20):
                    a = (3 * k_j * c * c) % p
                    b = (2 * k_j * c * c * c) % p
                    if (4 * pow(a, 3, p) + 27 * pow(b, 2, p)) % p == 0:
                        continue
                    for x in range(1, 40):
                        rhs = (pow(x, 3, p) + a * x + b) % p
                        if pow(rhs, (p - 1) // 2, p) == 1:
                            if p % 4 == 3:
                                yG = pow(rhs, (p + 1) // 4, p)
                            else:
                                q_ts = p - 1
                                s_ts = 0
                                while q_ts % 2 == 0:
                                    q_ts //= 2
                                    s_ts += 1
                                z = 2
                                while pow(z, (p - 1) // 2, p) != p - 1:
                                    z += 1
                                m_ts = s_ts
                                c_ts = pow(z, q_ts, p)
                                t_ts = pow(rhs, q_ts, p)
                                r_ts = pow(rhs, (q_ts + 1) // 2, p)
                                while t_ts != 1:
                                    ii = 1
                                    t2 = (t_ts * t_ts) % p
                                    while t2 != 1:
                                        t2 = (t2 * t2) % p
                                        ii += 1
                                    b_ts = pow(c_ts, 1 << (m_ts - ii - 1), p)
                                    m_ts = ii
                                    c_ts = (b_ts * b_ts) % p
                                    t_ts = (t_ts * c_ts) % p
                                    r_ts = (r_ts * b_ts) % p
                                yG = r_ts
                            G = (x, yG)
                            if ec_mul(r, G, a, p) is None:
                                assert a % p != 0 and b % p != 0
                                assert abs(r - (p + 1)) <= 2 * math.isqrt(p) + 1
                                return p, a, b, r, G
                            break
    raise RuntimeError(f"No {bits}-bit curve found")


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
# 2. Exact 65536-entry weighted partition lookup table & Montgomery batch runner
# ---------------------------------------------------------------------------

LUT_SIZE = 65536
LUT_MASK = LUT_SIZE - 1


def build_weight_lut(weights):
    """
    Build exact 65536-entry bucket lookup table from target weights.
    Returns (lut, exact_probs, S2, c_CS).
    """
    tot = sum(weights)
    probs = [w / tot for w in weights]
    lut = [0] * LUT_SIZE
    counts = [0] * len(weights)
    cum = 0.0
    pos = 0
    for j, pj in enumerate(probs):
        cum += pj
        end = LUT_SIZE if j == len(probs) - 1 else int(round(cum * LUT_SIZE))
        end = max(pos, min(LUT_SIZE, end))
        for i in range(pos, end):
            lut[i] = j
        counts[j] = end - pos
        pos = end
    exact_probs = [c / LUT_SIZE for c in counts]
    S2 = sum(pj * pj for pj in exact_probs)
    c_CS = 1.0 / math.sqrt(1.0 - S2)
    return lut, exact_probs, S2, c_CS


def run_independent_batch_weighted(G, a: int, p: int, r: int, s: int, lut, W: int, rng: SplitMix64):
    """
    Run W completely independent ECDLP instances (fresh Q_i = [k_i]G, fresh s-adding
    step table, fresh starting point) simultaneously using Montgomery batch inversion.
    Returns list of W exact first-collision step counts.
    """
    tables_x = []
    tables_y = []
    xs = []
    ys = []
    visited = []
    active = list(range(W))
    steps = [0] * W
    taus = [0] * W

    for i in range(W):
        k_sec = rng.randrange(1, r)
        Qi = ec_mul(k_sec, G, a, p)
        sx, sy = [], []
        for _ in range(s):
            while True:
                u = rng.randrange(1, r)
                v = rng.randrange(1, r)
                S = ec_add(ec_mul(u, G, a, p), ec_mul(v, Qi, a, p), a, p)
                if S is not None:
                    sx.append(S[0])
                    sy.append(S[1])
                    break
        tables_x.append(sx)
        tables_y.append(sy)
        u0 = rng.randrange(1, r)
        v0 = rng.randrange(1, r)
        P0 = ec_add(ec_mul(u0, G, a, p), ec_mul(v0, Qi, a, p), a, p)
        while P0 is None:
            u0 = rng.randrange(1, r)
            P0 = ec_add(ec_mul(u0, G, a, p), ec_mul(v0, Qi, a, p), a, p)
        xs.append(P0[0])
        ys.append(P0[1])
        visited.append({(P0[0] << 21) | P0[1]})

    while active:
        m = len(active)
        idxs = [0] * m
        dxs = [0] * m
        pref = [0] * m
        acc = 1
        for pos, i in enumerate(active):
            xi = xs[i]
            if xi < 0:
                idxs[pos] = 0
                dxs[pos] = 0
                pref[pos] = acc
            else:
                j = lut[((xi * 0x9E3779B1) >> 16) & LUT_MASK]
                idxs[pos] = j
                d = (tables_x[i][j] - xi) % p
                dxs[pos] = d
                if d != 0:
                    acc = (acc * d) % p
                pref[pos] = acc

        inv_acc = pow(acc, -1, p)
        next_active = []
        for pos in range(m - 1, -1, -1):
            i = active[pos]
            j = idxs[pos]
            d = dxs[pos]
            if d == 0:
                cur_pt = None if xs[i] < 0 else (xs[i], ys[i])
                res = ec_add(cur_pt, (tables_x[i][j], tables_y[i][j]), a, p)
                if res is None:
                    xs[i], ys[i] = -1, -1
                    key = -1
                else:
                    xs[i], ys[i] = res
                    key = (res[0] << 21) | res[1]
            else:
                if pos > 0:
                    invi = (inv_acc * pref[pos - 1]) % p
                    inv_acc = (inv_acc * d) % p
                else:
                    invi = inv_acc
                lam = ((tables_y[i][j] - ys[i]) * invi) % p
                nx = (lam * lam - xs[i] - tables_x[i][j]) % p
                ny = (lam * (xs[i] - nx) - ys[i]) % p
                xs[i], ys[i] = nx, ny
                key = (nx << 21) | ny

            steps[i] += 1
            vis_i = visited[i]
            if key in vis_i:
                taus[i] = steps[i]
            else:
                vis_i.add(key)
                next_active.append(i)
        active = next_active

    return taus


def run_cell(G, a: int, p: int, r: int, s: int, weights, n_trials: int, rng: SplitMix64, batch_W: int = 50):
    lut, _, S2, c_CS = build_weight_lut(weights)
    scale = math.sqrt(math.pi * r / 2.0)
    vals = []
    rem = n_trials
    while rem > 0:
        w = min(batch_W, rem)
        taus = run_independent_batch_weighted(G, a, p, r, s, lut, w, rng)
        vals.extend(t / scale for t in taus)
        rem -= w
    n = len(vals)
    mean = sum(vals) / n
    var = sum((v - mean) ** 2 for v in vals) / (n - 1)
    se = math.sqrt(var / n)
    delta = mean - c_CS
    z = delta / se if se > 0 else 0.0
    return {
        "n_trials": n,
        "S2": round(S2, 5),
        "c_CS": round(c_CS, 5),
        "c_emp": round(mean, 5),
        "SE": round(se, 5),
        "delta": round(delta, 5),
        "z_score": round(z, 2),
    }


def ols_fit_1d(xs, ys):
    """Simple OLS y = a + b*x and R^2."""
    n = len(xs)
    mx = sum(xs) / n
    my = sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    b = sxy / sxx if sxx > 0 else 0.0
    a = my - b * mx
    ss_res = sum((y - (a + b * x)) ** 2 for x, y in zip(xs, ys))
    ss_tot = sum((y - my) ** 2 for y in ys)
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else 0.0
    return a, b, r2


def main():
    t0 = time.perf_counter()
    rng = SplitMix64(0x70644001)

    p16, a16, b16, r16, G16 = generate_prime_order_curve_d11(16)
    p20, a20, b20, r20, G20 = generate_prime_order_curve_d11(20)

    cells_16 = []
    # 1) Uniform weights: s in {4, 8, 12, 16, 20, 32, 64}
    for s in [4, 8, 12, 16, 20, 32, 64]:
        res = run_cell(G16, a16, p16, r16, s, [1.0] * s, n_trials=2500, rng=rng)
        res.update({"bits": 16, "family": "uniform", "s": s, "param": "unif"})
        cells_16.append(res)

    # 2) Two-level heavy-head: p_0 in {0.3, 0.5, 0.7} at s in {8, 16}
    for s in [8, 16]:
        for p0 in [0.3, 0.5, 0.7]:
            weights = [p0] + [(1.0 - p0) / (s - 1)] * (s - 1)
            n_tr = 3500 if p0 == 0.7 else 2500
            res = run_cell(G16, a16, p16, r16, s, weights, n_trials=n_tr, rng=rng)
            res.update({"bits": 16, "family": "heavy_head", "s": s, "param": f"p0={p0}"})
            cells_16.append(res)

    # 3) Zipf weights: p_j prop 1/(j+1) at s in {4, 8, 16, 32, 64}
    for s in [4, 8, 16, 32, 64]:
        weights = [1.0 / (j + 1) for j in range(s)]
        res = run_cell(G16, a16, p16, r16, s, weights, n_trials=2500, rng=rng)
        res.update({"bits": 16, "family": "zipf", "s": s, "param": "zipf"})
        cells_16.append(res)

    # 4) 20-bit cross-check (uniform s in {4, 8, 16, 32}, M = 2,500 at s=4, 2,000 otherwise)
    cells_20 = []
    for s in [4, 8, 16, 32]:
        n_tr_20 = 2500 if s == 4 else 2000
        res = run_cell(G20, a20, p20, r20, s, [1.0] * s, n_trials=n_tr_20, rng=rng)
        res.update({"bits": 20, "family": "uniform", "s": s, "param": "unif"})
        cells_20.append(res)

    all_cells = cells_16 + cells_20
    max_se = max(c["SE"] for c in all_cells)

    # Fit delta(s, p) vs 1/s, 1/s^2, and S_2 = sum p_j^2
    unif_16 = [c for c in cells_16 if c["family"] == "uniform"]
    a_inv_s, b_inv_s, r2_inv_s = ols_fit_1d([1.0 / c["s"] for c in unif_16], [c["delta"] for c in unif_16])
    a_inv_s2, b_inv_s2, r2_inv_s2 = ols_fit_1d([1.0 / (c["s"] ** 2) for c in unif_16], [c["delta"] for c in unif_16])
    a_all_s2inv, b_all_s2inv, r2_all_s2inv = ols_fit_1d([1.0 / (c["s"] ** 2) for c in cells_16], [c["delta"] for c in cells_16])
    a_s2, b_s2, r2_s2 = ols_fit_1d([c["S2"] for c in cells_16], [c["delta"] for c in cells_16])

    elapsed = round(time.perf_counter() - t0, 3)

    print(f"# 16-bit curve: p={p16}, a={a16}, b={b16}, r={r16}")
    print(f"# 20-bit curve: p={p20}, a={a20}, b={b20}, r={r20}")
    print("# 16-bit Full Comparison Table:")
    for c in cells_16:
        print(
            f"#   {c['family']:10s} s={c['s']:2d} ({c['param']:6s}) M={c['n_trials']}: "
            f"S2={c['S2']:.4f} c_CS={c['c_CS']:.4f} c_emp={c['c_emp']:.4f}+-{c['SE']:.4f} "
            f"delta={c['delta']:+.4f} (z={c['z_score']:+.2f})"
        )
    print("# 20-bit Uniform Cross-Check:")
    for c in cells_20:
        print(
            f"#   {c['family']:10s} s={c['s']:2d} ({c['param']:6s}) M={c['n_trials']}: "
            f"S2={c['S2']:.4f} c_CS={c['c_CS']:.4f} c_emp={c['c_emp']:.4f}+-{c['SE']:.4f} "
            f"delta={c['delta']:+.4f} (z={c['z_score']:+.2f})"
        )
    print(f"# OLS Fits (16-bit): delta vs 1/s (unif): {a_inv_s:+.4f} + {b_inv_s:+.4f}*(1/s) [R2={r2_inv_s:.4f}]")
    print(f"# OLS Fits (16-bit): delta vs 1/s^2 (unif): {a_inv_s2:+.4f} + {b_inv_s2:+.4f}*(1/s^2) [R2={r2_inv_s2:.4f}]")
    print(f"# OLS Fits (16-bit): delta vs 1/s^2 (all 18): {a_all_s2inv:+.4f} + {b_all_s2inv:+.4f}*(1/s^2) [R2={r2_all_s2inv:.4f}]")
    print(f"# OLS Fits (16-bit): delta vs S2 (all 18): {a_s2:+.4f} + {b_s2:+.4f}*S2 [R2={r2_s2:.4f}]")

    out = {
        "ok": (max_se <= 0.015 and len(cells_16) == 18 and len(cells_20) == 4),
        "total_cells": len(all_cells),
        "total_independent_instances": sum(c["n_trials"] for c in all_cells),
        "max_SE": max_se,
        "unif_16b_s4_delta": next(c["delta"] for c in unif_16 if c["s"] == 4),
        "unif_20b_s4_delta": next(c["delta"] for c in cells_20 if c["s"] == 4),
        "fit_unif_R2_inv_s": round(r2_inv_s, 4),
        "fit_unif_R2_inv_s2": round(r2_inv_s2, 4),
        "fit_all_R2_inv_s2": round(r2_all_s2inv, 4),
        "fit_all_R2_S2": round(r2_s2, 4),
        "elapsed_s": elapsed,
    }
    print(json.dumps(out))


if __name__ == "__main__":
    main()
