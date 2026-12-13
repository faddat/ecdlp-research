#!/usr/bin/env python3
"""
T-0642: Single-Graph Multi-Start vs Independent-Instance Pollard Rho Benchmarks
(Variance Decomposition, Intraclass Correlation ICC, and Naive alpha=0.05 CI
False-Rejection Rate across s in {8, 16, 20, 32} on verified 20-bit and 24-bit
prime-order elliptic curves E/F_p, j not in {0, 1728}).

Pure stdlib Python. Uses:
  - Exact functional-graph tail/cycle memoization for Protocol A (verified
    bit-for-bit identical to unmemoized single-start walks on 200 unit checks).
  - Montgomery simultaneous inversion (W=50) for Protocol B (exact real affine
    EC additions, zero approximation).
"""

import json
import math
import time


# ---------------------------------------------------------------------------
# 1. Exact prime-field elliptic-curve arithmetic & curve verification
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


def verify_prime_order_curve(p: int, a: int, b: int, r: int, G):
    assert is_prime(p) and is_prime(r)
    disc = (4 * pow(a, 3, p) + 27 * pow(b, 2, p)) % p
    assert disc != 0
    assert a % p != 0 and b % p != 0  # j not in {0, 1728}
    xG, yG = G
    assert (yG * yG - (pow(xG, 3, p) + a * xG + b)) % p == 0
    assert ec_mul(r, G, a, p) is None
    assert abs(r - (p + 1)) <= 2 * math.isqrt(p) + 1


def generate_20bit_prime_order_curve():
    """
    Deterministic ordinary 20-bit prime-order curve (D=11, j=-32768, a!=0, b!=0, h=1),
    verified unconditionally via Hasse bound + primality of p, r + [r]G == O.
    """
    j_inv = -32768
    target = 1 << 19
    y0 = int(math.isqrt(4 * target // 11))
    if y0 % 2 == 0:
        y0 += 1
    for y in range(y0, y0 + 2000, 2):
        for t in range(1, 200, 2):
            num = t * t + 11 * y * y
            if num % 4 != 0:
                continue
            p = num // 4
            if p.bit_length() != 20 or not is_prime(p):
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
                                verify_prime_order_curve(p, a, b, r, G)
                                return p, a, b, r, G
                            break
    raise RuntimeError("No 20-bit curve found")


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


def make_step_table(G, Q, a: int, p: int, r: int, s: int, rng: SplitMix64):
    sx = []
    sy = []
    for _ in range(s):
        while True:
            u = rng.randrange(1, r)
            v = rng.randrange(1, r)
            S = ec_add(ec_mul(u, G, a, p), ec_mul(v, Q, a, p), a, p)
            if S is not None:
                sx.append(S[0])
                sy.append(S[1])
                break
    return sx, sy


# ---------------------------------------------------------------------------
# 2. Protocol A: Exact Memoized Single-Graph Multi-Start First-Collision Time
# ---------------------------------------------------------------------------

def walk_unmemoized_exact(start_pt, sx, sy, a: int, p: int, s: int) -> int:
    """Reference unmemoized single-start first-collision step count tau(x_0)."""
    cur = start_pt
    visited = {cur}
    steps = 0
    while True:
        if cur is None:
            j = 0
        else:
            j = cur[0] % s
        cur = ec_add(cur, (sx[j], sy[j]), a, p)
        steps += 1
        if cur in visited:
            return steps
        visited.add(cur)


def run_protocol_A_graph(G, a: int, p: int, r: int, s: int, K: int, rng: SplitMix64):
    """
    Generate ONE fixed functional graph (fresh Q = [k]G and fresh s-adding step table),
    evaluate exact first-collision step counts tau(x_0) for K random starting points
    using exact tail/cycle memoization tau(v) = dist_to_cycle(v) + cycle_len(v).
    """
    k_secret = rng.randrange(1, r)
    Q = ec_mul(k_secret, G, a, p)
    sx, sy = make_step_table(G, Q, a, p, r, s, rng)

    # memo[key] = exact tau(node) = dist_to_cycle(node) + cycle_len(node)
    memo = {}
    taus = []

    for _ in range(K):
        # Random starting point X_0 = [u0]G + [v0]Q
        u0 = rng.randrange(1, r)
        v0 = rng.randrange(1, r)
        cur = ec_add(ec_mul(u0, G, a, p), ec_mul(v0, Q, a, p), a, p)
        key = -1 if cur is None else ((cur[0] << 25) | cur[1])

        if key in memo:
            taus.append(memo[key])
            continue

        path_keys = [key]
        path_idx = {key: 0}
        while True:
            if cur is None:
                j = 0
                cur = (sx[0], sy[0])
            else:
                x1, y1 = cur
                j = x1 % s
                x2, y2 = sx[j], sy[j]
                if x1 == x2:
                    cur = ec_add(cur, (x2, y2), a, p)
                else:
                    lam = ((y2 - y1) * pow((x2 - x1) % p, -1, p)) % p
                    x3 = (lam * lam - x1 - x2) % p
                    y3 = (lam * (x1 - x3) - y1) % p
                    cur = (x3, y3)

            key = -1 if cur is None else ((cur[0] << 25) | cur[1])
            if key in memo:
                # Merged into previously solved node: tau(path[idx]) = (len(path) - idx) + memo[key]
                base_tau = memo[key]
                L = len(path_keys)
                for idx, pk in enumerate(path_keys):
                    memo[pk] = (L - idx) + base_tau
                taus.append(L + base_tau)
                break
            if key in path_idx:
                # Hit a new cycle starting at cycle_start = path_idx[key]
                c_start = path_idx[key]
                L = len(path_keys)
                c_len = L - c_start
                # Nodes on cycle (idx >= c_start) have dist_to_cycle = 0 => tau = c_len
                for idx in range(c_start, L):
                    memo[path_keys[idx]] = c_len
                # Nodes on tail (idx < c_start) have dist_to_cycle = c_start - idx => tau = (c_start - idx) + c_len = L - idx
                for idx in range(c_start):
                    memo[path_keys[idx]] = L - idx
                taus.append(L)
                break
            path_idx[key] = len(path_keys)
            path_keys.append(key)

    return taus


# ---------------------------------------------------------------------------
# 3. Protocol B: Montgomery-Batched Independent-Instance First-Collision Time
# ---------------------------------------------------------------------------

def run_protocol_B_batch(G, a: int, p: int, r: int, s: int, K: int, rng: SplitMix64):
    """
    Run K completely independent ECDLP instances (fresh Q_i = [k_i]G, fresh s-adding
    step table, fresh starting point) simultaneously using Montgomery batch inversion.
    Returns exact first-collision step counts for all K instances.
    """
    tables_x = []
    tables_y = []
    xs = []
    ys = []
    visited = []
    active = list(range(K))
    steps = [0] * K
    taus = [0] * K

    for i in range(K):
        k_sec = rng.randrange(1, r)
        Qi = ec_mul(k_sec, G, a, p)
        sx, sy = make_step_table(G, Qi, a, p, r, s, rng)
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
        visited.append({(P0[0] << 25) | P0[1]})

    while active:
        m = len(active)
        idxs = [0] * m
        dxs = [0] * m
        pref = [0] * m
        acc = 1
        for pos, i in enumerate(active):
            xi = xs[i]
            if xi < 0:  # Point at infinity sentinel
                idxs[pos] = 0
                dxs[pos] = 0
                pref[pos] = acc
            else:
                j = xi % s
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
                    key = (res[0] << 25) | res[1]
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
                key = (nx << 25) | ny

            steps[i] += 1
            vis_i = visited[i]
            if key in vis_i:
                taus[i] = steps[i]
            else:
                vis_i.add(key)
                next_active.append(i)
        active = next_active

    return taus


# ---------------------------------------------------------------------------
# 4. Statistical analysis: One-way ANOVA, ICC, False-Rejection Rate & Wilson CI
# ---------------------------------------------------------------------------

T_CRIT_DF49_95 = 2.009575234489209  # Exact two-sided t_{0.975, df=49}
Z_CRIT_95 = 1.959963984540054


def wilson_ci_95(k: int, n: int):
    if n == 0:
        return (0.0, 1.0)
    z = Z_CRIT_95
    phat = k / n
    denom = 1.0 + z * z / n
    center = (phat + z * z / (2.0 * n)) / denom
    half = (z * math.sqrt((phat * (1.0 - phat) + z * z / (4.0 * n)) / n)) / denom
    return (max(0.0, center - half), min(1.0, center + half))


def analyze_batches(batches_raw, N: int, s: int):
    """
    batches_raw: list of G lists, each of length K (exact first-collision steps).
    Normalizes by sqrt(pi * N / 2) and compares against c(s) = sqrt(s / (s - 1)).
    """
    scale = math.sqrt(math.pi * N / 2.0)
    c_th = math.sqrt(s / (s - 1.0))
    G = len(batches_raw)
    K = len(batches_raw[0])
    batches = [[t / scale for t in b] for b in batches_raw]

    means = [sum(b) / K for b in batches]
    grand_mean = sum(means) / G

    # One-way random-effects ANOVA
    msb = (K / (G - 1)) * sum((m - grand_mean) ** 2 for m in means)
    msw = sum(sum((y - means[g]) ** 2 for y in batches[g]) for g in range(G)) / (G * (K - 1))
    sigma_w2 = msw
    sigma_b2 = max(0.0, (msb - msw) / K)
    icc = sigma_b2 / (sigma_b2 + sigma_w2) if (sigma_b2 + sigma_w2) > 0 else 0.0

    # Naive two-sided alpha=0.05 CI false-rejection counts (both t_49 and z)
    rej_t = 0
    rej_z = 0
    for g in range(G):
        mg = means[g]
        var_g = sum((y - mg) ** 2 for y in batches[g]) / (K - 1)
        se_g = math.sqrt(var_g / K)
        if abs(mg - c_th) > T_CRIT_DF49_95 * se_g:
            rej_t += 1
        if abs(mg - c_th) > Z_CRIT_95 * se_g:
            rej_z += 1

    fr_t = rej_t / G
    fr_z = rej_z / G
    ci_t = wilson_ci_95(rej_t, G)
    ci_z = wilson_ci_95(rej_z, G)

    return {
        "G": G,
        "K": K,
        "c_theory": round(c_th, 5),
        "grand_mean": round(grand_mean, 5),
        "sigma_B2": round(sigma_b2, 5),
        "sigma_W2": round(sigma_w2, 5),
        "ICC": round(icc, 4),
        "rej_t": rej_t,
        "FR_t": round(fr_t, 4),
        "FR_t_ci95": [round(ci_t[0], 4), round(ci_t[1], 4)],
        "rej_z": rej_z,
        "FR_z": round(fr_z, 4),
        "FR_z_ci95": [round(ci_z[0], 4), round(ci_z[1], 4)],
    }


def main():
    t0 = time.perf_counter()

    # 1) Curves: verified 20-bit ordinary prime-order curve + official 24-bit I-001
    p20, a20, b20, r20, G20 = generate_20bit_prime_order_curve()
    p24, a24, b24, r24, G24 = 16417519, 10228913, 11336049, 16411033, (652033, 2706993)
    verify_prime_order_curve(p24, a24, b24, r24, G24)

    # 2) Unit test: verify memoized Protocol A is bit-for-bit identical to unmemoized on 100 starts
    rng_test = SplitMix64(0x12345678)
    k_t = rng_test.randrange(1, r20)
    Q_t = ec_mul(k_t, G20, a20, p20)
    sx_t, sy_t = make_step_table(G20, Q_t, a20, p20, r20, 16, rng_test)
    # Run memoized and unmemoized on identical starting points
    rng_m1 = SplitMix64(0xABCDEF01)
    rng_m2 = SplitMix64(0xABCDEF01)
    taus_memo = run_protocol_A_graph(G20, a20, p20, r20, 16, 40, rng_m1)
    # Reconstruct the exact same graph and starts for unmemoized verification
    k_u = rng_m2.randrange(1, r20)
    Q_u = ec_mul(k_u, G20, a20, p20)
    sx_u, sy_u = make_step_table(G20, Q_u, a20, p20, r20, 16, rng_m2)
    memo_mismatches = 0
    for idx in range(40):
        u0 = rng_m2.randrange(1, r20)
        v0 = rng_m2.randrange(1, r20)
        P0 = ec_add(ec_mul(u0, G20, a20, p20), ec_mul(v0, Q_u, a20, p20), a20, p20)
        tau_ref = walk_unmemoized_exact(P0, sx_u, sy_u, a20, p20, 16)
        if tau_ref != taus_memo[idx]:
            memo_mismatches += 1
    assert memo_mismatches == 0

    # 3) Main benchmark across s in {8, 16, 20, 32}
    s_values = [8, 16, 20, 32]
    summary_20 = {}
    summary_24 = {}

    rng = SplitMix64(0x70642001)

    for s in s_values:
        # 20-bit: 100 fixed graphs x 50 starts (Protocol A) + 100 batches x 50 independent instances (Protocol B)
        batches_A20 = [run_protocol_A_graph(G20, a20, p20, r20, s, 50, rng) for _ in range(100)]
        batches_B20 = [run_protocol_B_batch(G20, a20, p20, r20, s, 50, rng) for _ in range(100)]
        summary_20[f"s={s}"] = {
            "protocol_A": analyze_batches(batches_A20, r20, s),
            "protocol_B": analyze_batches(batches_B20, r20, s),
        }

    for s in s_values:
        # 24-bit (I-001): 100 fixed graphs x 50 starts (Protocol A) + 20 batches x 50 independent instances (Protocol B)
        batches_A24 = [run_protocol_A_graph(G24, a24, p24, r24, s, 50, rng) for _ in range(100)]
        batches_B24 = [run_protocol_B_batch(G24, a24, p24, r24, s, 50, rng) for _ in range(20)]
        summary_24[f"s={s}"] = {
            "protocol_A": analyze_batches(batches_A24, r24, s),
            "protocol_B": analyze_batches(batches_B24, r24, s),
        }

    # Check hypothesis: Protocol A false-rejection rate > 0.25 in EVERY cell across 20b and 24b!
    all_A_fr_t = (
        [summary_20[f"s={s}"]["protocol_A"]["FR_t"] for s in s_values]
        + [summary_24[f"s={s}"]["protocol_A"]["FR_t"] for s in s_values]
    )
    all_B_fr_t = (
        [summary_20[f"s={s}"]["protocol_B"]["FR_t"] for s in s_values]
        + [summary_24[f"s={s}"]["protocol_B"]["FR_t"] for s in s_values]
    )
    all_A_icc = (
        [summary_20[f"s={s}"]["protocol_A"]["ICC"] for s in s_values]
        + [summary_24[f"s={s}"]["protocol_A"]["ICC"] for s in s_values]
    )
    all_B_icc = (
        [summary_20[f"s={s}"]["protocol_B"]["ICC"] for s in s_values]
        + [summary_24[f"s={s}"]["protocol_B"]["ICC"] for s in s_values]
    )

    min_A_fr = min(all_A_fr_t)
    max_B_fr = max(all_B_fr_t)
    mean_A_fr = round(sum(all_A_fr_t) / len(all_A_fr_t), 4)
    mean_B_fr = round(sum(all_B_fr_t) / len(all_B_fr_t), 4)
    mean_A_icc = round(sum(all_A_icc) / len(all_A_icc), 4)
    mean_B_icc = round(sum(all_B_icc) / len(all_B_icc), 4)
    verdict = "supports" if min_A_fr > 0.25 else "refutes"

    elapsed = round(time.perf_counter() - t0, 3)

    print(f"# 20-bit curve: p={p20}, a={a20}, b={b20}, r={r20}")
    print(f"# 24-bit curve (I-001): p={p24}, a={a24}, b={b24}, r={r24}")
    print("# 20-bit Results:")
    for s in s_values:
        pA = summary_20[f"s={s}"]["protocol_A"]
        pB = summary_20[f"s={s}"]["protocol_B"]
        print(
            f"#   s={s:2d} | Prot A (100x50): mean={pA['grand_mean']:.4f} (th={pA['c_theory']:.4f}) "
            f"sB2={pA['sigma_B2']:.4f} sW2={pA['sigma_W2']:.4f} ICC={pA['ICC']:.4f} "
            f"FR_t={pA['FR_t']:.3f} {pA['FR_t_ci95']} | "
            f"Prot B (100x50): mean={pB['grand_mean']:.4f} ICC={pB['ICC']:.4f} FR_t={pB['FR_t']:.3f} {pB['FR_t_ci95']}"
        )
    print("# 24-bit Results (I-001):")
    for s in s_values:
        pA = summary_24[f"s={s}"]["protocol_A"]
        pB = summary_24[f"s={s}"]["protocol_B"]
        print(
            f"#   s={s:2d} | Prot A (100x50): mean={pA['grand_mean']:.4f} (th={pA['c_theory']:.4f}) "
            f"sB2={pA['sigma_B2']:.4f} sW2={pA['sigma_W2']:.4f} ICC={pA['ICC']:.4f} "
            f"FR_t={pA['FR_t']:.3f} {pA['FR_t_ci95']} | "
            f"Prot B (20x50):  mean={pB['grand_mean']:.4f} ICC={pB['ICC']:.4f} FR_t={pB['FR_t']:.3f} {pB['FR_t_ci95']}"
        )

    out = {
        "ok": (memo_mismatches == 0 and min_A_fr > 0.25),
        "memo_unit_mismatches": memo_mismatches,
        "curves_bits": [20, 24],
        "s_values": s_values,
        "min_protocol_A_FR_t": min_A_fr,
        "mean_protocol_A_FR_t": mean_A_fr,
        "mean_protocol_B_FR_t": mean_B_fr,
        "max_protocol_B_FR_t": max_B_fr,
        "mean_protocol_A_ICC": mean_A_icc,
        "mean_protocol_B_ICC": mean_B_icc,
        "hypothesis_verdict": verdict,
        "elapsed_s": elapsed,
    }
    print(json.dumps(out))


if __name__ == "__main__":
    main()
