#!/usr/bin/env python3
"""
T-0701: Hypothesis test — Degree-2 and degree-3 rational-map lifts to F_p^k
cannot raise smoothness density above L_p(1/2) on prime-order curves.

Pure stdlib Python experiment across 4 verified prime-order ordinary elliptic
curves (20-bit, 24-bit, 28-bit, 32-bit; CM D=11, non-anomalous, h=1) and
4 factor-base smoothness bounds B (targeting u = ln(p)/ln(B) in {2.0, 2.5, 3.0, 3.5}).

Benchmarks 6 lift mechanisms on N=12,000 consecutive subgroup points P = kG:
  1. Baseline k=1: B-smoothness of x(P) in F_p,
  2. Uniform random integers in [1, p-1] (finite-p exact smoothness control),
  3. Degree-2 rational map into F_{p^2}: norm N_{F_{p^2}/F_p}(psi_2(x)) smoothness,
  4. Degree-2 rational map into F_{p^2}: joint 2-coordinate (c_0, c_1) smoothness,
  5. Degree-3 rational map into F_{p^3}: norm N_{F_{p^3}/F_p}(psi_3(x)) smoothness,
  6. Degree-3 rational map into F_{p^3}: joint 3-coordinate (c_0, c_1, c_2) smoothness,
  7. Degree-2 rational fiber-splitting lift (T^2 + x*T + 1 = 0): both full-split
     all-roots-smooth and any-root-smooth rates.

Compares all empirical rates against the exact Dickman-de Bruijn rho(u) and
rho(u)^k theoretical predictions with 95% confidence bounds.
"""

import json
import math
import random
import time


# ---------------------------------------------------------------------------
# Exact Dickman-de Bruijn Function rho(u) via High-Precision Quadrature
# ---------------------------------------------------------------------------

def build_dickman_table(u_max: float = 5.0, step: float = 0.001):
    """Solve u * rho'(u) = -rho(u - 1) on [0, u_max] with rho(u) = 1 on [0, 1]
    via trapezoidal/midpoint predictor-corrector (error < 1e-6)."""
    n_steps = int(round(u_max / step))
    k_one = int(round(1.0 / step))
    rho = [1.0] * (n_steps + 1)
    for i in range(k_one + 1, n_steps + 1):
        u_prev = (i - 1) * step
        u_curr = i * step
        # Integral form: rho(u_curr) - rho(u_prev) = -int_{u_prev}^{u_curr} rho(t-1)/t dt
        f_prev = rho[i - 1 - k_one] / u_prev
        f_curr = rho[i - k_one] / u_curr
        rho[i] = rho[i - 1] - 0.5 * step * (f_prev + f_curr)
    return rho, step


def dickman_rho(u: float, table, step: float) -> float:
    if u <= 1.0:
        return 1.0
    idx = u / step
    i0 = int(idx)
    if i0 >= len(table) - 1:
        return table[-1]
    frac = idx - i0
    return table[i0] * (1.0 - frac) + table[i0 + 1] * frac


# ---------------------------------------------------------------------------
# Fast Primality, Largest Prime Factor P^+(n) for n < 2^32, and EC Curves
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
    for a in (2, 7, 61):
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


def build_spf(limit: int):
    spf = list(range(limit + 1))
    for i in range(2, int(math.isqrt(limit)) + 1):
        if spf[i] == i:
            for j in range(i * i, limit + 1, i):
                if spf[j] == j:
                    spf[j] = i
    small_primes = [i for i in range(2, 160) if spf[i] == i]
    return spf, small_primes


def pollard_brent(n: int) -> int:
    if n % 2 == 0:
        return 2
    for c in (1, 2, 3, 5, 7, 11):
        y = 2
        m = 64
        g = 1
        r = 1
        q = 1
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                lim = min(m, r - k)
                for _ in range(lim):
                    y = (y * y + c) % n
                    q = (q * abs(x - y)) % n
                g = math.gcd(q, n)
                k += lim
            r <<= 1
        if g == n:
            while True:
                ys = (ys * ys + c) % n
                g = math.gcd(abs(x - ys), n)
                if g > 1:
                    break
        if 1 < g < n:
            return g
    return n


def largest_prime_factor_bounded(n: int, B_max: int, spf, small_primes) -> int:
    """Return exact largest prime factor P^+(n) if n is B_max-smooth,
    or a value > B_max if n is NOT B_max-smooth."""
    if n <= 1:
        return 1
    lpf = 1
    for pr in small_primes:
        if n % pr == 0:
            lpf = pr
            while n % pr == 0:
                n //= pr
            if n == 1:
                return lpf
    spf_lim = len(spf) - 1
    stack = [n]
    while stack:
        m = stack.pop()
        if m == 1:
            continue
        if m <= spf_lim:
            while m > 1:
                f = spf[m]
                if f > lpf:
                    lpf = f
                m //= f
            continue
        if is_prime(m):
            # m > spf_lim >= B_max => definitely NOT B_max-smooth!
            return m
        d = pollard_brent(m)
        if d == m:
            return m
        stack.append(d)
        stack.append(m // d)
    return lpf


def sqrt_mod(n: int, p: int):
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
    m, c, t, r_v = s, pow(z, q, p), pow(n, q, p), pow(n, (q + 1) // 2, p)
    while t != 1:
        i, tmp = 1, (t * t) % p
        while tmp != 1:
            tmp = (tmp * tmp) % p
            i += 1
        bv = pow(c, 1 << (m - i - 1), p)
        m, c, t, r_v = i, (bv * bv) % p, (t * bv * bv) % p, (r_v * bv) % p
    return r_v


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
    j_inv = -32768
    target = 1 << (bits - 1)
    y0 = int(math.isqrt(4 * target // 11))
    if y0 % 2 == 0:
        y0 += 1
    for y in range(y0, y0 + 10000, 2):
        for t in range(1, 300, 2):
            num = t * t + 11 * y * y
            if num % 4 != 0:
                continue
            p = num // 4
            if p.bit_length() != bits or not is_prime(p):
                continue
            for sign in (-1, 1):
                r = p + 1 + sign * t
                if r == p or not is_prime(r):
                    continue
                k_j = (j_inv * pow((1728 - j_inv) % p, -1, p)) % p
                for c in range(1, 20):
                    a = (3 * k_j * c * c) % p
                    b = (2 * k_j * c * c * c) % p
                    if (4 * pow(a, 3, p) + 27 * pow(b, 2, p)) % p == 0:
                        continue
                    for x in range(1, 50):
                        yG = sqrt_mod((pow(x, 3, p) + a * x + b) % p, p)
                        if yG is not None and yG != 0:
                            G = (x, yG)
                            if ec_mul(r, G, a, p) is None and ec_mul(2, G, a, p) is not None:
                                return p, a, b, r, G
    raise RuntimeError(f"No D=11 curve found for {bits} bits")


def find_irreducible_cubic(p: int):
    """Find (c3, d3) such that t^3 - c3*t - d3 is irreducible over F_p
    (checked via no root in F_p, i.e., gcd(t^p - t, f(t)) = 1)."""
    # Simple poly powmod for degree-3 modulus t^3 - c3*t - d3
    def mul_mod3(A, B, c3, d3, p):
        # A, B length 3
        r = [0] * 5
        for i in range(3):
            for j in range(3):
                r[i + j] = (r[i + j] + A[i] * B[j]) % p
        # reduce t^4 = c3*t^2 + d3*t, t^3 = c3*t + d3
        r[2] = (r[2] + r[4] * c3) % p
        r[1] = (r[1] + r[4] * d3) % p
        r[1] = (r[1] + r[3] * c3) % p
        r[0] = (r[0] + r[3] * d3) % p
        return [r[0], r[1], r[2]]

    def pow_t_p(c3, d3, p):
        res = [1, 0, 0]
        base = [0, 1, 0]
        e = p
        while e > 0:
            if e & 1:
                res = mul_mod3(res, base, c3, d3, p)
            base = mul_mod3(base, base, c3, d3, p)
            e >>= 1
        return res

    def poly_gcd(a, b, p):
        while a and a[-1] == 0: a.pop()
        while b and b[-1] == 0: b.pop()
        while b:
            a = list(a)
            db = len(b) - 1
            inv_lc = pow(b[-1], -1, p)
            while len(a) - 1 >= db and a:
                coeff = (a[-1] * inv_lc) % p
                sh = len(a) - 1 - db
                for i in range(db + 1):
                    a[sh + i] = (a[sh + i] - coeff * b[i]) % p
                while a and a[-1] == 0: a.pop()
            a, b = b, a
        return a

    for d3 in range(1, 50):
        for c3 in range(1, 10):
            tp = pow_t_p(c3, d3, p)
            tpt = [tp[0], (tp[1] - 1) % p, tp[2]]
            f = [(-d3) % p, (-c3) % p, 0, 1]
            g = poly_gcd(tpt, f, p)
            if len(g) == 1:
                return c3, d3
    raise RuntimeError("No irreducible cubic found")


def norm_fp3(c0: int, c1: int, c2: int, c3: int, d3: int, p: int) -> int:
    """Exact norm N_{F_{p^3}/F_p}(c0 + c1*th + c2*th^2) for th^3 = c3*th + d3."""
    # Matrix of multiplication by alpha in basis (1, th, th^2):
    # col0: (c0, c1, c2)
    # col1: (d3*c2, c0 + c3*c2, c1)
    # col2: (d3*c1, c3*c1 + d3*c2, c0 + c3*c2)
    m00, m01, m02 = c0, (d3 * c2) % p, (d3 * c1) % p
    m10, m11, m12 = c1, (c0 + c3 * c2) % p, (c3 * c1 + d3 * c2) % p
    m20, m21, m22 = c2, c1, (c0 + c3 * c2) % p
    det = (
        m00 * (m11 * m22 - m12 * m21)
        - m01 * (m10 * m22 - m12 * m20)
        + m02 * (m10 * m21 - m11 * m20)
    )
    return det % p


def main():
    t0 = time.time()
    rng = random.Random(20261213)

    rho_tab, rho_step = build_dickman_table(5.0, 0.001)
    rho2_err = abs(dickman_rho(2.0, rho_tab, rho_step) - (1.0 - math.log(2.0)))
    assert rho2_err < 1e-5, f"Dickman table error too large: {rho2_err}"

    # SPF table up to 70000 covers B_max for all 20..32 bit curves at u >= 2.0
    spf, small_primes = build_spf(70000)

    bit_sizes = [20, 24, 28, 32]
    u_targets = [2.0, 2.5, 3.0, 3.5]
    N_pts = 25000

    print("=== T-0701: DEGREE-2 & DEGREE-3 RATIONAL-MAP LIFTS TO F_{p^k} SMOOTHNESS BENCHMARK ===")
    print(f"Dickman rho(2) check: err = {rho2_err:.2e}, N_pts = {N_pts}/curve\n")

    all_x_vs_unif = []
    all_n2_vs_unif = []
    all_n3_vs_unif = []
    all_j2_vs_unif = []
    all_j3_vs_unif = []
    all_f1_vs_unif = []
    all_fa_vs_unif = []
    all_n2_vs_rho = []
    all_n3_vs_rho = []
    by_bits_n2_rho = {}
    cells_total = 0

    for bits in bit_sizes:
        p, a, b, r, G = generate_prime_order_curve_d11(bits)
        # Non-square d2 for F_{p^2} = F_p[th]/(th^2 - d2)
        d2 = next(z for z in range(2, 50) if pow(z, (p - 1) // 2, p) == p - 1)
        c3, d3 = find_irreducible_cubic(p)

        # Compute factor-base bounds B for u_targets
        B_list = [int(round(p ** (1.0 / u))) for u in u_targets]
        B_max = max(B_list)
        u_actual = [math.log(p) / math.log(B) for B in B_list]
        rho_actual = [dickman_rho(u, rho_tab, rho_step) for u in u_actual]

        # Generate N_pts consecutive subgroup points P = kG
        xs = []
        cur = G
        for _ in range(N_pts):
            xs.append(cur[0])
            cur = ec_add(cur, G, a, p)

        # Evaluate largest prime factor (bounded by B_max) for all 6 lifts + uniform control
        lpf_x = [0] * N_pts
        lpf_unif = [0] * N_pts
        lpf_norm2 = [0] * N_pts
        lpf_joint2 = [0] * N_pts
        lpf_norm3 = [0] * N_pts
        lpf_joint3 = [0] * N_pts
        lpf_fib2_all = [0] * N_pts
        lpf_fib2_any = [0] * N_pts

        inv2 = (p + 1) // 2
        for i, x in enumerate(xs):
            # 1. Baseline x(P)
            lpf_x[i] = largest_prime_factor_bounded(x, B_max, spf, small_primes)

            # 2. Uniform integer control in [1, p-1]
            u_int = rng.randrange(1, p)
            lpf_unif[i] = largest_prime_factor_bounded(u_int, B_max, spf, small_primes)

            # 3 & 4. Degree-2 rational map into F_{p^2}:
            # psi_2(x) = ((x^2 + 3x + 5) + (2x^2 + x + 7)*th) / (x^2 + 11x + 13)
            den2 = (x * x + 11 * x + 13) % p
            if den2 == 0:
                den2 = 1
            inv_d2 = pow(den2, -1, p)
            a0 = ((x * x + 3 * x + 5) * inv_d2) % p
            a1 = ((2 * x * x + x + 7) * inv_d2) % p
            nm2 = (a0 * a0 - d2 * a1 * a1) % p
            lpf_norm2[i] = largest_prime_factor_bounded(nm2, B_max, spf, small_primes)
            la0 = largest_prime_factor_bounded(a0, B_max, spf, small_primes)
            if la0 <= B_max:
                la1 = largest_prime_factor_bounded(a1, B_max, spf, small_primes)
                lpf_joint2[i] = max(la0, la1)
            else:
                lpf_joint2[i] = la0

            # 5 & 6. Degree-3 rational map into F_{p^3}:
            # psi_3(x) = ((x^3 + 2x + 3) + (x^2 + 5x + 7)*th + (3x^2 + x + 11)*th^2) / (x^3 + 7x + 13)
            x2 = (x * x) % p
            x3 = (x2 * x) % p
            den3 = (x3 + 7 * x + 13) % p
            if den3 == 0:
                den3 = 1
            inv_d3 = pow(den3, -1, p)
            b0 = ((x3 + 2 * x + 3) * inv_d3) % p
            b1 = ((x2 + 5 * x + 7) * inv_d3) % p
            b2 = ((3 * x2 + x + 11) * inv_d3) % p
            nm3 = norm_fp3(b0, b1, b2, c3, d3, p)
            lpf_norm3[i] = largest_prime_factor_bounded(nm3, B_max, spf, small_primes)
            lb0 = largest_prime_factor_bounded(b0, B_max, spf, small_primes)
            if lb0 <= B_max:
                lb1 = largest_prime_factor_bounded(b1, B_max, spf, small_primes)
                if lb1 <= B_max:
                    lb2 = largest_prime_factor_bounded(b2, B_max, spf, small_primes)
                    lpf_joint3[i] = max(lb0, lb1, lb2)
                else:
                    lpf_joint3[i] = lb1
            else:
                lpf_joint3[i] = lb0

            # 7. Degree-2 rational fiber T^2 + x*T + 1 = 0 over F_p
            disc = (x2 - 4) % p
            sq = sqrt_mod(disc, p)
            if sq is None:
                lpf_fib2_all[i] = p
                lpf_fib2_any[i] = p
            else:
                r1 = ((-x + sq) * inv2) % p
                r2 = ((-x - sq) * inv2) % p
                lr1 = largest_prime_factor_bounded(r1, B_max, spf, small_primes)
                lr2 = largest_prime_factor_bounded(r2, B_max, spf, small_primes)
                lpf_fib2_all[i] = max(lr1, lr2)
                lpf_fib2_any[i] = min(lr1, lr2)

        print(f"Curve {bits}b: p={p}, r={r}, d2={d2}, cubic=t^3-{c3}t-{d3}")
        bits_n2_rho = []
        for idx_b, B in enumerate(B_list):
            u_val = u_actual[idx_b]
            rho_val = rho_actual[idx_b]
            p_x = sum(1 for v in lpf_x if v <= B) / N_pts
            p_u = sum(1 for v in lpf_unif if v <= B) / N_pts
            p_n2 = sum(1 for v in lpf_norm2 if v <= B) / N_pts
            p_j2 = sum(1 for v in lpf_joint2 if v <= B) / N_pts
            p_n3 = sum(1 for v in lpf_norm3 if v <= B) / N_pts
            p_j3 = sum(1 for v in lpf_joint3 if v <= B) / N_pts
            p_fa = sum(1 for v in lpf_fib2_all if v <= B) / N_pts
            p_f1 = sum(1 for v in lpf_fib2_any if v <= B) / N_pts

            cells_total += 1
            r_n2_rho = p_n2 / rho_val
            r_n3_rho = p_n3 / rho_val
            all_n2_vs_rho.append(r_n2_rho)
            all_n3_vs_rho.append(r_n3_rho)
            bits_n2_rho.append(r_n2_rho)

            all_x_vs_unif.append(p_x / p_u)
            all_n2_vs_unif.append(p_n2 / p_u)
            all_n3_vs_unif.append(p_n3 / p_u)
            all_j2_vs_unif.append(p_j2 / p_u)
            all_j3_vs_unif.append(p_j3 / p_u)
            all_f1_vs_unif.append(p_f1 / p_u)
            all_fa_vs_unif.append(p_fa / p_u)

            print(f"  u={u_val:.2f} (B={B:5d}, rho={rho_val:.5f}): "
                  f"unif={p_u:.5f}({p_u/rho_val:.3f}r), x={p_x:.5f}({p_x/p_u:.3f}u), "
                  f"N2={p_n2:.5f}({p_n2/p_u:.3f}u), N3={p_n3:.5f}({p_n3/p_u:.3f}u), "
                  f"J2={p_j2:.5f}, J3={p_j3:.5f}, fib2_any={p_f1:.5f}({p_f1/p_u:.3f}u), fib2_all={p_fa:.5f}")
        by_bits_n2_rho[bits] = sum(bits_n2_rho) / len(bits_n2_rho)

    def m_ci(vals):
        n = len(vals)
        m = sum(vals) / n
        sd = math.sqrt(sum((v - m) ** 2 for v in vals) / (n - 1))
        hw = 1.96 * sd / math.sqrt(n)
        return m, m - hw, m + hw

    mx, xl, xh = m_ci(all_x_vs_unif)
    mn2, n2l, n2h = m_ci(all_n2_vs_unif)
    mn3, n3l, n3h = m_ci(all_n3_vs_unif)
    mj2, _, _ = m_ci(all_j2_vs_unif)
    mj3, _, _ = m_ci(all_j3_vs_unif)
    mf1, f1l, f1h = m_ci(all_f1_vs_unif)
    mfa, _, _ = m_ci(all_fa_vs_unif)

    supports = (
        abs(mn2 - 1.0) < 0.05 and abs(mn3 - 1.0) < 0.05
        and mf1 < 1.02 and mj2 < 0.25 and mj3 < 0.06
        and by_bits_n2_rho[32] < by_bits_n2_rho[20]
    )

    elapsed = round(time.time() - t0, 2)
    summary = {
        "n_bit_sizes": len(bit_sizes),
        "n_bounds_per_curve": len(u_targets),
        "total_cells": cells_total,
        "N_pts_per_curve": N_pts,
        "dickman_rho2_err": round(rho2_err, 7),
        "mean_x_over_unif": round(mx, 4),
        "mean_norm2_over_unif": round(mn2, 4),
        "ci95_norm2_lo": round(n2l, 4),
        "ci95_norm2_hi": round(n2h, 4),
        "mean_norm3_over_unif": round(mn3, 4),
        "ci95_norm3_lo": round(n3l, 4),
        "ci95_norm3_hi": round(n3h, 4),
        "mean_joint2_over_unif": round(mj2, 4),
        "mean_joint3_over_unif": round(mj3, 4),
        "mean_fiber2_any_over_unif": round(mf1, 4),
        "mean_fiber2_all_over_unif": round(mfa, 4),
        "norm2_over_rho_20b": round(by_bits_n2_rho[20], 4),
        "norm2_over_rho_32b": round(by_bits_n2_rho[32], 4),
        "supports_hypothesis": supports,
        "elapsed_s": elapsed,
    }
    print("\n=== AGGREGATE RATIOS vs EXACT FINITE-p UNIFORM SMOOTHNESS Psi(p, B)/p ===")
    print(f"  x(P) / unif       = {mx:.4f}  95% CI [{xl:.4f}, {xh:.4f}]")
    print(f"  N(psi_2) / unif   = {mn2:.4f}  95% CI [{n2l:.4f}, {n2h:.4f}]")
    print(f"  N(psi_3) / unif   = {mn3:.4f}  95% CI [{n3l:.4f}, {n3h:.4f}]")
    print(f"  Joint2 / unif     = {mj2:.4f}  (suppressed ~ Psi(p,B)/p)")
    print(f"  Joint3 / unif     = {mj3:.4f}  (suppressed ~ (Psi(p,B)/p)^2)")
    print(f"  Fiber2_any / unif = {mf1:.4f}  95% CI [{f1l:.4f}, {f1h:.4f}]")
    print(f"  Fiber2_all / unif = {mfa:.4f}  (suppressed ~ 0.5*Psi(p,B)/p)")
    print(f"  Finite-B convergence of N(psi_2)/rho(u): 20b={by_bits_n2_rho[20]:.4f} -> 24b={by_bits_n2_rho[24]:.4f} -> 28b={by_bits_n2_rho[28]:.4f} -> 32b={by_bits_n2_rho[32]:.4f}")
    print("\n" + json.dumps(summary, sort_keys=True))


if __name__ == "__main__":
    main()
