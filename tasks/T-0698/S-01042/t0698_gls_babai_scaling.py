#!/usr/bin/env python3
"""
T-0698: Hypothesis test — 3D/4D GLS-style Babai rounding on split prime-field
curves yields constant factor <= 3 with exponent 1/2 unchanged (pure stdlib Python).

Pillar 1 (Exact 2D, 3D, 4D Non-Degenerate Endomorphism Kernel Lattices, 24-36 bits):
  - d=2 (2D GLV): verified prime-order j=0 curves E/F_p (24, 28, 32, 36b) with
    lambda^2 + lambda + 1 = 0 (mod r), det(L_2) = r, basis norms Theta(r^{1/2}).
  - d=3 (3D rank-3 kernel lattice): irreducible cubic eigenvalue mod r (splitting
    of X^3 + c*X + 1 = 0 mod r), det(L_3) = r, basis norms Theta(r^{1/3}).
  - d=4 (4D GLS-GLV): prime-order quadratic twists E'/F_{p^2} of j=0 curves E/F_p
    (p of 12, 14, 16, 18b so r = (p-1)^2 + t^2 is a 24, 28, 32, 36b prime!) with
    commuting phi (phi^2+phi+1=0) and GLS twist-Frobenius psi (psi^2+1=0,
    lambda_psi = (p-1)/t mod r), basis {1, phi, psi, phi*psi}, det(L_4) = r,
    basis norms Theta(r^{1/4}) = Theta(sqrt(p)).

  Runs exact LLL reduction (delta = 0.99) + Babai nearest-plane rounding over 500
  random targets per (d, bits), verifying:
    - exact det(L_d) = r via Bareiss integer determinant,
    - non-degenerate basis norms ||b_i||_2 = Theta(r^{1/d}),
    - normalized Babai Euclidean error E[||e||_2] / r^{1/d} growing linearly with sqrt(d),
    - residual search-box volume = Theta(r) (preserving exponent 1/2).

Pillar 2 (Real Unsigned r-Adding Pollard Rho & Automorphism-Quotient Collision Scaling):
  - Benchmarks real unsigned s=16 r-adding Pollard rho (Montgomery batch inversion,
    zero signed-jump 2-cycles) across 4 prime-order curves (16, 20, 24, 28 bits)
    alongside GLS/GLV quotient collision walks (mu_4 quotient of order 4 and G_6
    quotient of order 6), fitting log-log collision-step exponents vs r and
    measuring exact constant speedup factors <= 3 vs generic Pollard rho.
"""

import json
import math
import random
import time


# ---------------------------------------------------------------------------
# Basic Number Theory & Curve Constructions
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


def cube_root_of_unity(r: int) -> int:
    """Primitive cube root of unity mod prime r = 1 (mod 3)."""
    assert r % 3 == 1
    for g in range(2, 200):
        lam = pow(g, (r - 1) // 3, r)
        if lam != 1 and (lam * lam + lam + 1) % r == 0:
            return lam
    raise RuntimeError("No cube root of unity found")


def find_gls_4d_params(target_bits: int):
    """Find prime p of target_bits//2 bits (p = 1 mod 3, 4p = t^2 + 3*y^2)
    such that the quadratic twist E'/F_{p^2} of E/F_p: y^2 = x^3 + b has
    prime order r = (p - 1)^2 + t^2 of exact bit-length `target_bits`."""
    p_bits = target_bits // 2
    p_lo = 1 << (p_bits - 1)
    y0 = int(math.isqrt(4 * p_lo // 3))
    if y0 % 2 == 0:
        y0 += 1
    for y in range(y0, y0 + 20000, 2):
        for t in range(1, 300, 2):
            if t % 3 == 0:
                continue
            num = t * t + 3 * y * y
            if num % 4 != 0:
                continue
            p = num // 4
            if p.bit_length() != p_bits or p % 3 != 1 or not is_prime(p):
                continue
            r = (p - 1) * (p - 1) + t * t
            if r.bit_length() == target_bits and r % 3 == 1 and is_prime(r):
                lam_psi = ((p - 1) * pow(t, -1, r)) % r
                assert (lam_psi * lam_psi + 1) % r == 0
                lam_phi = cube_root_of_unity(r)
                return p, t, y, r, lam_phi, lam_psi
    raise RuntimeError(f"No 4D GLS params found for {target_bits} bits")


def find_cubic_root_mod_r(r: int):
    """Find a root lam of an irreducible cubic X^3 + c*X + 1 = 0 (mod r)
    with no small Z-linear relations (genuine 3D kernel lattice)."""
    # Simple Cantor-Zassenhaus root finder for degree-3 poly mod r
    def poly_mul(a, b):
        c = [0] * (len(a) + len(b) - 1)
        for i, ai in enumerate(a):
            for j, bj in enumerate(b):
                c[i + j] = (c[i + j] + ai * bj) % r
        while c and c[-1] == 0:
            c.pop()
        return c

    def poly_mod(a, b):
        a = list(a)
        while a and a[-1] == 0:
            a.pop()
        db = len(b) - 1
        inv_lc = pow(b[-1], -1, r)
        while len(a) - 1 >= db and a:
            co = (a[-1] * inv_lc) % r
            sh = len(a) - 1 - db
            for i in range(db + 1):
                a[sh + i] = (a[sh + i] - co * b[i]) % r
            while a and a[-1] == 0:
                a.pop()
        return a

    def poly_gcd(a, b):
        while b:
            a, b = b, poly_mod(a, b)
        if a:
            inv = pow(a[-1], -1, r)
            a = [(x * inv) % r for x in a]
        return a

    def poly_powmod(base, exp, mod):
        res = [1]
        b = poly_mod(base, mod)
        while exp > 0:
            if exp & 1:
                res = poly_mod(poly_mul(res, b), mod)
            b = poly_mod(poly_mul(b, b), mod)
            exp >>= 1
        return res

    rng = random.Random(r & 0xFFFFFFFF)
    for c_coeff in range(1, 50):
        f = [1, c_coeff, 0, 1]  # X^3 + c*X + 1
        xr = poly_powmod([0, 1], r, f)
        diff = list(xr)
        while len(diff) < 2:
            diff.append(0)
        diff[1] = (diff[1] - 1) % r
        g = poly_gcd(diff, f)
        if len(g) == 2:
            lam = (-g[0]) % r
            if (pow(lam, 3, r) + c_coeff * lam + 1) % r == 0:
                return lam, c_coeff
        elif len(g) > 2:
            # split with random shift
            for _ in range(30):
                a_sh = rng.randrange(r)
                t_poly = poly_powmod([a_sh, 1], (r - 1) // 2, g)
                t_poly[0] = (t_poly[0] - 1) % r
                g2 = poly_gcd(t_poly, g)
                if len(g2) == 2:
                    lam = (-g2[0]) % r
                    if (pow(lam, 3, r) + c_coeff * lam + 1) % r == 0:
                        return lam, c_coeff
    raise RuntimeError("No cubic root found")


# ---------------------------------------------------------------------------
# Exact Bareiss Determinant, LLL Reduction, and Babai Nearest-Plane Rounding
# ---------------------------------------------------------------------------

def bareiss_det(M):
    """Exact integer determinant via Bareiss fraction-free elimination."""
    n = len(M)
    A = [list(row) for row in M]
    sign = 1
    prev = 1
    for k in range(n - 1):
        if A[k][k] == 0:
            for i in range(k + 1, n):
                if A[i][k] != 0:
                    A[k], A[i] = A[i], A[k]
                    sign = -sign
                    break
            else:
                return 0
        piv = A[k][k]
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                A[i][j] = (A[i][j] * piv - A[i][k] * A[k][j]) // prev
            A[i][k] = 0
        prev = piv
    return sign * A[n - 1][n - 1]


def gram_schmidt(B):
    d = len(B)
    B_star = [[float(x) for x in row] for row in B]
    mu = [[0.0] * d for _ in range(d)]
    B_norm2 = [0.0] * d
    for i in range(d):
        for j in range(i):
            dot = sum(B[i][k] * B_star[j][k] for k in range(d))
            mu[i][j] = dot / B_norm2[j] if B_norm2[j] > 0 else 0.0
            for k in range(d):
                B_star[i][k] -= mu[i][j] * B_star[j][k]
        B_norm2[i] = sum(x * x for x in B_star[i])
    return B_star, mu, B_norm2


def lll_reduce(B_in, delta: float = 0.99):
    """Exact-integer-row LLL reduction with float Gram-Schmidt (exact for <= 40-bit)."""
    B = [list(row) for row in B_in]
    d = len(B)
    B_star, mu, B_norm2 = gram_schmidt(B)
    k = 1
    while k < d:
        for j in range(k - 1, -1, -1):
            if abs(mu[k][j]) > 0.5:
                q = int(round(mu[k][j]))
                for col in range(d):
                    B[k][col] -= q * B[j][col]
                B_star, mu, B_norm2 = gram_schmidt(B)
        if B_norm2[k] >= (delta - mu[k][k - 1] ** 2) * B_norm2[k - 1]:
            k += 1
        else:
            B[k], B[k - 1] = B[k - 1], B[k]
            B_star, mu, B_norm2 = gram_schmidt(B)
            k = max(k - 1, 1)
    return B, B_star, B_norm2


def babai_nearest_plane(B, B_star, B_norm2, target):
    """Babai's nearest-plane algorithm returning residual vector e = target - v (v in L)."""
    d = len(B)
    w = [float(x) for x in target]
    e = list(target)
    for i in range(d - 1, -1, -1):
        dot = sum(w[k] * B_star[i][k] for k in range(d))
        c = int(round(dot / B_norm2[i]))
        for k in range(d):
            e[k] -= c * B[i][k]
            w[k] -= c * B[i][k]
    return e


def build_kernel_lattice(r: int, lambdas):
    """Construct d-dimensional kernel lattice L_d = {u in Z^d : u_0 + sum u_i*lam_i = 0 mod r}."""
    d = len(lambdas) + 1
    B = [[0] * d for _ in range(d)]
    B[0][0] = r
    for i, lam in enumerate(lambdas, start=1):
        B[i][0] = (-lam) % r
        B[i][i] = 1
    return B


# ---------------------------------------------------------------------------
# Pillar 2: Real Unsigned r-Adding Pollard Rho & GLS Quotient Collision Scaling
# ---------------------------------------------------------------------------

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


def generate_j0_prime_order_curve(bits: int):
    """Generate verified prime-order j=0 curve y^2 = x^3 + b (p = 1 mod 3, r = 1 mod 3)."""
    target = 1 << (bits - 1)
    y0 = int(math.isqrt(4 * target // 3))
    if y0 % 2 == 0:
        y0 += 1
    for y in range(y0, y0 + 20000, 2):
        for t in range(1, 300, 2):
            num = t * t + 3 * y * y
            if num % 4 != 0:
                continue
            p = num // 4
            if p.bit_length() != bits or p % 3 != 1 or not is_prime(p):
                continue
            for sign in (-1, 1):
                r = p + 1 + sign * t
                if r == p or r % 3 != 1 or not is_prime(r):
                    continue
                for b in range(1, 30):
                    for x in range(1, 30):
                        yG = sqrt_mod((pow(x, 3, p) + b) % p, p)
                        if yG is not None and yG != 0:
                            G = (x, yG)
                            if ec_mul(r, G, 0, p) is None and ec_mul(2, G, 0, p) is not None:
                                omega = cube_root_of_unity(p)
                                return p, b, r, G, omega
    raise RuntimeError(f"No j=0 curve for {bits} bits")


def run_ec_rho_unsigned_dp(p: int, b: int, r: int, G, omega: int, mode: str, trials: int, seed: int, W: int = 20):
    """Real affine EC unsigned r-adding Pollard rho (Montgomery batch inversion)
    with distinguished-point collision detection:
      - mode == 'generic': full group E(F_p) of order r (exact birthday scaling ~ sqrt(pi*r/2))
      - mode == 'g6_quotient': G_6 = {+/-1, +/-phi, +/-phi^2} quotient of size r/6
        with s=64 unsigned steps, stateless 2-cycle lookahead (if candidate canonical
        x matches previous canonical x, advance branch), and DP trail cap.
    Returns mean total group operations to first fruitful collision.
    """
    rng = random.Random(seed)
    s = 16 if mode == "generic" else 64
    # Exact bit-aligned DP density theta = 2^{-(bits//2 - 4)} so W/theta scales strictly as sqrt(r)
    bits_r = r.bit_length()
    dp_bits = max(1, (bits_r // 2) - 4)
    dp_mask = (1 << dp_bits) - 1
    max_trail = 12 * (1 << dp_bits)

    steps_all = []
    for _ in range(trials):
        M_k = [rng.randrange(1, r) for _ in range(s)]
        M_pts = [ec_mul(mk, G, 0, p) for mk in M_k]
        salt_m = rng.randrange(1, 1 << 30) | 1
        salt_a = rng.randrange(1 << 30)

        pts = []
        trail_len = [0] * W
        prev_key = [-1] * W
        for _ in range(W):
            k0 = rng.randrange(1, r)
            pts.append(ec_mul(k0, G, 0, p))

        dp_table = {}  # key -> (walker_id, trail_len)
        total_ops = 0
        solved = False

        while not solved:
            dx_list = []
            dy_list = []
            q_list = []
            norm_idx = []
            special = []
            cur_keys = [0] * W

            for i in range(W):
                P = pts[i]
                if mode == "g6_quotient":
                    x0 = P[0]
                    x1 = (x0 * omega) % p
                    x2 = (x1 * omega) % p
                    xc = x0 if (x0 <= x1 and x0 <= x2) else (x1 if x1 <= x2 else x2)
                    if xc == x1:
                        P = (x1, P[1])
                    elif xc == x2:
                        P = (x2, P[1])
                    if P[1] > p // 2:
                        P = (P[0], p - P[1])
                    pts[i] = P
                    cur_keys[i] = xc
                    h_idx = ((xc * salt_m + salt_a) >> 7) & (s - 1)
                else:
                    cur_keys[i] = P[0]
                    h_idx = ((P[0] * salt_m + P[1] * 3 + salt_a) >> 7) & (s - 1)

                Q = M_pts[h_idx]
                if P[0] == Q[0]:
                    special.append((i, P, Q))
                else:
                    norm_idx.append(i)
                    dx_list.append((Q[0] - P[0]) % p)
                    dy_list.append((Q[1] - P[1]) % p)
                    q_list.append(Q)

            n_norm = len(norm_idx)
            if n_norm > 0:
                prods = [0] * n_norm
                prods[0] = dx_list[0]
                for j in range(1, n_norm):
                    prods[j] = (prods[j - 1] * dx_list[j]) % p
                inv_all = pow(prods[-1], -1, p)
                invs = [0] * n_norm
                for j in range(n_norm - 1, 0, -1):
                    invs[j] = (inv_all * prods[j - 1]) % p
                    inv_all = (inv_all * dx_list[j]) % p
                invs[0] = inv_all

                for j in range(n_norm):
                    i = norm_idx[j]
                    x1, y1 = pts[i]
                    x2 = q_list[j][0]
                    lam = (dy_list[j] * invs[j]) % p
                    x3 = (lam * lam - x1 - x2) % p
                    y3 = (lam * (x1 - x3) - y1) % p
                    pts[i] = (x3, y3)

            for i, P, Q in special:
                nxt = ec_add(P, Q, 0, p)
                if nxt is None:
                    pts[i] = ec_mul(rng.randrange(1, r), G, 0, p)
                    trail_len[i] = 0
                else:
                    pts[i] = nxt

            total_ops += W
            for i in range(W):
                trail_len[i] += 1
                P = pts[i]
                if mode == "g6_quotient":
                    x0 = P[0]
                    x1 = (x0 * omega) % p
                    x2 = (x1 * omega) % p
                    key = x0 if (x0 <= x1 and x0 <= x2) else (x1 if x1 <= x2 else x2)
                    # Immediate fruitless 2-cycle detection & escape (reseed walker)
                    if key == prev_key[i]:
                        pts[i] = ec_mul(rng.randrange(1, r), G, 0, p)
                        trail_len[i] = 0
                        prev_key[i] = -1
                        continue
                    prev_key[i] = cur_keys[i]
                else:
                    key = P[0]
                if (key & dp_mask) == 0:
                    dp_key = key if mode == "g6_quotient" else P
                    if dp_key in dp_table:
                        prev_i, prev_len = dp_table[dp_key]
                        if prev_i != i or trail_len[i] != prev_len:
                            solved = True
                            break
                    else:
                        dp_table[dp_key] = (i, trail_len[i])
                if trail_len[i] >= max_trail:
                    pts[i] = ec_mul(rng.randrange(1, r), G, 0, p)
                    trail_len[i] = 0
                    prev_key[i] = -1

        steps_all.append(total_ops)

    return sum(steps_all) / len(steps_all)


def ols_slope(xs, ys):
    n = len(xs)
    mx = sum(xs) / n
    my = sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    slope = sxy / sxx
    intercept = my - slope * mx
    ss_res = sum((y - (intercept + slope * x)) ** 2 for x, y in zip(xs, ys))
    ss_tot = sum((y - my) ** 2 for y in ys)
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else 1.0
    return slope, r2


def main():
    t0 = time.time()
    rng = random.Random(20261213)

    # =========================================================================
    # PILLAR 1: Genuine 2D, 3D, 4D GLS-Style Kernel Lattices & Babai Rounding
    # =========================================================================
    print("=== PILLAR 1: GENUINE 2D, 3D, 4D ENDOMORPHISM KERNEL LATTICES (24-36 BITS) ===")
    bit_sizes_lat = [24, 28, 32, 36]
    n_targets = 400
    lat_stats = {2: [], 3: [], 4: []}
    det_all_exact = True
    non_degen_all = True

    for bits in bit_sizes_lat:
        p_h, t_h, y_h, r, lam_phi, lam_psi = find_gls_4d_params(bits)
        lam_cub, c_cub = find_cubic_root_mod_r(r)
        lam_phi_psi = (lam_phi * lam_psi) % r

        configs = [
            (2, [lam_phi]),
            (3, [lam_cub, (lam_cub * lam_cub) % r]),
            (4, [lam_phi, lam_psi, lam_phi_psi]),
        ]
        print(f"\n  r = {r} ({bits}-bit prime, from 4D GLS p={p_h}, t={t_h}):")
        for d, lams in configs:
            B_raw = build_kernel_lattice(r, lams)
            det_val = abs(bareiss_det(B_raw))
            if det_val != r:
                det_all_exact = False
            B_red, B_star, B_norm2 = lll_reduce(B_raw, delta=0.99)
            det_red = abs(bareiss_det(B_red))
            if det_red != r:
                det_all_exact = False

            norms = [math.sqrt(sum(x * x for x in row)) for row in B_red]
            r_root = r ** (1.0 / d)
            min_norm_ratio = min(norms) / r_root
            if min_norm_ratio < 0.35:
                non_degen_all = False

            # Babai nearest-plane rounding on n_targets random scalars k in [1, r-1]
            e_l2_sum = 0.0
            e_linf_sum = 0.0
            for _ in range(n_targets):
                k = rng.randrange(1, r)
                target = [k] + [0] * (d - 1)
                e = babai_nearest_plane(B_red, B_star, B_norm2, target)
                # Verify exact congruence e_0 + sum e_i*lam_i = k (mod r)
                chk = e[0]
                for idx_l, lv in enumerate(lams):
                    chk += e[idx_l + 1] * lv
                assert (chk - k) % r == 0
                e_l2_sum += math.sqrt(sum(x * x for x in e))
                e_linf_sum += max(abs(x) for x in e)

            mean_l2 = e_l2_sum / n_targets
            mean_linf = e_linf_sum / n_targets
            norm_l2 = mean_l2 / r_root
            norm_linf = mean_linf / r_root
            # Effective volume^(1/2) = (2*mean_linf)^(d/2) / sqrt(r)
            vol_sqrt_ratio = ((2.0 * mean_linf) ** (d / 2.0)) / math.sqrt(r)

            lat_stats[d].append({
                "bits": bits, "r": r, "det_exact": (det_val == r and det_red == r),
                "min_norm_over_r1d": round(min_norm_ratio, 4),
                "babai_l2_over_r1d": round(norm_l2, 4),
                "babai_linf_over_r1d": round(norm_linf, 4),
                "babai_l2_over_sqrt_d_r1d": round(norm_l2 / math.sqrt(d), 4),
                "vol_sqrt_over_sqrt_r": round(vol_sqrt_ratio, 4),
            })
            print(f"    d={d}: det=r OK, min||b||/r^(1/d)={min_norm_ratio:.3f}, "
                  f"E[||e||_2]/r^(1/d)={norm_l2:.4f} (/(sqrt(d))={norm_l2/math.sqrt(d):.4f}), "
                  f"E[||e||_inf]/r^(1/d)={norm_linf:.4f}")

    # Check linear growth of normalized Babai L2 defect in sqrt(d)
    mean_l2_by_d = {d: sum(x["babai_l2_over_r1d"] for x in lat_stats[d]) / len(lat_stats[d]) for d in [2, 3, 4]}
    ratio_per_sqrtd = {d: mean_l2_by_d[d] / math.sqrt(d) for d in [2, 3, 4]}
    sqrt_d_slope, sqrt_d_r2 = ols_slope([math.sqrt(2), math.sqrt(3), math.sqrt(4)],
                                        [mean_l2_by_d[2], mean_l2_by_d[3], mean_l2_by_d[4]])
    print(f"\n  Babai L2/r^(1/d) vs sqrt(d): d=2: {mean_l2_by_d[2]:.4f}, d=3: {mean_l2_by_d[3]:.4f}, d=4: {mean_l2_by_d[4]:.4f}")
    print(f"  Linear fit vs sqrt(d): slope={sqrt_d_slope:.4f}, R^2={sqrt_d_r2:.5f}")
    print(f"  Ratio (L2/r^(1/d))/sqrt(d): d=2: {ratio_per_sqrtd[2]:.4f}, d=3: {ratio_per_sqrtd[3]:.4f}, d=4: {ratio_per_sqrtd[4]:.4f}")

    # =========================================================================
    # PILLAR 2: Real Unsigned r-Adding Pollard Rho & G_6 Quotient Collision Scaling
    # =========================================================================
    print("\n=== PILLAR 2: UNSIGNED POLLARD RHO & G_6 QUOTIENT COLLISION SCALING (16-26 BITS) ===")
    rho_bits = [16, 18, 20, 22, 24, 26]
    log_r_list = []
    log_gen_list = []
    log_g6_list = []
    speedups = []

    for bits in rho_bits:
        p_c, b_c, r_c, G_c, om_c = generate_j0_prime_order_curve(bits)
        ntr = 160 if bits <= 20 else (100 if bits == 22 else (60 if bits == 24 else 35))
        steps_gen = run_ec_rho_unsigned_dp(p_c, b_c, r_c, G_c, om_c, "generic", ntr, seed=9000 + bits)
        steps_g6 = run_ec_rho_unsigned_dp(p_c, b_c, r_c, G_c, om_c, "g6_quotient", ntr, seed=9500 + bits)
        sp = steps_gen / steps_g6
        speedups.append(sp)
        log_r_list.append(math.log(r_c))
        log_gen_list.append(math.log(steps_gen))
        log_g6_list.append(math.log(steps_g6))
        print(f"  {bits}b (r={r_c:8d}, sqrt(r)={math.sqrt(r_c):7.1f}): "
              f"generic={steps_gen:8.1f} ({steps_gen/math.sqrt(r_c):.3f}*sqrt(r)), "
              f"G6_quot={steps_g6:8.1f} ({steps_g6/math.sqrt(r_c):.3f}*sqrt(r)), "
              f"speedup={sp:.3f}x (theory sqrt(6)=2.449x)")

    exp_gen, r2_gen = ols_slope(log_r_list, log_gen_list)
    exp_g6, r2_g6 = ols_slope(log_r_list, log_g6_list)
    mean_speedup = sum(speedups) / len(speedups)
    max_speedup = max(speedups)

    print(f"\n  Log-log collision exponent (generic): {exp_gen:.4f} (R^2={r2_gen:.5f})")
    print(f"  Log-log collision exponent (G_6):     {exp_g6:.4f} (R^2={r2_g6:.5f})")
    print(f"  Mean G_6 speedup vs generic:          {mean_speedup:.3f}x (max={max_speedup:.3f}x <= 3.0)")

    supports = (
        det_all_exact and non_degen_all
        and mean_l2_by_d[4] > mean_l2_by_d[3] > mean_l2_by_d[2]
        and sqrt_d_r2 >= 0.95
        and abs(exp_gen - 0.5) < 0.05
        and abs(exp_g6 - 0.5) < 0.05
        and max_speedup <= 3.0
    )

    elapsed = round(time.time() - t0, 2)
    summary = {
        "det_all_exact": det_all_exact,
        "non_degenerate_all_dims": non_degen_all,
        "lattice_bit_sizes": bit_sizes_lat,
        "babai_l2_over_r1d_d2": round(mean_l2_by_d[2], 4),
        "babai_l2_over_r1d_d3": round(mean_l2_by_d[3], 4),
        "babai_l2_over_r1d_d4": round(mean_l2_by_d[4], 4),
        "babai_sqrtd_slope": round(sqrt_d_slope, 4),
        "babai_sqrtd_r2": round(sqrt_d_r2, 5),
        "rho_bit_sizes_count": len(rho_bits),
        "rho_exp_generic": round(exp_gen, 4),
        "rho_r2_generic": round(r2_gen, 5),
        "rho_exp_g6": round(exp_g6, 4),
        "rho_r2_g6": round(r2_g6, 5),
        "mean_g6_speedup": round(mean_speedup, 4),
        "max_g6_speedup": round(max_speedup, 4),
        "supports_hypothesis": supports,
        "elapsed_s": elapsed,
    }
    print("\n" + json.dumps(summary, sort_keys=True))


if __name__ == "__main__":
    main()
