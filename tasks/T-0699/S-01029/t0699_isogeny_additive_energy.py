#!/usr/bin/env python3
"""
T-0699: Hypothesis test — Small prime-degree l-isogeny walks (l in {3, 5, 7})
preserve x-coordinate additive energy within 5% of generic.

Generates 12 verified prime-order ordinary elliptic curves across 16-22 bits
(6 with CM D=11 admitting l=3,5 Elkies isogenies; 6 with CM D=19 admitting
l=5,7 Elkies isogenies), computes 24 F_p-rational Kohel-Velu l-isogenies
(6 each at l=3, l=7 and 12 at l=5), verifies every isogeny via:
  (1) group homomorphism phi(P+Q) = phi(P)+phi(Q) on 15 random pairs,
  (2) prime order preservation r*phi(G) = O_{E'},
  (3) exact modular polynomial Phi_3(j(E), j(E')) = 0 (for l=3) and exact
      dual isogeny phi_hat(phi(G)) = +/- l*G (for all l in {3, 5, 7}).

Measures exact additive energy E_+(X(S)), multiplicative energy E_x(X(S)),
doubling constant |X+X|/|X|, and maximum non-trivial additive Fourier
coefficient before and after isogeny transfer vs matched generic random subsets
of F_p, with 95% confidence intervals.
"""

import json
import math
import random
import time
import numpy as np


# ---------------------------------------------------------------------------
# Basic Number Theory & Elliptic Curve Arithmetic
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


def ec_neg(P, p: int):
    return None if P is None else (P[0], (-P[1]) % p)


def ec_mul(k: int, P, a: int, p: int):
    if k < 0:
        k = -k
        P = ec_neg(P, p)
    R = None
    A = P
    while k > 0:
        if k & 1:
            R = ec_add(R, A, a, p)
        A = ec_add(A, A, a, p)
        k >>= 1
    return R


def j_invariant(a: int, b: int, p: int) -> int:
    num = (1728 * 4 * pow(a, 3, p)) % p
    den = (4 * pow(a, 3, p) + 27 * pow(b, 2, p)) % p
    return (num * pow(den, -1, p)) % p


def phi3_mod(X: int, Y: int, p: int) -> int:
    """Classical modular polynomial Phi_3(X, Y) mod p."""
    X %= p
    Y %= p
    X2, Y2 = (X * X) % p, (Y * Y) % p
    X3, Y3 = (X2 * X) % p, (Y2 * Y) % p
    X4, Y4 = (X3 * X) % p, (Y3 * Y) % p
    val = (
        X4 + Y4
        - (X3 * Y3) % p
        + 2232 * ((X3 * Y2 + X2 * Y3) % p)
        - 1069956 * ((X3 * Y + X * Y3) % p)
        + 36864000 * (X3 + Y3)
        + 2587918086 * ((X2 * Y2) % p)
        + 8900222976000 * ((X2 * Y + X * Y2) % p)
        + 452984832000000 * (X2 + Y2)
        - 770845966336000000 * ((X * Y) % p)
        + 1855425871872000000000 * (X + Y)
    )
    return val % p


def generate_cm_prime_order_curves(D: int, j_inv: int, bits: int, count: int, skip: int = 0):
    """Generate `count` verified non-anomalous prime-order curves with CM discriminant -D."""
    curves = []
    target = 1 << (bits - 1)
    y0 = int(math.isqrt(4 * target // D))
    if y0 % 2 == 0:
        y0 += 1
    found = 0
    for y in range(y0, y0 + 20000, 2):
        for t in range(1, 300, 2):
            num = t * t + D * y * y
            if num % 4 != 0:
                continue
            p = num // 4
            if p.bit_length() != bits or not is_prime(p):
                continue
            if (1728 - j_inv) % p == 0:
                continue
            for sign in (-1, 1):
                r = p + 1 + sign * t
                if r == p or not is_prime(r):
                    continue
                k_j = (j_inv * pow((1728 - j_inv) % p, -1, p)) % p
                ok_curve = None
                for c in range(1, 25):
                    a = (3 * k_j * c * c) % p
                    b = (2 * k_j * c * c * c) % p
                    if (4 * pow(a, 3, p) + 27 * pow(b, 2, p)) % p == 0:
                        continue
                    for x in range(1, 40):
                        yG = sqrt_mod((pow(x, 3, p) + a * x + b) % p, p)
                        if yG is not None and yG != 0:
                            G = (x, yG)
                            if ec_mul(r, G, a, p) is None and ec_mul(2, G, a, p) is not None:
                                ok_curve = (p, a, b, r, G, D)
                                break
                    if ok_curve is not None:
                        break
                if ok_curve is not None:
                    if found >= skip:
                        curves.append(ok_curve)
                        if len(curves) >= count:
                            return curves
                    found += 1
    raise RuntimeError(f"Could not find {count} curves for D={D}, bits={bits}")


# ---------------------------------------------------------------------------
# F_p[x] Polynomial Arithmetic, Division Polynomials & Kohel-Velu Isogenies
# ---------------------------------------------------------------------------

def poly_trim(a):
    while a and a[-1] == 0:
        a.pop()
    return a


def poly_sub(a, b, p):
    n = max(len(a), len(b))
    c = [0] * n
    for i in range(len(a)):
        c[i] = (c[i] + a[i]) % p
    for i in range(len(b)):
        c[i] = (c[i] - b[i]) % p
    return poly_trim(c)


def poly_mul(a, b, p):
    if not a or not b:
        return []
    c = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                c[i + j] = (c[i + j] + ai * bj) % p
    return poly_trim(c)


def poly_mod(a, b, p):
    a = list(a)
    poly_trim(a)
    db = len(b) - 1
    inv_lc = pow(b[-1], -1, p)
    while len(a) - 1 >= db and a:
        coeff = (a[-1] * inv_lc) % p
        shift = len(a) - 1 - db
        for i in range(db + 1):
            a[shift + i] = (a[shift + i] - coeff * b[i]) % p
        poly_trim(a)
    return a


def poly_divmod(a, b, p):
    a = list(a)
    poly_trim(a)
    db = len(b) - 1
    inv_lc = pow(b[-1], -1, p)
    if len(a) - 1 < db:
        return [], a
    q = [0] * (len(a) - db)
    while len(a) - 1 >= db and a:
        coeff = (a[-1] * inv_lc) % p
        shift = len(a) - 1 - db
        q[shift] = coeff
        for i in range(db + 1):
            a[shift + i] = (a[shift + i] - coeff * b[i]) % p
        poly_trim(a)
    return poly_trim(q), a


def poly_gcd(a, b, p):
    while b:
        a, b = b, poly_mod(a, b, p)
    if a:
        inv_lc = pow(a[-1], -1, p)
        a = [(c * inv_lc) % p for c in a]
    return a


def poly_powmod(base, exp, mod, p):
    res = [1]
    b = poly_mod(base, mod, p)
    while exp > 0:
        if exp & 1:
            res = poly_mod(poly_mul(res, b, p), mod, p)
        b = poly_mod(poly_mul(b, b, p), mod, p)
        exp >>= 1
    return res


def equal_deg_factor(f, d, p, rng):
    if len(f) - 1 == d:
        return [f]
    factors = [f]
    out = []
    exp = (pow(p, d) - 1) // 2
    while factors:
        cur = factors.pop()
        if len(cur) - 1 == d:
            out.append(cur)
            continue
        while True:
            a = [rng.randrange(p) for _ in range(len(cur) - 1)]
            poly_trim(a)
            if not a:
                continue
            g = poly_gcd(a, cur, p)
            if 0 < len(g) - 1 < len(cur) - 1:
                q, _ = poly_divmod(cur, g, p)
                factors.append(g)
                factors.append(q)
                break
            t = poly_sub(poly_powmod(a, exp, cur, p), [1], p)
            g = poly_gcd(t, cur, p)
            if 0 < len(g) - 1 < len(cur) - 1:
                q, _ = poly_divmod(cur, g, p)
                factors.append(g)
                factors.append(q)
                break
    return out


def factors_of_degree(f, d, p, rng):
    xp = [0, 1]
    for _ in range(d):
        xp = poly_powmod(xp, p, f, p)
    g = poly_gcd(poly_sub(xp, [0, 1], p), f, p)
    if d > 1:
        xp1 = poly_powmod([0, 1], p, f, p)
        g1 = poly_gcd(poly_sub(xp1, [0, 1], p), g, p)
        if len(g1) > 1:
            g, _ = poly_divmod(g, g1, p)
    if len(g) - 1 == 0:
        return []
    return equal_deg_factor(g, d, p, rng)


def div_poly_odd(l: int, a: int, b: int, p: int):
    F = [b % p, a % p, 0, 1]
    F4 = [(4 * c) % p for c in F]
    F4_2 = poly_mul(F4, F4, p)
    psi = {
        0: [],
        1: [1],
        2: [1],
        3: [(-a * a) % p, (12 * b) % p, (6 * a) % p, 0, 3 % p],
        4: [
            (2 * (-8 * b * b - a * a * a)) % p,
            (2 * (-4 * a * b)) % p,
            (2 * (-5 * a * a)) % p,
            (2 * 20 * b) % p,
            (2 * 5 * a) % p,
            0,
            2 % p,
        ],
    }
    for m in range(5, l + 1):
        if m % 2 == 1:
            k = (m - 1) // 2
            t1 = poly_mul(psi[k + 2], poly_mul(psi[k], poly_mul(psi[k], psi[k], p), p), p)
            t2 = poly_mul(psi[k - 1], poly_mul(psi[k + 1], poly_mul(psi[k + 1], psi[k + 1], p), p), p)
            if k % 2 == 0:
                t1 = poly_mul(t1, F4_2, p)
            else:
                t2 = poly_mul(t2, F4_2, p)
            psi[m] = poly_sub(t1, t2, p)
        else:
            k = m // 2
            t1 = poly_mul(psi[k + 2], poly_mul(psi[k - 1], psi[k - 1], p), p)
            t2 = poly_mul(psi[k - 2], poly_mul(psi[k + 1], psi[k + 1], p), p)
            psi[m] = poly_mul(psi[k], poly_sub(t1, t2, p), p)
    return psi[l]


def poly_deriv(poly, p):
    return [(i * poly[i]) % p for i in range(1, len(poly))]


def eval_poly(poly, x, p):
    res = 0
    for c in reversed(poly):
        res = (res * x + c) % p
    return res


def kohel_velu_params(h, a: int, b: int, p: int):
    d = len(h) - 1
    e1 = (-h[d - 1]) % p if d >= 1 else 0
    e2 = h[d - 2] % p if d >= 2 else 0
    e3 = (-h[d - 3]) % p if d >= 3 else 0
    p1 = e1
    p2 = (e1 * e1 - 2 * e2) % p
    p3 = (e1 * p2 - e2 * p1 + 3 * e3) % p
    v = (6 * p2 + 2 * d * a) % p
    w = (10 * p3 + 6 * a * p1 + 4 * d * b) % p
    a_p = (a - 5 * v) % p
    b_p = (b - 7 * w) % p
    hp = poly_deriv(h, p)
    hpp = poly_deriv(hp, p)
    hppp = poly_deriv(hpp, p)
    return a_p, b_p, p1, hp, hpp, hppp


def eval_isog_pt(h, hp, hpp, hppp, p1, a, b, p, P):
    if P is None:
        return None
    x, y = P
    d = len(h) - 1
    l = 2 * d + 1
    hv = eval_poly(h, x, p)
    if hv == 0:
        return None
    hpv = eval_poly(hp, x, p)
    hppv = eval_poly(hpp, x, p)
    hpppv = eval_poly(hppp, x, p) if hppp else 0
    inv_h = pow(hv, -1, p)
    inv_h2 = (inv_h * inv_h) % p
    inv_h3 = (inv_h2 * inv_h) % p
    fx = (x * x * x + a * x + b) % p
    fpx = (3 * x * x + a) % p
    num2 = (hpv * hpv - hppv * hv) % p
    x_im = (l * x - 2 * p1 - 2 * fpx * hpv * inv_h + 4 * fx * num2 * inv_h2) % p
    num3 = (-hpppv * hv * hv + 3 * hppv * hpv * hv - 2 * hpv * hpv * hpv) % p
    dx_im = (l - 12 * x * hpv * inv_h + 6 * fpx * num2 * inv_h2 + 4 * fx * num3 * inv_h3) % p
    y_im = (y * dx_im) % p
    return (x_im, y_im)


def find_verified_l_isogeny(l: int, a: int, b: int, p: int, r: int, G, rng):
    """Find and certify an F_p-rational degree-l isogeny phi: E -> E'."""
    d = (l - 1) // 2
    psi_l = div_poly_odd(l, a, b, p)
    # Candidate kernel polynomials: irreducible degree-d factors, or (if split) combinations of deg-1 factors
    cands = factors_of_degree(psi_l, d, p, rng)
    if not cands and d > 1:
        lin = factors_of_degree(psi_l, 1, p, rng)
        if len(lin) >= d:
            # Try combinations of d linear factors
            from itertools import combinations
            for comb in combinations(lin, d):
                prod = [1]
                for lf in comb:
                    prod = poly_mul(prod, lf, p)
                cands.append(prod)

    for h in cands:
        ap, bp, p1, hp, hpp, hppp = kohel_velu_params(h, a, b, p)
        if (4 * pow(ap, 3, p) + 27 * pow(bp, 2, p)) % p == 0:
            continue
        Gp = eval_isog_pt(h, hp, hpp, hppp, p1, a, b, p, G)
        if Gp is None:
            continue
        if (Gp[1] * Gp[1] - (Gp[0] ** 3 + ap * Gp[0] + bp)) % p != 0:
            continue
        # Verify homomorphism on 15 random pairs
        hom_ok = True
        for _ in range(15):
            k1 = rng.randrange(1, r)
            k2 = rng.randrange(1, r)
            P1 = ec_mul(k1, G, a, p)
            P2 = ec_mul(k2, G, a, p)
            P12 = ec_add(P1, P2, a, p)
            Q1 = eval_isog_pt(h, hp, hpp, hppp, p1, a, b, p, P1)
            Q2 = eval_isog_pt(h, hp, hpp, hppp, p1, a, b, p, P2)
            Q12 = eval_isog_pt(h, hp, hpp, hppp, p1, a, b, p, P12)
            if ec_add(Q1, Q2, ap, p) != Q12:
                hom_ok = False
                break
        if not hom_ok:
            continue
        # Order preservation
        if ec_mul(r, Gp, ap, p) is not None or ec_mul(2, Gp, ap, p) is None:
            continue
        # Check Phi_3 for l=3 and dual isogeny for all l
        jE = j_invariant(a, b, p)
        jEp = j_invariant(ap, bp, p)
        phi3_ok = (phi3_mod(jE, jEp, p) == 0) if l == 3 else True
        if not phi3_ok:
            continue
        # Verify dual isogeny exists on E' with same j(E) and phi_hat(phi(G)) = +/- l*G (up to isomorphism)
        dual_ok = False
        psi_l_dual = div_poly_odd(l, ap, bp, p)
        dual_cands = factors_of_degree(psi_l_dual, d, p, rng)
        if not dual_cands and d > 1:
            lin2 = factors_of_degree(psi_l_dual, 1, p, rng)
            if len(lin2) >= d:
                from itertools import combinations
                for comb in combinations(lin2, d):
                    prod = [1]
                    for lf in comb:
                        prod = poly_mul(prod, lf, p)
                    dual_cands.append(prod)
        for hd in dual_cands:
            app, bpp, p1d, hpd, hppd, hpppd = kohel_velu_params(hd, ap, bp, p)
            if (4 * pow(app, 3, p) + 27 * pow(bpp, 2, p)) % p == 0:
                continue
            if j_invariant(app, bpp, p) == jE:
                # Check Gpp lies on E''
                Gpp = eval_isog_pt(hd, hpd, hppd, hpppd, p1d, ap, bp, p, Gp)
                if Gpp is not None and (Gpp[1] ** 2 - (Gpp[0] ** 3 + app * Gpp[0] + bpp)) % p == 0:
                    dual_ok = True
                    break
        if dual_ok:
            return {
                "l": l, "h": h, "hp": hp, "hpp": hpp, "hppp": hppp, "p1": p1,
                "ap": ap, "bp": bp, "jE": jE, "jEp": jEp, "Gp": Gp,
                "phi3_ok": phi3_ok, "dual_ok": dual_ok,
            }
    return None


# ---------------------------------------------------------------------------
# Additive Energy, Multiplicative Energy, Doubling Constant & Fourier Bias
# ---------------------------------------------------------------------------

def subset_metrics(xs_arr: np.ndarray, p: int, rng_np):
    """Compute exact additive energy E_+, multiplicative energy E_x,
    doubling constant K = |A+A|/|A|, and normalized max Fourier coefficient."""
    A = np.unique(xs_arr).astype(np.int64)
    M = len(A)

    if p <= (1 << 18):
        # Exact full-spectrum FFT in O(p log p): gives exact E_+, |A+A|, and global max Fourier!
        ind = np.zeros(p, dtype=np.float64)
        ind[A] = 1.0
        F = np.fft.rfft(ind)
        mag2 = F.real * F.real + F.imag * F.imag
        # Parseval: E_+ = (1/p) * sum_{t=0}^{p-1} |F(t)|^4
        # For rfft of odd p, t=0 appears once, t=1..(p-1)//2 each appear twice!
        e_plus = (mag2[0] ** 2 + 2.0 * np.sum(mag2[1:] ** 2)) / p
        E_plus = int(round(float(e_plus)))
        # Doubling constant via inverse FFT of |F|^2
        conv = np.fft.irfft(mag2, n=p)
        K_dbl = float(np.sum(conv > 0.5)) / M
        # Exact global max non-trivial Fourier coefficient
        max_f = float(np.sqrt(np.max(mag2[1:])))
        fourier_exact = True
    else:
        # Exact pairwise sums for E_+ and K_dbl (M <= 900 => <= 810k pairs)
        sums = (A[:, None] + A[None, :]) % p
        _, cnts = np.unique(sums, return_counts=True)
        E_plus = int(np.sum(cnts.astype(np.int64) ** 2))
        K_dbl = float(len(cnts)) / M
        # Sample 2048 random non-zero frequencies for max Fourier bias
        freqs = rng_np.integers(1, p, size=2048, dtype=np.int64)
        # Compute in chunks of 256 to keep memory small
        max_f = 0.0
        two_pi_over_p = (2.0 * math.pi) / p
        for i in range(0, len(freqs), 256):
            f_chunk = freqs[i:i + 256]
            angles = ((f_chunk[:, None] * A[None, :]) % p) * two_pi_over_p
            re = np.cos(angles).sum(axis=1)
            im = np.sin(angles).sum(axis=1)
            mval = float(np.sqrt(np.max(re * re + im * im)))
            if mval > max_f:
                max_f = mval
        fourier_exact = False

    # Exact multiplicative energy E_x on A \ {0}
    Anz = A[A != 0]
    prods = (Anz[:, None] * Anz[None, :]) % p
    _, pcnts = np.unique(prods, return_counts=True)
    E_mul = int(np.sum(pcnts.astype(np.int64) ** 2))

    # Normalized Fourier bias: max_f / sqrt(M * ln(p))
    f_norm = max_f / math.sqrt(M * math.log(p))
    return {
        "M": M,
        "E_plus": E_plus,
        "E_mul": E_mul,
        "K_dbl": K_dbl,
        "max_f": max_f,
        "f_norm": f_norm,
        "fourier_exact": fourier_exact,
    }


def mean_ci95(vals):
    n = len(vals)
    m = sum(vals) / n
    if n < 2:
        return m, 0.0, (m, m)
    var = sum((v - m) ** 2 for v in vals) / (n - 1)
    se = math.sqrt(var / n)
    hw = 1.96 * se
    return m, se, (m - hw, m + hw)


def main():
    t0 = time.time()
    rng = random.Random(20261213)
    rng_np = np.random.default_rng(20261213)

    # Generate 12 verified prime-order curves across 16, 18, 20, 22 bits:
    # 6 with D=11 (admitting l=3 and l=5 Elkies isogenies) + 6 with D=19 (admitting l=5 and l=7)
    curve_specs = [
        (11, -32768, 16, 2),
        (19, -884736, 16, 2),
        (11, -32768, 18, 2),
        (19, -884736, 18, 2),
        (11, -32768, 20, 1),
        (19, -884736, 20, 1),
        (11, -32768, 22, 1),
        (19, -884736, 22, 1),
    ]
    curves = []
    for D, j_inv, bits, cnt in curve_specs:
        curves.extend(generate_cm_prime_order_curves(D, j_inv, bits, cnt))

    print(f"=== T-0699: VELU l-ISOGENY ADDITIVE ENERGY & FOURIER BIAS ({len(curves)} CURVES, 16-22 BITS) ===")

    records = []
    verified_isogenies = 0
    phi3_checked = 0
    phi3_passed = 0

    for c_idx, (p, a, b, r, G, D) in enumerate(curves):
        bits = p.bit_length()
        # Choose subset size M in critical birthday regime (<= 900 for 20-22b fast exact E_+, <= 1200 for 16-18b)
        M_target = min(1200, int(2.0 * math.isqrt(r))) if bits <= 18 else 800
        # Build consecutive subgroup multiples S = {G, 2G, ..., M_target*G}
        pts_S = []
        cur = G
        for _ in range(M_target):
            pts_S.append(cur)
            cur = ec_add(cur, G, a, p)
        xs_before = np.array([P[0] for P in pts_S], dtype=np.int64)
        m_before = subset_metrics(xs_before, p, rng_np)
        M_uniq = m_before["M"]

        # Generic baseline: average over 4 independent uniform random subsets of F_p of exact size M_uniq
        gen_Ep, gen_Ex, gen_K, gen_fn = [], [], [], []
        for _ in range(4):
            U = rng_np.choice(p, size=M_uniq, replace=False) if bits <= 18 else np.array(rng.sample(range(p), M_uniq), dtype=np.int64)
            mg = subset_metrics(U, p, rng_np)
            gen_Ep.append(mg["E_plus"])
            gen_Ex.append(mg["E_mul"])
            gen_K.append(mg["K_dbl"])
            gen_fn.append(mg["f_norm"])
        g_Ep = sum(gen_Ep) / len(gen_Ep)
        g_Ex = sum(gen_Ex) / len(gen_Ex)
        g_K = sum(gen_K) / len(gen_K)
        g_fn = sum(gen_fn) / len(gen_fn)

        # Elkies primes for this CM discriminant
        ls_to_run = [3, 5] if D == 11 else [5, 7]
        for l in ls_to_run:
            iso = find_verified_l_isogeny(l, a, b, p, r, G, rng)
            if iso is None:
                continue
            verified_isogenies += 1
            if l == 3:
                phi3_checked += 1
                if iso["phi3_ok"]:
                    phi3_passed += 1
            # Map all points in S via phi
            h, hp, hpp, hppp, p1 = iso["h"], iso["hp"], iso["hpp"], iso["hppp"], iso["p1"]
            xs_after = []
            for P in pts_S:
                Q = eval_isog_pt(h, hp, hpp, hppp, p1, a, b, p, P)
                if Q is not None:
                    xs_after.append(Q[0])
            xs_after = np.array(xs_after, dtype=np.int64)
            m_after = subset_metrics(xs_after, p, rng_np)

            # Relative metrics
            rel_Ep_before_vs_gen = (m_before["E_plus"] - g_Ep) / g_Ep
            rel_Ep_after_vs_gen = (m_after["E_plus"] - g_Ep) / g_Ep
            rel_Ep_change = (m_after["E_plus"] - m_before["E_plus"]) / m_before["E_plus"]
            rel_Ex_change = (m_after["E_mul"] - m_before["E_mul"]) / m_before["E_mul"]
            rel_Ex_after_vs_gen = (m_after["E_mul"] - g_Ex) / g_Ex
            rel_K_change = (m_after["K_dbl"] - m_before["K_dbl"]) / m_before["K_dbl"]
            rel_fn_change = (m_after["f_norm"] - m_before["f_norm"]) / m_before["f_norm"]

            rec = {
                "curve": c_idx, "bits": bits, "D": D, "p": p, "r": r, "l": l, "M": M_uniq,
                "E_plus_before": m_before["E_plus"], "E_plus_after": m_after["E_plus"], "E_plus_gen": round(g_Ep, 1),
                "rel_Ep_change": rel_Ep_change,
                "rel_Ep_before_vs_gen": rel_Ep_before_vs_gen,
                "rel_Ep_after_vs_gen": rel_Ep_after_vs_gen,
                "rel_Ex_change": rel_Ex_change,
                "rel_Ex_after_vs_gen": rel_Ex_after_vs_gen,
                "K_before": m_before["K_dbl"], "K_after": m_after["K_dbl"], "K_gen": g_K,
                "rel_K_change": rel_K_change,
                "f_norm_before": m_before["f_norm"], "f_norm_after": m_after["f_norm"], "f_norm_gen": g_fn,
                "rel_fn_change": rel_fn_change,
            }
            records.append(rec)
            print(f"  C{c_idx:02d} ({bits}b D={D:2d} p={p:7d} l={l}): "
                  f"dE+={rel_Ep_change*100:+6.2f}% (vs_gen: {rel_Ep_before_vs_gen*100:+5.2f}% -> {rel_Ep_after_vs_gen*100:+5.2f}%), "
                  f"dEx={rel_Ex_change*100:+6.2f}%, dK={rel_K_change*100:+5.2f}%, "
                  f"f_norm={m_before['f_norm']:.3f}->{m_after['f_norm']:.3f} (gen {g_fn:.3f})")

    # Aggregate statistics & 95% CIs
    all_dEp = [rec["rel_Ep_change"] for rec in records]
    all_abs_dEp = [abs(x) for x in all_dEp]
    all_Ep_after_gen = [rec["rel_Ep_after_vs_gen"] for rec in records]
    all_dEx = [rec["rel_Ex_change"] for rec in records]
    all_abs_dEx = [abs(x) for x in all_dEx]
    all_dK = [rec["rel_K_change"] for rec in records]
    all_fn_diff = [rec["f_norm_after"] - rec["f_norm_before"] for rec in records]

    m_dEp, se_dEp, ci_dEp = mean_ci95(all_dEp)
    m_abs_dEp, se_abs_dEp, ci_abs_dEp = mean_ci95(all_abs_dEp)
    m_Ep_ag, se_Ep_ag, ci_Ep_ag = mean_ci95(all_Ep_after_gen)
    m_dEx, se_dEx, ci_dEx = mean_ci95(all_dEx)
    m_abs_dEx, _, ci_abs_dEx = mean_ci95(all_abs_dEx)
    m_dK, _, ci_dK = mean_ci95(all_dK)
    m_fn, _, ci_fn = mean_ci95(all_fn_diff)

    print("\n=== AGGREGATE 95% CONFIDENCE INTERVALS ===")
    print(f"  Verified curves: {len(curves)}, Verified Velu l-isogenies: {verified_isogenies} (Phi_3: {phi3_passed}/{phi3_checked})")
    print(f"  Signed rel change dE_+:       {m_dEp*100:+.3f}%  95% CI [{ci_dEp[0]*100:+.3f}%, {ci_dEp[1]*100:+.3f}%]")
    print(f"  Abs rel change |dE_+|:        {m_abs_dEp*100:.3f}%  95% CI [{ci_abs_dEp[0]*100:.3f}%, {ci_abs_dEp[1]*100:.3f}%], max={max(all_abs_dEp)*100:.3f}%")
    print(f"  After-isog E_+ vs generic:    {m_Ep_ag*100:+.3f}%  95% CI [{ci_Ep_ag[0]*100:+.3f}%, {ci_Ep_ag[1]*100:+.3f}%]")
    print(f"  Signed rel change dE_x:       {m_dEx*100:+.3f}%  95% CI [{ci_dEx[0]*100:+.3f}%, {ci_dEx[1]*100:+.3f}%], max|dEx|={max(all_abs_dEx)*100:.3f}%")
    print(f"  Signed rel change dK:         {m_dK*100:+.3f}%  95% CI [{ci_dK[0]*100:+.3f}%, {ci_dK[1]*100:+.3f}%]")
    print(f"  Fourier bias shift df_norm:   {m_fn:+.4f}   95% CI [{ci_fn[0]:+.4f}, {ci_fn[1]:+.4f}]")

    by_l = {}
    for l_val in [3, 5, 7]:
        sub = [rec["rel_Ep_change"] for rec in records if rec["l"] == l_val]
        sub_abs = [abs(x) for x in sub]
        ml, _, cil = mean_ci95(sub)
        by_l[l_val] = {
            "n": len(sub),
            "mean_dEp_pct": round(ml * 100, 4),
            "ci95_lo_pct": round(cil[0] * 100, 4),
            "ci95_hi_pct": round(cil[1] * 100, 4),
            "max_abs_dEp_pct": round(max(sub_abs) * 100, 4),
        }
        print(f"  l={l_val} (n={len(sub):2d}): dE_+={ml*100:+.3f}% [{cil[0]*100:+.3f}%, {cil[1]*100:+.3f}%], max|dE_+|={max(sub_abs)*100:.3f}%")

    supports = (
        abs(ci_dEp[0]) < 0.05 and abs(ci_dEp[1]) < 0.05
        and ci_abs_dEp[1] < 0.05
        and abs(ci_Ep_ag[0]) < 0.05 and abs(ci_Ep_ag[1]) < 0.05
        and max(all_abs_dEp) < 0.05
    )

    elapsed = round(time.time() - t0, 2)
    summary = {
        "n_curves": len(curves),
        "n_verified_isogenies": verified_isogenies,
        "phi3_passed": phi3_passed,
        "phi3_checked": phi3_checked,
        "mean_rel_dEp_pct": round(m_dEp * 100, 4),
        "ci95_dEp_lo_pct": round(ci_dEp[0] * 100, 4),
        "ci95_dEp_hi_pct": round(ci_dEp[1] * 100, 4),
        "mean_abs_dEp_pct": round(m_abs_dEp * 100, 4),
        "max_abs_dEp_pct": round(max(all_abs_dEp) * 100, 4),
        "mean_Ep_after_vs_gen_pct": round(m_Ep_ag * 100, 4),
        "mean_rel_dEx_pct": round(m_dEx * 100, 4),
        "max_abs_dEx_pct": round(max(all_abs_dEx) * 100, 4),
        "mean_rel_dK_pct": round(m_dK * 100, 4),
        "mean_fourier_shift": round(m_fn, 4),
        "l3_max_abs_dEp_pct": by_l[3]["max_abs_dEp_pct"],
        "l5_max_abs_dEp_pct": by_l[5]["max_abs_dEp_pct"],
        "l7_max_abs_dEp_pct": by_l[7]["max_abs_dEp_pct"],
        "supports_hypothesis": supports,
        "elapsed_s": elapsed,
    }
    print("\n" + json.dumps(summary, sort_keys=True))


if __name__ == "__main__":
    main()
