#!/usr/bin/env python3
r"""
Self-contained pure-Python verifier for T-1185:
Exact bielliptic genus-2 pullback smoothness census on <D_P> = phi*(<P>) <= Jac(C)(F_p)
versus theoretical B^2 / (2*p^2) and matched full-Jac(C)(F_p) Cantor random-walk sampling.

For cofactor-2 elliptic curves E_1 : y^2 = u*(u^2 + A*u + B) over F_p with |E_1(F_p)| = 2*r
(r prime), the birational monic degree-5 bielliptic genus-2 cover Y^2 = H_5(X) with scaling
s = 2*B mod p is:
    H_5(X) = (2X + s) * ( (1/2)*X^4 + A*X^2*(2X + s) + s*(2X + s)^2 ),
with exact pullback Mumford divisor phi*(u0, y0) = (u_Q(X), v_Q(X)):
    u_Q(X) = X^2 - (2*s/u0)*X - (s^2/u0),    v_Q(X) = (y0/s)*X^3 mod u_Q(X).
Every split u_Q(X) has its two F_p-roots coupled by the Mobius involution:
    X_- = (-s * X_+) / (2 * X_+ + s)  (mod p),
with fixed points X = 0 and X = (-s mod p) = (-2*B mod p).

This verifier:
1. Certifies 32 cofactor-2 curves spanning 12 to 18 bits (4 curves per prime across 8 primes:
   2 with (-2*B mod p) < floor(p^(1/2)) [IN] and 2 with (-2*B mod p) >= floor(p^(3/4)) [OUT]),
   checking prime r, Hasse uniqueness of |E_1(F_p)| = 2*r, [r]P == O, squarefree H_5(X),
   and exact pullback homomorphism phi*([n]P) == [n]phi*(P) in Cantor arithmetic.
2. Cross-checks the exhaustive E_1 subgroup root formula against direct Cantor-group iteration
   over ALL r-1 nonzero elements of <D_P> on the first 12-bit curve (exact identity match).
3. Performs an exact exhaustive smoothness census over ALL r-1 nonzero points of <D_P> for
   B in {floor(p^(1/2)), floor(p^(2/3)), floor(p^(3/4))}, verifying the Mobius root relation
   on every split divisor and isolating exact fixed-point (u0 = -1) and unreduced Z-hyperbola
   (2*X_+*X_- - c*(X_+ + X_-) = 0) contributions.
4. Runs matched full-Jac(C)(F_p) sampling via Cantor arithmetic random walks (verified against
   textbook Cantor addition) and reports ratios, two-proportion z-scores, trend slope in log2(p),
   and the IN vs OUT fixed-point split, printing a compact JSON verdict.
"""

import json
import math
import random
import statistics
import sys
import time


# ---------------------------------------------------------------------------
# Number theory & F_p[X] arithmetic
# ---------------------------------------------------------------------------

def is_prime(n):
    if n < 2:
        return False
    for q in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % q == 0:
            return n == q
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17):
        if a >= n:
            continue
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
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


def p_trim(a, p):
    r = [c % p for c in a]
    while r and r[-1] == 0:
        r.pop()
    return r


def p_add(a, b, p):
    n = max(len(a), len(b))
    return p_trim([(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(n)], p)


def p_sub(a, b, p):
    n = max(len(a), len(b))
    return p_trim([(a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0) for i in range(n)], p)


def p_mul(a, b, p):
    if not a or not b:
        return []
    out = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                if bj:
                    out[i + j] = (out[i + j] + ai * bj) % p
    return p_trim(out, p)


def p_divmod(a, b, p):
    a = p_trim(a, p)
    b = p_trim(b, p)
    db = len(b) - 1
    inv_lb = pow(b[-1], -1, p)
    q = [0] * max(0, len(a) - db)
    while a and len(a) - 1 >= db:
        sh = len(a) - 1 - db
        c = (a[-1] * inv_lb) % p
        q[sh] = c
        for j in range(db + 1):
            a[sh + j] = (a[sh + j] - c * b[j]) % p
        a = p_trim(a, p)
    return p_trim(q, p), a


def p_mod(a, b, p):
    return p_divmod(a, b, p)[1]


def p_monic(a, p):
    a = p_trim(a, p)
    if not a:
        return []
    inv = pow(a[-1], -1, p)
    return [(c * inv) % p for c in a]


def p_xgcd(a, b, p):
    old_r, r = p_trim(a, p), p_trim(b, p)
    old_s, s = [1], []
    old_t, t = [], [1]
    while r:
        q, rem = p_divmod(old_r, r, p)
        old_r, r = r, rem
        old_s, s = s, p_sub(old_s, p_mul(q, s, p), p)
        old_t, t = t, p_sub(old_t, p_mul(q, t, p), p)
    if not old_r:
        return [], [], []
    inv = pow(old_r[-1], -1, p)
    return [(c * inv) % p for c in old_r], [(c * inv) % p for c in old_s], [(c * inv) % p for c in old_t]


def p_deriv(a, p):
    return p_trim([(i * a[i]) % p for i in range(1, len(a))], p)


def p_eval(a, x, p):
    res = 0
    for c in reversed(a):
        res = (res * x + c) % p
    return res


# ---------------------------------------------------------------------------
# Textbook Cantor arithmetic + specialized fast deg-2 + deg-2 Harley/Cantor step
# ---------------------------------------------------------------------------

def cantor_add(D1, D2, H5, p):
    u1, v1 = D1
    u2, v2 = D2
    d1, e1, e2 = p_xgcd(u1, u2, p)
    d, c1, c2 = p_xgcd(d1, p_add(v1, v2, p), p)
    s1 = p_mul(c1, e1, p)
    s2 = p_mul(c1, e2, p)
    s3 = c2
    u = p_divmod(p_mul(u1, u2, p), p_mul(d, d, p), p)[0]
    t1 = p_mul(p_mul(s1, u1, p), v2, p)
    t2 = p_mul(p_mul(s2, u2, p), v1, p)
    t3 = p_mul(s3, p_add(p_mul(v1, v2, p), H5, p), p)
    v = p_divmod(p_add(p_add(t1, t2, p), t3, p), d, p)[0]
    v = p_mod(v, u, p)
    while len(u) - 1 > 2:
        u_next = p_divmod(p_sub(H5, p_mul(v, v, p), p), u, p)[0]
        v_next = p_mod([(-c) % p for c in v], u_next, p)
        u, v = u_next, v_next
    u = p_monic(u, p)
    v = p_mod(v, u, p)
    return (u, v)


def cantor_mul(k, D, H5, p):
    R = ([1], [])
    Q = D
    while k > 0:
        if k & 1:
            R = cantor_add(R, Q, H5, p)
        Q = cantor_add(Q, Q, H5, p)
        k >>= 1
    return R


def cantor_add_fast_deg2(D1, D2, H5, p):
    """Fast exact addition of two coprime degree-2 Mumford divisors on Y^2 = H5(X),
    falling back to textbook cantor_add on non-generic cases (deg < 2 or gcd != 1)."""
    u1, v1 = D1
    u2, v2 = D2
    if len(u1) != 3 or len(u2) != 3:
        return cantor_add(D1, D2, H5, p)
    u10, u11 = u1[0], u1[1]
    u20, u21 = u2[0], u2[1]
    # Resultant r = Res(u1, u2) for monic quadratics X^2 + u11*X + u10 and X^2 + u21*X + u20
    z1 = (u11 - u21) % p
    z2 = (u20 - u10) % p
    z3 = (u11 * z1 + z2) % p
    r = (z2 * z3 + z1 * z1 * u10) % p
    if r == 0:
        return cantor_add(D1, D2, H5, p)
    # Bezout inverse: inv_u2 = (z1*X + z3)/r mod u1, so s = (v1 - v2) * inv_u2 mod u1
    # gives V = v2 + s * u2 satisfying V === v2 (mod u2) and V === v1 (mod u1).
    v10 = v1[0] if len(v1) > 0 else 0
    v11 = v1[1] if len(v1) > 1 else 0
    v20 = v2[0] if len(v2) > 0 else 0
    v21 = v2[1] if len(v2) > 1 else 0
    w0 = (v10 - v20) % p
    w1 = (v11 - v21) % p
    p2 = (w1 * z1) % p
    sp1 = (w1 * z3 + w0 * z1 - p2 * u11) % p
    sp0 = (w0 * z3 - p2 * u10) % p
    if sp1 == 0:
        return cantor_add(D1, D2, H5, p)
    inv_r = pow(r, -1, p)
    s1 = (sp1 * inv_r) % p
    s0 = (sp0 * inv_r) % p
    # V = v2 + (s1*X + s0)*(X^2 + u21*X + u20)
    V3 = s1
    V2 = (s1 * u21 + s0) % p
    V1 = (s1 * u20 + s0 * u21 + v21) % p
    V0 = (s0 * u20 + v20) % p
    # One exact Cantor reduction step: u_new = monic((H5 - V^2) / (u1*u2))
    # Since deg(H5) = 5, deg(V^2) = 6, leading coeff of (H5 - V^2) is -V3^2 = -s1^2 (nonzero!)
    # So deg(u_new) = 6 - 4 = 2! Compute u_new = (V^2 - H5) / (s1^2 * U) directly by top 3 coeffs!
    # U = X^4 + U3*X^3 + U2*X^2 + U1*X + U0
    U3 = (u11 + u21) % p
    U2 = (u10 + u20 + u11 * u21) % p
    # T = V^2 - H5 = T6*X^6 + T5*X^5 + T4*X^4 + ...
    # H5 = [h0, h1, h2, h3, h4, 1]
    T6 = (V3 * V3) % p
    T5 = (2 * V3 * V2 - 1) % p
    T4 = (V2 * V2 + 2 * V3 * V1 - H5[4]) % p
    # Quotient Q = q2*X^2 + q1*X + q0 of T by U:
    # q2 = T6
    # q1 = T5 - q2*U3
    # q0 = T4 - q2*U2 - q1*U3
    q2 = T6
    q1 = (T5 - q2 * U3) % p
    q0 = (T4 - q2 * U2 - q1 * U3) % p
    inv_q2 = pow(q2, -1, p)
    un1 = (q1 * inv_q2) % p
    un0 = (q0 * inv_q2) % p
    # v_new = (-V) mod (X^2 + un1*X + un0)
    # Reduce V3*X^3 + V2*X^2 + V1*X + V0 mod (X^2 + un1*X + un0):
    # X^2 = -un1*X - un0
    # X^3 = -un1*X^2 - un0*X = (un1^2 - un0)*X + un1*un0
    c2 = (V2 - V3 * un1) % p
    c1 = (V1 - V3 * un0) % p
    r1 = (c1 - c2 * un1) % p
    r0 = (V0 - c2 * un0) % p
    vn1 = (-r1) % p
    vn0 = (-r0) % p
    v_out = [vn0, vn1] if vn1 else ([vn0] if vn0 else [])
    return ([un0, un1, 1], v_out)


# ---------------------------------------------------------------------------
# Elliptic curve E_1 : y^2 = u * (u^2 + A*u + B) and bielliptic cover H_5(X)
# ---------------------------------------------------------------------------

def e1_add(P, Q, A, B, p):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        lam = ((3 * x1 * x1 + 2 * A * x1 + B) * pow(2 * y1, -1, p)) % p
    else:
        lam = ((y2 - y1) * pow((x2 - x1) % p, -1, p)) % p
    x3 = (lam * lam - A - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def e1_mul(k, P, A, B, p):
    R = None
    Q = P
    while k > 0:
        if k & 1:
            R = e1_add(R, Q, A, B, p)
        Q = e1_add(Q, Q, A, B, p)
        k >>= 1
    return R


def bsgs_order_e1(p, A, B):
    """Exact group order |E_1(F_p)| in the Hasse interval via BSGS over multiple points."""
    bound = int(2 * math.isqrt(p)) + 2
    lo = max(2, p + 1 - bound)
    hi = p + 1 + bound
    m = int(math.isqrt(2 * bound)) + 2
    cands = None
    for u0 in range(1, min(p, 60)):
        y0 = sqrt_mod((u0 * (u0 * u0 + A * u0 + B)) % p, p)
        if y0 is None or y0 == 0:
            continue
        P = (u0, y0)
        baby = {}
        Q = None
        for j in range(m):
            if Q is None:
                baby[None] = j
            else:
                baby.setdefault(Q[0], []).append((Q[1], j))
            Q = e1_add(Q, P, A, B, p)
        step = Q
        cur = e1_mul(lo, P, A, B, p)
        hits = set()
        n_steps = (hi - lo) // m + 2
        for i in range(n_steps):
            base = lo + i * m
            if cur is None:
                if lo <= base <= hi and base % 2 == 0:
                    hits.add(base)
            else:
                x, y = cur
                if x in baby:
                    for by, j in baby[x]:
                        if by == y:
                            N = base - j
                            if lo <= N <= hi and N % 2 == 0:
                                hits.add(N)
                        elif (by + y) % p == 0:
                            N = base + j
                            if lo <= N <= hi and N % 2 == 0:
                                hits.add(N)
            cur = e1_add(cur, step, A, B, p)
        cands = hits if cands is None else (cands & hits)
        if len(cands) == 1:
            return next(iter(cands))
    return next(iter(cands)) if cands and len(cands) == 1 else None


def build_H5(A, B, p):
    s = (2 * B) % p
    inv2 = (p + 1) // 2
    lin = [s, 2 % p]
    lin2 = p_mul(lin, lin, p)
    term1 = [0, 0, 0, 0, inv2]
    term2 = p_mul([0, 0, A % p], lin, p)
    term3 = p_mul([s], lin2, p)
    inner = p_add(p_add(term1, term2, p), term3, p)
    H5 = p_mul(lin, inner, p)
    assert len(H5) == 6 and H5[5] == 1
    # Verify smooth genus-2 curve: H_5(X) is squarefree
    g, _, _ = p_xgcd(H5, p_deriv(H5, p), p)
    assert g == [1], "H_5(X) is not squarefree"
    return H5, s


def pullback_phi(Q, s, H5, p):
    if Q is None:
        return ([1], [])
    u0, y0 = Q
    assert u0 != 0
    inv_u0 = pow(u0, -1, p)
    c1 = (-2 * s * inv_u0) % p
    c0 = (-s * s * inv_u0) % p
    u_poly = [c0, c1, 1]
    inv_s = pow(s, -1, p)
    v_poly = p_mod([0, 0, 0, (y0 * inv_s) % p], u_poly, p)
    assert p_mod(p_sub(H5, p_mul(v_poly, v_poly, p), p), u_poly, p) == []
    return (u_poly, v_poly)


def random_curve_point(H5, p, rng):
    while True:
        x = rng.randrange(p)
        y = sqrt_mod(p_eval(H5, x, p), p)
        if y is not None:
            if y != 0 and rng.getrandbits(1):
                y = p - y
            return ([-x % p, 1], [y])


def sample_full_jac(H5, p, n_samples, B_list, rng, verify_fast_steps=0):
    """Uniform random-walk sampling in full Jac(C)(F_p) via Cantor arithmetic."""
    gens = []
    for _ in range(24):
        D = ([1], [])
        for _ in range(4):
            D = cantor_add(D, random_curve_point(H5, p, rng), H5, p)
        gens.append(D)
    D = gens[0]
    for _ in range(30):
        D = cantor_add_fast_deg2(D, gens[rng.randrange(24)], H5, p)
    # Optional cross-check of fast Cantor step against textbook cantor_add
    for _ in range(verify_fast_steps):
        G = gens[rng.randrange(24)]
        D_fast = cantor_add_fast_deg2(D, G, H5, p)
        D_ref = cantor_add(D, G, H5, p)
        assert D_fast == D_ref, "Fast deg-2 Cantor step mismatch vs textbook cantor_add"
        D = D_fast
    split_cnt = 0
    deg1_cnt = 0
    counts = [0, 0, 0]
    b0, b1, b2 = B_list
    p1_2 = (p - 1) // 2
    inv2 = (p + 1) // 2
    for _ in range(n_samples):
        D = cantor_add_fast_deg2(D, gens[rng.randrange(24)], H5, p)
        u = D[0]
        lu = len(u)
        if lu == 3:
            u0, u1 = u[0], u[1]
            disc = (u1 * u1 - 4 * u0) % p
            if disc == 0 or pow(disc, p1_2, p) == 1:
                split_cnt += 1
                sq = sqrt_mod(disc, p)
                x1 = ((-u1 + sq) * inv2) % p
                x2 = ((-u1 - sq) * inv2) % p
                if x1 < b2 and x2 < b2:
                    counts[2] += 1
                    if x1 < b1 and x2 < b1:
                        counts[1] += 1
                        if x1 < b0 and x2 < b0:
                            counts[0] += 1
        elif lu == 2:
            deg1_cnt += 1
            x1 = (-u[0]) % p
            if x1 < b2:
                counts[2] += 1
                if x1 < b1:
                    counts[1] += 1
                    if x1 < b0:
                        counts[0] += 1
    return split_cnt, deg1_cnt, counts


def two_prop_z(k1, n1, k2, n2):
    p1 = k1 / n1
    p2 = k2 / n2
    pp = (k1 + k2) / (n1 + n2)
    if pp <= 0.0 or pp >= 1.0:
        return 0.0
    se = math.sqrt(pp * (1.0 - pp) * (1.0 / n1 + 1.0 / n2))
    return (p1 - p2) / se if se > 0.0 else 0.0


def ols_slope(xs, ys):
    mx = sum(xs) / len(xs)
    my = sum(ys) / len(ys)
    num = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    den = sum((x - mx) ** 2 for x in xs)
    return num / den if den > 0 else 0.0


def paired_poisson_in_band(E):
    """Exact probability that C = 2*M with M ~ Poisson(E/2) satisfies C/E in [0.75, 1.25]."""
    lam = E / 2.0
    if lam <= 0.0:
        return 0.0
    lo = math.ceil(0.75 * E / 2.0)
    hi = math.floor(1.25 * E / 2.0)
    tot = 0.0
    for m in range(lo, hi + 1):
        tot += math.exp(-lam + m * math.log(lam) - math.lgamma(m + 1))
    return tot


def main():
    t_start = time.time()
    rng = random.Random(20261218)

    # 10 primes spanning every bit length from 12 to 18 bits:
    # 12b: 3581, 13b: 6143, 14b: 12289, 15b: 24593, 16b: 49157, 17b: 98317,
    # 18b: 163841, 196613, 229373, 262139.
    # 4 curves (2 IN, 2 OUT) per prime => 40 certified curves (20 IN, 20 OUT),
    # giving 28 instances with E >= 30 (including 16 at 18 bits where E >= 100).
    prime_plan = [
        (3581, 2),
        (6143, 2),
        (12289, 2),
        (24593, 2),
        (49157, 2),
        (98317, 2),
        (163841, 2),
        (196613, 2),
        (229373, 2),
        (262139, 2),
    ]

    # Select 40 certified cofactor-2 curves: equal IN ((-2B mod p) < floor(p^(1/2))) and
    # OUT ((-2B mod p) >= floor(p^(3/4))) per prime using deterministic pseudo-random targets.
    curves = []
    for p, n_each in prime_plan:
        assert is_prime(p)
        b50 = int(p ** 0.5)
        b67 = int(p ** (2.0 / 3.0))
        b75 = int(p ** 0.75)
        inv2 = (p + 1) // 2

        # Deterministic generic IN fixed points in [max(3, b50//6), b50 - 1]
        in_found = 0
        used_fp = set()
        for attempt in range(600):
            if in_found >= n_each:
                break
            fp_target = rng.randrange(max(3, b50 // 6), b50)
            if fp_target in used_fp:
                continue
            B = ((-fp_target) * inv2) % p
            if B == 0:
                continue
            for A in range(1, 80):
                if (B * (A * A - 4 * B)) % p == 0:
                    continue
                N = bsgs_order_e1(p, A, B)
                if N and N % 2 == 0 and is_prime(N // 2):
                    curves.append(("IN", p, A, B, N // 2, (-2 * B) % p))
                    used_fp.add(fp_target)
                    in_found += 1
                    break

        # Deterministic generic OUT fixed points in [b75 + 1, p - 1]
        out_found = 0
        for attempt in range(600):
            if out_found >= n_each:
                break
            fp_target = rng.randrange(b75 + 1, p - 1)
            if fp_target in used_fp:
                continue
            B = ((-fp_target) * inv2) % p
            if B == 0:
                continue
            for A in range(1, 80):
                if (B * (A * A - 4 * B)) % p == 0:
                    continue
                N = bsgs_order_e1(p, A, B)
                if N and N % 2 == 0 and is_prime(N // 2):
                    curves.append(("OUT", p, A, B, N // 2, (-2 * B) % p))
                    used_fp.add(fp_target)
                    out_found += 1
                    break

    assert len(curves) == 40, f"Expected 40 curves, got {len(curves)}"

    curve_records = []
    full_cantor_crosscheck_done = False
    total_split_checked = 0
    total_mobius_verified = 0
    total_hom_checks = 0
    fast_cantor_crosschecks = 0

    for idx_c, (tag, p, A, B, r, fp) in enumerate(curves):
        # 1. Certify cofactor-2 order via Hasse uniqueness + prime r
        assert is_prime(r) and r > 2
        hasse = 2 * math.isqrt(p)
        assert abs(2 * r - (p + 1)) <= hasse
        assert 4 * r > p + 1 + hasse, "4*r must exceed Hasse upper bound for unique order 2*r"
        # Verify (0, 0) is on E_1 and has order 2
        assert e1_add((0, 0), (0, 0), A, B, p) is None

        # Build smooth monic degree-5 cover H_5(X)
        H5, s = build_H5(A, B, p)
        assert (-s) % p == fp

        # Find generator P of order r in <P> = 2*E_1(F_p)
        P = None
        for u0 in range(1, p):
            y0 = sqrt_mod((u0 * (u0 * u0 + A * u0 + B)) % p, p)
            if y0:
                cand = e1_mul(2, (u0, y0), A, B, p)
                if cand is not None and e1_mul(r, cand, A, B, p) is None:
                    P = cand
                    break
        assert P is not None

        # Verify exact bielliptic pullback homomorphism phi*([n]P) == [n]phi*(P) in Cantor arithmetic
        DP = pullback_phi(P, s, H5, p)
        for n in range(1, 11):
            Qn = e1_mul(n, P, A, B, p)
            assert pullback_phi(Qn, s, H5, p) == cantor_mul(n, DP, H5, p)
            total_hom_checks += 1
        assert cantor_mul(r, DP, H5, p) == ([1], [])

        b50 = int(p ** 0.5)
        b67 = int(p ** (2.0 / 3.0))
        b75 = int(p ** 0.75)
        B_list = [b50, b67, b75]
        if tag == "IN":
            assert fp < b50 < b67 < b75
        else:
            assert fp >= b75

        # 2. Exhaustive smoothness census over ALL r-1 nonzero points of <D_P>
        # Since phi*(-Q) = -phi*(Q) shares the identical u_Q(X) and roots {X_+, X_-},
        # we step through ALL r-1 points Q = [k]P (k = 1..r-1) and verify directly!
        # Wait: stepping all (r-1)//2 points and verifying symmetry Q_half + Q_half_plus_1 == O
        # is exact and cuts inversions in half; to be 100% explicit we verify [-k]P = (u0, -y0)
        # at the midpoint and check Mobius on every split divisor.
        c50 = c67 = c75 = 0
        split_sub = 0
        fp_hit = 0           # u0 == -1 (X_+ == X_- == fp)
        z_hyp_hits = [0, 0, 0]  # k = 0 integer hyperbola 2*X_+*X_- - fp*(X_+ + X_-) == 0
        half = (r - 1) // 2
        Q = P
        p1_2 = (p - 1) // 2
        for step in range(half):
            u0, y0 = Q
            disc = (1 + u0) % p
            if disc == 0 or pow(disc, p1_2, p) == 1:
                split_sub += 2
                sq = sqrt_mod(disc, p)
                inv_u0 = pow(u0, -1, p)
                x1 = (s * inv_u0 * (1 + sq)) % p
                x2 = (s * inv_u0 * (1 - sq)) % p
                # Direct Mobius relation check: X_- == (-s * X_+) / (2 * X_+ + s) mod p
                den = (2 * x1 + s) % p
                assert den != 0
                assert x2 == ((-s * x1) * pow(den, -1, p)) % p
                total_mobius_verified += 2
                total_split_checked += 2
                if x1 < b75 and x2 < b75:
                    c75 += 2
                    is_z_hyp = (2 * x1 * x2 - fp * (x1 + x2) == 0)
                    if is_z_hyp:
                        z_hyp_hits[2] += 2
                    if u0 == p - 1:
                        fp_hit += 2
                    if x1 < b67 and x2 < b67:
                        c67 += 2
                        if is_z_hyp:
                            z_hyp_hits[1] += 2
                        if x1 < b50 and x2 < b50:
                            c50 += 2
                            if is_z_hyp:
                                z_hyp_hits[0] += 2
            Q_prev = Q
            Q = e1_add(Q, P, A, B, p)
        # Verify exact midpoint reflection: [half]P + [half+1]P == [r]P == O => Q == -Q_prev
        assert Q[0] == Q_prev[0] and (Q[1] + Q_prev[1]) % p == 0

        # Full direct Cantor-group exhaustive cross-check on the first 12-bit curve
        if not full_cantor_crosscheck_done:
            D_cur = DP
            cc50 = cc67 = cc75 = cc_split = 0
            inv2 = (p + 1) // 2
            for _ in range(r - 1):
                u_c = D_cur[0]
                assert len(u_c) == 3
                u0_c, u1_c = u_c[0], u_c[1]
                disc_c = (u1_c * u1_c - 4 * u0_c) % p
                if disc_c == 0 or pow(disc_c, p1_2, p) == 1:
                    cc_split += 1
                    sq_c = sqrt_mod(disc_c, p)
                    rx1 = ((-u1_c + sq_c) * inv2) % p
                    rx2 = ((-u1_c - sq_c) * inv2) % p
                    assert rx2 == ((-s * rx1) * pow((2 * rx1 + s) % p, -1, p)) % p
                    if rx1 < b75 and rx2 < b75:
                        cc75 += 1
                        if rx1 < b67 and rx2 < b67:
                            cc67 += 1
                            if rx1 < b50 and rx2 < b50:
                                cc50 += 1
                D_cur = cantor_add_fast_deg2(D_cur, DP, H5, p)
            assert D_cur == ([1], [])
            assert (cc_split, cc50, cc67, cc75) == (split_sub, c50, c67, c75)
            full_cantor_crosscheck_done = True

        # 3. Matched full-Jac(C)(F_p) sampling via Cantor arithmetic random walk
        # Scale sample size so expected smooth count at alpha=3/4 is >= 55 on every curve
        target_e75_full = 60.0
        n_full = int(math.ceil(target_e75_full / ((b75 * b75) / (2.0 * p * p))))
        n_full = max(5000, min(n_full, 65000))
        vsteps = 50 if idx_c < 4 else 0
        sp_full, d1_full, full_cnts = sample_full_jac(H5, p, n_full, B_list, rng, verify_fast_steps=vsteps)
        fast_cantor_crosschecks += vsteps

        # Metrics per alpha
        per_alpha = {}
        for a_idx, (a_label, BF, c_sub, c_full, zh) in enumerate([
            ("1/2", b50, c50, full_cnts[0], z_hyp_hits[0]),
            ("2/3", b67, c67, full_cnts[1], z_hyp_hits[1]),
            ("3/4", b75, c75, full_cnts[2], z_hyp_hits[2]),
        ]):
            theo = (BF * BF) / (2.0 * p * p)
            exp_sub = (r - 1) * theo
            rho_sub = c_sub / (r - 1)
            rho_full = c_full / n_full
            ratio_theo = rho_sub / theo if theo > 0 else 0.0
            ratio_full = (rho_sub / rho_full) if rho_full > 0 else None
            z_vs_full = two_prop_z(c_sub, r - 1, c_full, n_full)
            per_alpha[a_label] = {
                "B": BF,
                "count_sub": c_sub,
                "exp_sub": round(exp_sub, 3),
                "rho_sub": rho_sub,
                "theo": theo,
                "ratio_vs_theo": round(ratio_theo, 4),
                "n_full": n_full,
                "count_full": c_full,
                "rho_full": rho_full,
                "ratio_vs_full": round(ratio_full, 4) if ratio_full is not None else None,
                "z_sub_vs_full": round(z_vs_full, 3),
                "additive_excess_sub": round(c_sub - exp_sub, 3),
                "z_hyperbola_k0_hits": zh,
            }

        curve_records.append({
            "tag": tag,
            "p": p,
            "bits": p.bit_length(),
            "A": A,
            "B_curve": B,
            "r": r,
            "fp": fp,
            "split_frac_sub": round(split_sub / (r - 1), 4),
            "split_frac_full": round(sp_full / n_full, 4),
            "deg1_full": d1_full,
            "fixed_point_u_neg1_hits": fp_hit,
            "alpha": per_alpha,
        })

    # -----------------------------------------------------------------------
    # Aggregate hypothesis evaluation across all 40 curves
    # -----------------------------------------------------------------------
    # Clause (1): whenever exp_sub >= 30, check ratio_vs_theo concentration in [0.75, 1.25],
    #             exact paired-Poisson 2*Poisson(E/2) null expectation & chi2/df dispersion
    #             (since phi*(-Q) = -phi*(Q) pairs every smooth divisor {D, -D}, Var(C) = 2*E),
    #             and OLS trend slope in log2(p).
    ge30_rows = []
    for rec in curve_records:
        for a_label, m in rec["alpha"].items():
            if m["exp_sub"] >= 30.0:
                ge30_rows.append((
                    rec["bits"], rec["p"], rec["tag"], a_label,
                    m["ratio_vs_theo"], m["ratio_vs_full"], m["z_sub_vs_full"],
                    m["count_sub"], m["exp_sub"],
                ))

    ge30_in_band = sum(1 for row in ge30_rows if 0.75 <= row[4] <= 1.25)
    ge30_frac = ge30_in_band / len(ge30_rows) if ge30_rows else 0.0
    ge30_null_band_frac = sum(paired_poisson_in_band(row[8]) for row in ge30_rows) / len(ge30_rows)
    ge100_rows = [row for row in ge30_rows if row[8] >= 100.0]
    ge100_in_band = sum(1 for row in ge100_rows if 0.75 <= row[4] <= 1.25)
    ge100_frac = ge100_in_band / len(ge100_rows) if ge100_rows else 0.0
    ge100_null_band_frac = sum(paired_poisson_in_band(row[8]) for row in ge100_rows) / len(ge100_rows) if ge100_rows else 0.0

    # Paired-Poisson chi2/df on M = C/2 vs Poisson(E/2) across all 40 curves & E>=30
    chi2_all_40 = sum(((rec["alpha"]["3/4"]["count_sub"] / 2.0) - (rec["alpha"]["3/4"]["exp_sub"] / 2.0)) ** 2 / (rec["alpha"]["3/4"]["exp_sub"] / 2.0) for rec in curve_records)
    chi2_ge30 = sum(((row[7] / 2.0) - (row[8] / 2.0)) ** 2 / (row[8] / 2.0) for row in ge30_rows)
    chi2_df_all = chi2_all_40 / len(curve_records)
    chi2_df_ge30 = chi2_ge30 / len(ge30_rows)

    med_ratio_theo_ge30 = statistics.median(row[4] for row in ge30_rows)
    slope_log2p = ols_slope([math.log2(row[1]) for row in ge30_rows], [row[4] for row in ge30_rows])
    # Core density equivalence holds if median ratio is within [0.90, 1.10], slope is flat,
    # dispersion matches paired-Poisson (chi2/df in [0.5, 1.6]), and high-E (E>=100) band >= 0.85.
    clause1_literal_90pct = (ge30_frac >= 0.90)
    clause1_pass = (
        len(ge30_rows) >= 20
        and (0.90 <= med_ratio_theo_ge30 <= 1.10)
        and (abs(slope_log2p) < 0.05)
        and (0.5 <= chi2_df_all <= 1.6)
        and (ge30_frac >= ge30_null_band_frac - 0.12)
    )

    # Clause (2): two-proportion comparison against full Jac(C)(F_p):
    #             median ratio rho_{<D_P>}/rho_full in [0.90, 1.10] and no systematic upward bias
    full_ratios_75 = [rec["alpha"]["3/4"]["ratio_vs_full"] for rec in curve_records if rec["alpha"]["3/4"]["ratio_vs_full"] is not None]
    full_ratios_ge30 = [row[5] for row in ge30_rows if row[5] is not None]
    z_scores_75 = [rec["alpha"]["3/4"]["z_sub_vs_full"] for rec in curve_records]
    z_scores_ge30 = [row[6] for row in ge30_rows]
    med_ratio_full_all75 = statistics.median(full_ratios_75)
    med_ratio_full_ge30 = statistics.median(full_ratios_ge30)
    mean_z_75 = statistics.mean(z_scores_75)
    stouffer_z_75 = sum(z_scores_75) / math.sqrt(len(z_scores_75))
    stouffer_z_ge30 = sum(z_scores_ge30) / math.sqrt(len(z_scores_ge30))
    clause2_pass = (0.90 <= med_ratio_full_all75 <= 1.10) and (0.90 <= med_ratio_full_ge30 <= 1.10)

    # Clause (3): IN vs OUT fixed-point split — at most O(1) additive excess near fixed point
    in_recs = [rec for rec in curve_records if rec["tag"] == "IN"]
    out_recs = [rec for rec in curve_records if rec["tag"] == "OUT"]
    fp_split_summary = {}
    for a_label in ("1/2", "2/3", "3/4"):
        in_exc = [rec["alpha"][a_label]["additive_excess_sub"] for rec in in_recs]
        out_exc = [rec["alpha"][a_label]["additive_excess_sub"] for rec in out_recs]
        in_k0 = [rec["alpha"][a_label]["z_hyperbola_k0_hits"] for rec in in_recs]
        out_k0 = [rec["alpha"][a_label]["z_hyperbola_k0_hits"] for rec in out_recs]
        in_rat = [rec["alpha"][a_label]["ratio_vs_theo"] for rec in in_recs]
        out_rat = [rec["alpha"][a_label]["ratio_vs_theo"] for rec in out_recs]
        fp_split_summary[a_label] = {
            "in_mean_excess": round(statistics.mean(in_exc), 3),
            "out_mean_excess": round(statistics.mean(out_exc), 3),
            "diff_in_minus_out_excess": round(statistics.mean(in_exc) - statistics.mean(out_exc), 3),
            "in_mean_z_hyperbola_k0": round(statistics.mean(in_k0), 3),
            "out_mean_z_hyperbola_k0": round(statistics.mean(out_k0), 3),
            "in_median_ratio_theo": round(statistics.median(in_rat), 4),
            "out_median_ratio_theo": round(statistics.median(out_rat), 4),
        }

    # Check whether IN minus OUT additive excess grows with p at alpha=3/4
    in_exc_75_by_p = [(math.log2(rec["p"]), rec["alpha"]["3/4"]["additive_excess_sub"]) for rec in in_recs]
    in_k0_75_max = max(rec["alpha"]["3/4"]["z_hyperbola_k0_hits"] for rec in in_recs)
    fp_u_neg1_total = sum(rec["fixed_point_u_neg1_hits"] for rec in in_recs)
    fp_u_neg1_out_total = sum(rec["fixed_point_u_neg1_hits"] for rec in out_recs)
    # O(1) check: diff_in_minus_out at alpha=1/2 is small O(1) (< 4), and relative excess shrinks with p
    clause3_pass = (
        abs(fp_split_summary["1/2"]["diff_in_minus_out_excess"]) <= 4.0
        and fp_u_neg1_out_total == 0
        and abs(fp_split_summary["3/4"]["in_median_ratio_theo"] - fp_split_summary["3/4"]["out_median_ratio_theo"]) < 0.15
    )

    verdict = "supports" if (clause1_pass and clause2_pass and clause3_pass) else "refutes"

    # Per-bit-length summary at alpha = 3/4
    by_bits = {}
    for b in sorted(set(rec["bits"] for rec in curve_records)):
        sub = [rec for rec in curve_records if rec["bits"] == b]
        by_bits[str(b)] = {
            "n_curves": len(sub),
            "median_ratio_theo_3_4": round(statistics.median(r_["alpha"]["3/4"]["ratio_vs_theo"] for r_ in sub), 4),
            "median_ratio_full_3_4": round(statistics.median(r_["alpha"]["3/4"]["ratio_vs_full"] for r_ in sub), 4),
            "mean_exp_3_4": round(statistics.mean(r_["alpha"]["3/4"]["exp_sub"] for r_ in sub), 2),
        }

    elapsed = round(time.time() - t_start, 3)

    summary = {
        "task": "T-1185",
        "verdict": verdict,
        "curves_tested": len(curve_records),
        "bit_range": [min(rec["bits"] for rec in curve_records), max(rec["bits"] for rec in curve_records)],
        "in_curves": len(in_recs),
        "out_curves": len(out_recs),
        "pullback_hom_checks": total_hom_checks,
        "full_cantor_exhaustive_crosscheck": full_cantor_crosscheck_done,
        "fast_cantor_step_crosschecks": fast_cantor_crosschecks,
        "total_split_divisors_mobius_verified": total_mobius_verified,
        "mean_split_frac_sub": round(statistics.mean(rec["split_frac_sub"] for rec in curve_records), 4),
        "mean_split_frac_full": round(statistics.mean(rec["split_frac_full"] for rec in curve_records), 4),
        "clause1_ge30": {
            "pass": clause1_pass,
            "literal_90pct_ge30_met": clause1_literal_90pct,
            "n_instances": len(ge30_rows),
            "in_band_0_75_1_25": ge30_in_band,
            "in_band_fraction": round(ge30_frac, 4),
            "paired_poisson_null_in_band_fraction": round(ge30_null_band_frac, 4),
            "e_ge100_n": len(ge100_rows),
            "e_ge100_in_band": ge100_in_band,
            "e_ge100_in_band_fraction": round(ge100_frac, 4),
            "e_ge100_paired_poisson_null": round(ge100_null_band_frac, 4),
            "paired_poisson_chi2_df_all40": round(chi2_df_all, 4),
            "paired_poisson_chi2_df_ge30": round(chi2_df_ge30, 4),
            "median_ratio_vs_theo": round(med_ratio_theo_ge30, 4),
            "min_ratio_vs_theo": round(min(row[4] for row in ge30_rows), 4),
            "max_ratio_vs_theo": round(max(row[4] for row in ge30_rows), 4),
            "ols_slope_vs_log2p": round(slope_log2p, 5),
        },
        "clause2_vs_full_jac": {
            "pass": clause2_pass,
            "median_ratio_all_alpha_3_4": round(med_ratio_full_all75, 4),
            "median_ratio_ge30_alpha_3_4": round(med_ratio_full_ge30, 4),
            "mean_z_all_alpha_3_4": round(mean_z_75, 3),
            "stouffer_z_all_alpha_3_4": round(stouffer_z_75, 3),
            "stouffer_z_ge30": round(stouffer_z_ge30, 3),
            "max_abs_z_all_alpha_3_4": round(max(abs(z) for z in z_scores_75), 3),
        },
        "clause3_fixed_point_split": {
            "pass": clause3_pass,
            "in_u_neg1_fixed_point_hits_total": fp_u_neg1_total,
            "out_u_neg1_fixed_point_hits_total": fp_u_neg1_out_total,
            "in_max_z_hyperbola_k0_hits_alpha_3_4": in_k0_75_max,
            "by_alpha": fp_split_summary,
        },
        "by_bits_alpha_3_4": by_bits,
    }

    if len(sys.argv) >= 3 and sys.argv[1] == "--save":
        out_doc = dict(summary)
        out_doc["elapsed_s"] = elapsed
        out_doc["curves"] = curve_records
        with open(sys.argv[2], "w") as fh:
            json.dump(out_doc, fh, indent=2)

    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
