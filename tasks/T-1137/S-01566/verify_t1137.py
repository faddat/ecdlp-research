#!/usr/bin/env python3
"""
Independent verifier for T-1137 (subtask of T-1113 / R20.3):
Explicit extension-field genus-g covers and real smooth-factor-base relation-collection
measurements with verified discrete-log recovery [k]P == Q.

Pure Python 3 stdlib (zero third-party dependencies).

Constructs and certifies 7 explicit extension-field elliptic curves and genus-g Weil-restriction covers:
  - Family A (n=2, g=2): C_2 / F_q (monic deg-5 hyperelliptic) -> E_2 / F_{q^2}
      * 16-bit: q=367,  r=33829   (cof=4)
      * 20-bit: q=1451, r=525839  (cof=4)
      * 24-bit: q=5801, r=8415439 (cof=4)
  - Family B (n=3, g=3): C_3 / F_q (monic deg-7 hyperelliptic) -> E_3 / F_{q^3}
      * 16-bit: q=53,   r=37363   (cof=4)
      * 20-bit: q=137,  r=642701  (cof=4)
      * 24-bit: q=337,  r=9567661 (cof=4)
  - Family C (n=4 tower, g=2 over F_{q0^2}): C_2 / F_{23^2} -> E_4 / F_{23^4}
      * 16-bit: q0=23 (|F_{q0^2}|=529), r=35069 (cof=8)

For every instance:
  1. Verifies primality of r, [r]P == O, P != O on E(F_{q^n}), and explicit pullback
     homomorphism psi([k]P) == [k]psi(P) into Jac(C)(F_base) with [r]psi(P) == 0.
  2. Runs a fixed-sample smoothness census on actual curve points (comparing measured
     full-splitting and smooth/SLP/DLP yields against exact combinatorial predictions).
  3. Runs real Gaudry (plain) and Gaudry-Theriault (double-large-prime, exact sparse LP
     elimination) index calculus on Jac(C)(F_base), solves the sparse linear system mod r,
     recovers the discrete log k, and verifies [k]P == Q directly on E(F_{q^n}).
  4. Compares measured work ratios against Pollard rho sqrt(pi*r/2) and proved asymptotic
     exponents (plain 2g/((g+1)n), DLP (2-2/g)/n), with zero o(sqrt(r)) prime-field claims.
"""

import json
import math
import os
import random
import sys
import time


# ---------------------------------------------------------------------------
# 1. Primality & Prime-Field Polynomial / Cantor Arithmetic
# ---------------------------------------------------------------------------

def is_prime(n: int) -> bool:
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n == p:
            return True
        if n % p == 0:
            return False
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23):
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


def p_trim(a):
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return a


def p_add(a, b, q):
    n = max(len(a), len(b))
    return p_trim([((a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0)) % q for i in range(n)])


def p_sub(a, b, q):
    n = max(len(a), len(b))
    return p_trim([((a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0)) % q for i in range(n)])


def p_mul(a, b, q):
    res = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai == 0:
            continue
        for j, bj in enumerate(b):
            res[i + j] = (res[i + j] + ai * bj) % q
    return p_trim(res)


def p_divmod(a, b, q):
    a = list(a)
    p_trim(a)
    p_trim(b)
    db = len(b) - 1
    inv_lb = pow(b[-1], q - 2, q)
    if len(a) - 1 < db:
        return [0], a
    quo = [0] * (len(a) - db)
    while len(a) - 1 >= db and not (len(a) == 1 and a[0] == 0):
        sh = len(a) - 1 - db
        cf = (a[-1] * inv_lb) % q
        quo[sh] = cf
        for i in range(db + 1):
            a[sh + i] = (a[sh + i] - cf * b[i]) % q
        p_trim(a)
    return p_trim(quo), a


def p_mod(a, b, q):
    return p_divmod(a, b, q)[1]


def p_monic(a, q):
    a = list(a)
    p_trim(a)
    if len(a) == 1 and a[0] == 0:
        return a
    inv = pow(a[-1], q - 2, q)
    return [(c * inv) % q for c in a]


def p_xgcd(a, b, q):
    r0, r1 = list(a), list(b)
    p_trim(r0)
    p_trim(r1)
    s0, s1 = [1], [0]
    t0, t1 = [0], [1]
    while not (len(r1) == 1 and r1[0] == 0):
        quo, rem = p_divmod(r0, r1, q)
        r0, r1 = r1, rem
        s0, s1 = s1, p_sub(s0, p_mul(quo, s1, q), q)
        t0, t1 = t1, p_sub(t0, p_mul(quo, t1, q), q)
    if len(r0) == 1 and r0[0] == 0:
        return [0], [0], [0]
    inv = pow(r0[-1], q - 2, q)
    return [(c * inv) % q for c in r0], [(c * inv) % q for c in s0], [(c * inv) % q for c in t0]


def p_powmod(base, exp, mod, q):
    res = [1]
    b = p_mod(base, mod, q)
    while exp > 0:
        if exp & 1:
            res = p_mod(p_mul(res, b, q), mod, q)
        b = p_mod(p_mul(b, b, q), mod, q)
        exp >>= 1
    return res


def p_eval(a, x, q):
    res = 0
    for c in reversed(a):
        res = (res * x + c) % q
    return res


def sqrt_mod_q(val, q):
    val %= q
    if val == 0:
        return 0
    if pow(val, (q - 1) // 2, q) != 1:
        return None
    m = q - 1
    s = 0
    while m % 2 == 0:
        m //= 2
        s += 1
    if s == 1:
        return pow(val, (q + 1) // 4, q)
    z = 2
    while pow(z, (q - 1) // 2, q) != q - 1:
        z += 1
    c = pow(z, m, q)
    x = pow(val, (m + 1) // 2, q)
    t = pow(val, m, q)
    M = s
    while t != 1:
        i = 1
        tmp = (t * t) % q
        while tmp != 1:
            tmp = (tmp * tmp) % q
            i += 1
        b_ts = pow(c, 1 << (M - i - 1), q)
        x = (x * b_ts) % q
        c = (b_ts * b_ts) % q
        t = (t * c) % q
        M = i
    return x


def cantor_reduce(u, v, f, g, q):
    u = list(u)
    v = list(v)
    while len(u) - 1 > g:
        u_new, rem = p_divmod(p_sub(f, p_mul(v, v, q), q), u, q)
        assert rem == [0]
        u = p_monic(u_new, q)
        v = p_mod([(-c) % q for c in v], u, q)
    return p_monic(u, q), p_mod(v, u, q)


def cantor_add(D1, D2, f, g, q):
    u1, v1 = D1
    u2, v2 = D2
    d1, e1, e2 = p_xgcd(u1, u2, q)
    d, c1, c2 = p_xgcd(d1, p_add(v1, v2, q), q)
    s1 = p_mul(c1, e1, q)
    s2 = p_mul(c1, e2, q)
    s3 = c2
    u = p_divmod(p_mul(u1, u2, q), p_mul(d, d, q), q)[0]
    v_num = p_add(
        p_add(p_mul(p_mul(s1, u1, q), v2, q), p_mul(p_mul(s2, u2, q), v1, q), q),
        p_mul(s3, p_add(p_mul(v1, v2, q), f, q), q),
        q,
    )
    v, rem = p_divmod(v_num, d, q)
    assert rem == [0]
    u = p_monic(u, q)
    return cantor_reduce(u, p_mod(v, u, q), f, g, q)


def cantor_mul(k, D, f, g, q):
    res = ([1], [0])
    base = D
    while k > 0:
        if k & 1:
            res = cantor_add(res, base, f, g, q)
        base = cantor_add(base, base, f, g, q)
        k >>= 1
    return res


def split_roots_deg2_3(u, q):
    """Return list of F_q-roots (with multiplicity) if monic u (deg <= 3) splits completely over F_q, else None."""
    d = len(u) - 1
    if d == 0:
        return []
    if d == 1:
        return [(-u[0]) % q]
    if d == 2:
        disc = (u[1] * u[1] - 4 * u[0]) % q
        sq = sqrt_mod_q(disc, q)
        if sq is None:
            return None
        inv2 = pow(2, q - 2, q)
        return [((-u[1] + sq) * inv2) % q, ((-u[1] - sq) * inv2) % q]
    # d == 3
    up = [(i * u[i]) % q for i in range(1, len(u))]
    g_rep = p_xgcd(u, up, q)[0]
    if len(g_rep) > 1:
        r1 = split_roots_deg2_3(g_rep, q)
        if r1 is None:
            return None
        r2 = split_roots_deg2_3(p_divmod(u, g_rep, q)[0], q)
        if r2 is None:
            return None
        return r1 + r2
    if p_powmod([0, 1], q, u, q) != [0, 1]:
        return None
    a_sh = 0
    while True:
        a_sh = (a_sh + 1) % q
        pw = p_sub(p_powmod([a_sh, 1], (q - 1) // 2, u, q), [1], q)
        fac = p_xgcd(pw, u, q)[0]
        if 1 < len(fac) < len(u):
            return split_roots_deg2_3(fac, q) + split_roots_deg2_3(p_divmod(u, fac, q)[0], q)


# ---------------------------------------------------------------------------
# 2. Sparse Linear Algebra & Index Calculus Engine (Plain + Exact DLP)
# ---------------------------------------------------------------------------

def add_row_scaled(dst, src, scale, r):
    for k, v in src.items():
        nv = (dst.get(k, 0) + scale * v) % r
        if nv == 0:
            dst.pop(k, None)
        else:
            dst[k] = nv


def solve_sparse_kernel_mod_r(rows, r):
    pivots = {}
    pivot_ops = 0
    for ri, row in enumerate(rows):
        cur = {c: v % r for c, v in row.items() if v % r != 0}
        combo = {ri: 1}
        while cur:
            pc = min(cur.keys())
            if pc in pivots:
                prow, pcombo = pivots[pc]
                fac = cur[pc]
                for k, v in prow.items():
                    nv = (cur.get(k, 0) - fac * v) % r
                    if nv == 0:
                        cur.pop(k, None)
                    else:
                        cur[k] = nv
                    pivot_ops += 1
                for k, v in pcombo.items():
                    nv = (combo.get(k, 0) - fac * v) % r
                    if nv == 0:
                        combo.pop(k, None)
                    else:
                        combo[k] = nv
            else:
                inv_v = pow(cur[pc], r - 2, r)
                cur = {k: (v * inv_v) % r for k, v in cur.items()}
                combo = {k: (v * inv_v) % r for k, v in combo.items()}
                pivots[pc] = (cur, combo)
                break
        else:
            return combo, pivot_ops
    return None, pivot_ops


def run_smoothness_census(h_poly, g, q, r, DP, DQ, B_plain, B_dlp, samples, seed):
    """Measure exact smoothness / SLP / DLP yields on actual curve divisors."""
    rng = random.Random(seed)
    all_x_pts = []
    for x in range(q):
        val = p_eval(h_poly, x, q)
        if val != 0:
            y = sqrt_mod_q(val, q)
            if y is not None:
                all_x_pts.append((x, min(y, q - y)))
    Bmax = len(all_x_pts)
    all_set = {x for x, _ in all_x_pts}
    fb_plain = {x for x, _ in all_x_pts[:min(B_plain, Bmax)]}
    fb_dlp = {x for x, _ in all_x_pts[:min(B_dlp, Bmax)]}

    W = 32
    steps = []
    for _ in range(W):
        sa = rng.randrange(1, r)
        sb = rng.randrange(1, r)
        steps.append(cantor_add(cantor_mul(sa, DP, h_poly, g, q), cantor_mul(sb, DQ, h_poly, g, q), h_poly, g, q))
    cur_D = cantor_add(
        cantor_mul(rng.randrange(1, r), DP, h_poly, g, q),
        cantor_mul(rng.randrange(1, r), DQ, h_poly, g, q),
        h_poly, g, q,
    )

    fq_split = 0
    smooth_plain = 0
    dlp_full = 0
    dlp_slp = 0
    dlp_dlp = 0
    for _ in range(samples):
        cur_D = cantor_add(cur_D, steps[rng.randrange(W)], h_poly, g, q)
        u_cur, _ = cur_D
        if len(u_cur) <= 1:
            continue
        rts = split_roots_deg2_3(u_cur, q)
        if rts is None:
            continue
        fq_split += 1
        lp_p = sum(1 for x in rts if x in all_set and x not in fb_plain)
        if lp_p == 0:
            smooth_plain += 1
        lp_d = sum(1 for x in rts if x in all_set and x not in fb_dlp)
        if lp_d == 0:
            dlp_full += 1
        elif lp_d == 1:
            dlp_slp += 1
        elif lp_d == 2:
            dlp_dlp += 1

    # Theoretical asymptotic splitting/smoothness densities:
    # P(full F_q-split) ~ 1 / g!
    # P(smooth over B conjugate pairs out of Bmax) ~ (B / Bmax)^g / g!
    g_fact = math.factorial(g)
    Bp = min(B_plain, Bmax)
    Bd = min(B_dlp, Bmax)
    return {
        "samples": samples,
        "Bmax": Bmax,
        "B_plain": Bp,
        "B_dlp": Bd,
        "fq_split_count": fq_split,
        "fq_split_rate": round(fq_split / samples, 5),
        "theory_split_rate": round(1.0 / g_fact, 5),
        "plain_smooth_count": smooth_plain,
        "plain_smooth_rate": round(smooth_plain / samples, 5),
        "theory_plain_smooth_rate": round(((Bp / Bmax) ** g) / g_fact, 5),
        "dlp_full_count": dlp_full,
        "dlp_slp_count": dlp_slp,
        "dlp_dlp_count": dlp_dlp,
        "dlp_usable_rate": round((dlp_full + dlp_slp + dlp_dlp) / samples, 5),
    }


def index_calculus_fq(h_poly, g, q, r, DP, DQ, B_target, mode, seed):
    """Real Gaudry (plain) or Gaudry-Theriault (DLP) index calculus over F_q."""
    t0 = time.time()
    rng = random.Random(seed)
    all_x_pts = []
    for x in range(q):
        val = p_eval(h_poly, x, q)
        if val != 0:
            y = sqrt_mod_q(val, q)
            if y is not None:
                all_x_pts.append((x, min(y, q - y)))
    Bmax = len(all_x_pts)
    B = min(B_target, Bmax)
    fb_map = {x: (idx, y) for idx, (x, y) in enumerate(all_x_pts[:B])}
    all_map = {x: y for x, y in all_x_pts}

    W = 32
    steps = []
    for _ in range(W):
        sa = rng.randrange(1, r)
        sb = rng.randrange(1, r)
        steps.append((sa, sb, cantor_add(cantor_mul(sa, DP, h_poly, g, q), cantor_mul(sb, DQ, h_poly, g, q), h_poly, g, q)))
    cur_a = rng.randrange(1, r)
    cur_b = rng.randrange(1, r)
    cur_D = cantor_add(cantor_mul(cur_a, DP, h_poly, g, q), cantor_mul(cur_b, DQ, h_poly, g, q), h_poly, g, q)

    lp_pivots = {}
    rels_rows = []
    rels_ab = []
    seen_div = set()
    walk_steps = 0
    fq_split = 0
    n_full = 0
    n_slp = 0
    n_dlp = 0
    n_cycles = 0
    empty_fb_cycles = 0

    while len(rels_rows) < B + 3:
        sa, sb, sD = steps[rng.randrange(W)]
        cur_a = (cur_a + sa) % r
        cur_b = (cur_b + sb) % r
        cur_D = cantor_add(cur_D, sD, h_poly, g, q)
        walk_steps += 1
        u_cur, v_cur = cur_D
        if len(u_cur) <= 1:
            continue
        rts = split_roots_deg2_3(u_cur, q)
        if rts is None:
            continue
        fq_split += 1
        key = (tuple(u_cur), tuple(v_cur))
        if key in seen_div:
            continue
        seen_div.add(key)

        fb_row = {}
        lp_dict = {}
        for x in rts:
            if x not in all_map:
                continue  # 2-torsion point -> 0 mod odd prime r
            y_can = all_map[x]
            y_val = p_eval(v_cur, x, q)
            sgn = 1 if y_val == y_can else -1
            if x in fb_map:
                col = fb_map[x][0]
                fb_row[col] = (fb_row.get(col, 0) + sgn) % r
                if fb_row[col] == 0:
                    del fb_row[col]
            else:
                lp_dict[x] = (lp_dict.get(x, 0) + sgn) % r
                if lp_dict[x] == 0:
                    del lp_dict[x]

        k_lp = len(lp_dict)
        if k_lp == 0:
            n_full += 1
            rels_rows.append(fb_row)
            rels_ab.append((cur_a, cur_b))
        elif mode == "dlp" and k_lp in (1, 2):
            if k_lp == 1:
                n_slp += 1
            else:
                n_dlp += 1
            ca, cb = cur_a, cur_b
            while lp_dict:
                lp = min(lp_dict.keys())
                if lp in lp_pivots:
                    p_lp, p_fb, p_a, p_b = lp_pivots[lp]
                    sc = (-lp_dict[lp]) % r
                    add_row_scaled(lp_dict, p_lp, sc, r)
                    add_row_scaled(fb_row, p_fb, sc, r)
                    ca = (ca + sc * p_a) % r
                    cb = (cb + sc * p_b) % r
                else:
                    inv_v = pow(lp_dict[lp], r - 2, r)
                    lp_dict = {k: (v * inv_v) % r for k, v in lp_dict.items()}
                    fb_row = {k: (v * inv_v) % r for k, v in fb_row.items()}
                    lp_pivots[lp] = (lp_dict, fb_row, (ca * inv_v) % r, (cb * inv_v) % r)
                    break
            else:
                n_cycles += 1
                if not fb_row:
                    empty_fb_cycles += 1
                rels_rows.append(fb_row)
                rels_ab.append((ca, cb))

    ker, la_ops = solve_sparse_kernel_mod_r(rels_rows, r)
    assert ker is not None
    A_sum = sum(c * rels_ab[i][0] for i, c in ker.items()) % r
    B_sum = sum(c * rels_ab[i][1] for i, c in ker.items()) % r
    assert B_sum != 0
    k_rec = (-A_sum * pow(B_sum, r - 2, r)) % r
    return {
        "mode": mode if B < Bmax else "plain_full_fb",
        "B": B,
        "Bmax": Bmax,
        "walk_steps": walk_steps,
        "fq_split": fq_split,
        "full_rels": n_full,
        "slp_partials": n_slp,
        "dlp_partials": n_dlp,
        "lp_cycles": n_cycles,
        "empty_fb_cycles": empty_fb_cycles,
        "matrix_rows": len(rels_rows),
        "la_pivot_ops": la_ops,
        "recovered_k": k_rec,
        "elapsed_s": round(time.time() - t0, 3),
    }


# ---------------------------------------------------------------------------
# 3. Family A: Explicit n=2, g=2 Weil-Restriction Cover (C_2/F_q -> E_2/F_{q^2})
# ---------------------------------------------------------------------------

def build_n2_g2(q, d, c5_in, c4_in, N, r, secret_k):
    assert is_prime(q) and is_prime(r) and N % r == 0
    assert pow(d, (q - 1) // 2, q) == q - 1

    c6 = 1
    c3 = (-(c6 * (1 + pow(d, 3, q)) + c5_in * (1 + d * d) + c4_in * (1 + d))) % q
    fp1 = (6 * c6 + c5_in * (5 + d * d) + c4_in * (4 + 2 * d) + 3 * c3) % q
    inv_fp = pow(fp1, q - 2, q)
    c6, c5, c4, c3 = [(c * inv_fp) % q for c in (c6, c5_in, c4_in, c3)]
    f6 = [(c6 * pow(d, 3, q)) % q, (c5 * d * d) % q, (c4 * d) % q, c3, c4, c5, c6]
    assert p_eval(f6, 1, q) == 0
    h5 = [0]
    tp1 = [1]
    for j in range(7):
        h5 = p_add(h5, [0] * (6 - j) + [(f6[j] * c) % q for c in tp1], q)
        tp1 = p_mul(tp1, [1, 1], q)
    assert len(h5) == 6 and h5[-1] == 1

    def add2(u, v): return ((u[0] + v[0]) % q, (u[1] + v[1]) % q)
    def sub2(u, v): return ((u[0] - v[0]) % q, (u[1] - v[1]) % q)
    def mul2(u, v): return ((u[0] * v[0] + d * u[1] * v[1]) % q, (u[0] * v[1] + u[1] * v[0]) % q)
    def pow2(u, e):
        res = (1, 0)
        base = u
        while e > 0:
            if e & 1:
                res = mul2(res, base)
            base = mul2(base, base)
            e >>= 1
        return res
    def inv2(u):
        norm = (u[0] * u[0] - d * u[1] * u[1]) % q
        inv_n = pow(norm, q - 2, q)
        return ((u[0] * inv_n) % q, ((-u[1]) * inv_n) % q)
    def frob2(u): return (u[0], (-u[1]) % q)
    def is_sq2(u): return u == (0, 0) or pow((u[0] * u[0] - d * u[1] * u[1]) % q, (q - 1) // 2, q) == 1
    def sqrt2(u):
        if u == (0, 0):
            return (0, 0)
        if not is_sq2(u):
            return None
        m = q * q - 1
        s = 0
        while m % 2 == 0:
            m //= 2
            s += 1
        z = (1, 1)
        while is_sq2(z):
            z = ((z[0] + 1) % q, (z[1] + 2) % q)
        c = pow2(z, m)
        x = pow2(u, (m + 1) // 2)
        t = pow2(u, m)
        M = s
        while t != (1, 0):
            i = 1
            tmp = mul2(t, t)
            while tmp != (1, 0):
                tmp = mul2(tmp, tmp)
                i += 1
            b_ts = pow2(c, 1 << (M - i - 1))
            x = mul2(x, b_ts)
            c = mul2(b_ts, b_ts)
            t = mul2(t, c)
            M = i
        return x

    g3 = (c6, 0)
    g2 = (c5, 0)
    g1 = ((c4 - 3 * d * c6) % q, 0)
    g0 = ((c3 - 2 * d * c5) % q, 0)
    s0 = (0, (-2) % q)
    inv_d = (pow(d, q - 2, q), 0)
    gs = add2(add2(mul2(g3, pow2(s0, 3)), mul2(g2, pow2(s0, 2))), add2(mul2(g1, s0), g0))
    gps = add2(add2(mul2((3 * c6 % q, 0), pow2(s0, 2)), mul2((2 * c5 % q, 0), s0)), g1)
    gpps2 = add2(mul2((3 * c6 % q, 0), s0), g2)
    k3 = mul2(inv_d, gs)
    k2 = mul2(inv_d, gps)
    k1 = mul2(inv_d, gpps2)
    k0 = mul2(inv_d, g3)
    inv3_q = (pow(3, q - 2, q), 0)
    k2_3 = mul2(k2, inv3_q)
    k2_sq = mul2(k2, k2)
    k1k3 = mul2(k1, k3)
    A_W = sub2(k1k3, mul2(k2_sq, inv3_q))
    inv27 = (pow(27, q - 2, q), 0)
    B_W = add2(
        sub2(mul2((2, 0), mul2(mul2(k2_sq, k2), inv27)), mul2(mul2(k1k3, k2), inv3_q)),
        mul2(k0, mul2(k3, k3)),
    )

    def ec_add(P1, P2):
        if P1 is None:
            return P2
        if P2 is None:
            return P1
        x1, y1 = P1
        x2, y2 = P2
        if x1 == x2:
            if y1 == sub2((0, 0), y2):
                return None
            lam = mul2(add2(mul2((3, 0), mul2(x1, x1)), A_W), inv2(mul2((2, 0), y1)))
        else:
            lam = mul2(sub2(y2, y1), inv2(sub2(x2, x1)))
        x3 = sub2(sub2(mul2(lam, lam), x1), x2)
        return (x3, sub2(mul2(lam, sub2(x1, x3)), y1))

    def ec_mul(k, P):
        res = None
        base = P
        while k > 0:
            if k & 1:
                res = ec_add(res, base)
            base = ec_add(base, base)
            k >>= 1
        return res

    def p2_mul(pa, pb):
        res = [(0, 0)] * (len(pa) + len(pb) - 1)
        for i, ai in enumerate(pa):
            for j, bj in enumerate(pb):
                res[i + j] = add2(res[i + j], mul2(ai, bj))
        return res
    def p2_add(pa, pb):
        n = max(len(pa), len(pb))
        return [add2(pa[i] if i < len(pa) else (0, 0), pb[i] if i < len(pb) else (0, 0)) for i in range(n)]
    def p2_sub(pa, pb):
        n = max(len(pa), len(pb))
        return [sub2(pa[i] if i < len(pa) else (0, 0), pb[i] if i < len(pb) else (0, 0)) for i in range(n)]
    def p2_trim(pa):
        while len(pa) > 1 and pa[-1] == (0, 0):
            pa.pop()
        return pa
    def p2_divmod(pa, pb):
        pa = list(pa)
        p2_trim(pa)
        p2_trim(pb)
        db = len(pb) - 1
        inv_lb = inv2(pb[-1])
        if len(pa) - 1 < db:
            return [(0, 0)], pa
        quo = [(0, 0)] * (len(pa) - db)
        while len(pa) - 1 >= db and not (len(pa) == 1 and pa[0] == (0, 0)):
            sh = len(pa) - 1 - db
            cf = mul2(pa[-1], inv_lb)
            quo[sh] = cf
            for i in range(db + 1):
                pa[sh + i] = sub2(pa[sh + i], mul2(cf, pb[i]))
            p2_trim(pa)
        return p2_trim(quo), pa
    def p2_xgcd(pa, pb):
        r0, r1 = list(pa), list(pb)
        p2_trim(r0)
        p2_trim(r1)
        s0, s1 = [(1, 0)], [(0, 0)]
        t0, t1 = [(0, 0)], [(1, 0)]
        while not (len(r1) == 1 and r1[0] == (0, 0)):
            quo, rem = p2_divmod(r0, r1)
            r0, r1 = r1, rem
            s0, s1 = s1, p2_sub(s0, p2_mul(quo, s1))
            t0, t1 = t1, p2_sub(t0, p2_mul(quo, t1))
        inv_l = inv2(r0[-1])
        return [mul2(c, inv_l) for c in r0], [mul2(c, inv_l) for c in s0], [mul2(c, inv_l) for c in t0]

    def pullback(P):
        if P is None:
            return ([1], [0])
        Xw, Yw = P
        w = mul2(sub2(Xw, k2_3), inv2(k3))
        V = mul2(Yw, inv2(k3))
        inv_w = inv2(w)
        u = add2(s0, inv_w)
        Y = mul2(V, mul2(inv_w, inv_w))
        m = add2(sub2((1, 0), u), (d, 0))
        if m == (0, 0):
            return None
        inv_m = inv2(m)
        U0 = [inv_m, mul2(sub2((2, 0), u), inv_m), (1, 0)]
        aY = mul2((0, 1), Y)
        num = [(0, 0), (0, 0), aY, mul2((2, 0), aY), aY]
        den = [(1, 0), (1, 1)]
        gd, sd, _ = p2_xgcd(den, U0)
        if len(gd) > 1:
            return None
        _, V0 = p2_divmod(p2_mul(num, sd), U0)
        U1 = [frob2(c) for c in U0]
        V1 = [frob2(c) for c in V0]
        g01, s01, _ = p2_xgcd(U0, U1)
        if len(g01) > 1:
            return None
        U01 = p2_mul(U0, U1)
        _, d01 = p2_divmod(p2_mul(p2_sub(V1, V0), s01), U1)
        _, V01 = p2_divmod(p2_add(V0, p2_mul(U0, d01)), U01)
        for c in U01 + V01:
            assert c[1] == 0
        U_fq = p_trim([c[0] for c in U01])
        V_fq = p_trim([c[0] for c in V01])
        assert p_mod(p_sub(h5, p_mul(V_fq, V_fq, q), q), U_fq, q) == [0]
        return cantor_reduce(U_fq, V_fq, h5, 2, q)

    rng = random.Random(2026 + q)
    while True:
        Xw = (rng.randrange(q), rng.randrange(q))
        Yw = sqrt2(add2(add2(mul2(Xw, mul2(Xw, Xw)), mul2(A_W, Xw)), B_W))
        if Yw is None:
            continue
        P = ec_mul(N // r, (Xw, Yw))
        if P is None:
            continue
        DP = pullback(P)
        if DP is None or DP == ([1], [0]):
            continue
        break
    assert ec_mul(r, P) is None
    assert cantor_mul(r, DP, h5, 2, q) == ([1], [0])
    for kt in (1, 2, 3, 5, 11):
        assert pullback(ec_mul(kt, P)) == cantor_mul(kt, DP, h5, 2, q)
    Q = ec_mul(secret_k, P)
    DQ = pullback(Q)
    assert DQ == cantor_mul(secret_k, DP, h5, 2, q)

    return {
        "h5": h5, "A_W": list(A_W), "B_W": list(B_W),
        "P": [list(P[0]), list(P[1])], "Q": [list(Q[0]), list(Q[1])],
        "DP": DP, "DQ": DQ, "ec_mul": ec_mul, "P_raw": P, "Q_raw": Q,
    }


# ---------------------------------------------------------------------------
# 4. Family B: Explicit n=3, g=3 Weil-Restriction Cover (C_3/F_q -> E_3/F_{q^3})
# ---------------------------------------------------------------------------

def build_n3_g3(q, a, b, N, r, secret_k):
    assert is_prime(q) and is_prime(r) and N % r == 0
    for x in range(q):
        assert (x ** 3 + a * x + b) % q != 0

    def add3(u, v): return ((u[0] + v[0]) % q, (u[1] + v[1]) % q, (u[2] + v[2]) % q)
    def sub3(u, v): return ((u[0] - v[0]) % q, (u[1] - v[1]) % q, (u[2] - v[2]) % q)
    def mul3(u, v):
        c = [0] * 5
        for i in range(3):
            for j in range(3):
                c[i + j] = (c[i + j] + u[i] * v[j]) % q
        c[2] = (c[2] - a * c[4]) % q
        c[1] = (c[1] - b * c[4] - a * c[3]) % q
        c[0] = (c[0] - b * c[3]) % q
        return (c[0], c[1], c[2])
    def pow3(u, e):
        res = (1, 0, 0)
        base = u
        while e > 0:
            if e & 1:
                res = mul3(res, base)
            base = mul3(base, base)
            e >>= 1
        return res
    def inv3(u): return pow3(u, q ** 3 - 2)
    def frob3(u): return pow3(u, q)
    def is_sq3(u): return u == (0, 0, 0) or pow3(u, (q ** 3 - 1) // 2) == (1, 0, 0)
    def sqrt3(u):
        if u == (0, 0, 0):
            return (0, 0, 0)
        if not is_sq3(u):
            return None
        m = q ** 3 - 1
        s = 0
        while m % 2 == 0:
            m //= 2
            s += 1
        if s == 1:
            return pow3(u, (q ** 3 + 1) // 4)
        z = (1, 1, 0)
        while is_sq3(z):
            z = ((z[0] + 1) % q, (z[1] + 2) % q, (z[2] + 1) % q)
        c = pow3(z, m)
        x = pow3(u, (m + 1) // 2)
        t = pow3(u, m)
        M = s
        while t != (1, 0, 0):
            i = 1
            tmp = mul3(t, t)
            while tmp != (1, 0, 0):
                tmp = mul3(tmp, tmp)
                i += 1
            b_ts = pow3(c, 1 << (M - i - 1))
            x = mul3(x, b_ts)
            c = mul3(b_ts, b_ts)
            t = mul3(t, c)
            M = i
        return x

    e0 = (0, 1, 0)
    e1 = frob3(e0)
    e2 = frob3(e1)
    C0 = sub3(mul3(e1, e2), mul3(e0, add3(e1, e2)))
    r0 = mul3(C0, inv3(sub3((0, 0, 0), e0)))
    r1 = frob3(r0)
    r2 = frob3(r1)
    s1 = add3(add3(r0, r1), r2)[0]
    s2 = add3(add3(mul3(r0, r1), mul3(r1, r2)), mul3(r2, r0))[0]
    s3 = mul3(mul3(r0, r1), r2)[0]
    Q_c = [0, (-s3) % q, s2, (-s1) % q, 1]
    P_c = [b % q, a % q, 0, 1]
    c1 = pow(((-s3) * b) % q, q - 2, q)
    F_c = p_mul(Q_c, p_add(Q_c, [(c1 * c) % q for c in P_c], q), q)
    h7 = [F_c[8 - i] for i in range(8)]
    assert len(h7) == 8 and h7[-1] == 1
    D0 = (p_monic([1, (-s1) % q, s2, (-s3) % q], q), [0])
    assert cantor_add(D0, D0, h7, 3, q) == ([1], [0])

    r12 = add3(r1, r2)
    dr = sub3(r0, r12)
    de = add3(r0, e0)
    c1_3 = (c1, 0, 0)
    q1 = add3(dr, c1_3)
    q2 = mul3(c1_3, de)
    k0 = (1, 0, 0)
    k1 = add3(dr, q1)
    k2 = add3(mul3(dr, q1), q2)
    k3 = mul3(dr, q2)
    inv3_q = (pow(3, q - 2, q), 0, 0)
    k2_3 = mul3(k2, inv3_q)
    k2_sq = mul3(k2, k2)
    k1k3 = mul3(k1, k3)
    A_W = sub3(k1k3, mul3(k2_sq, inv3_q))
    inv27 = (pow(27, q - 2, q), 0, 0)
    B_W = add3(
        sub3(mul3((2, 0, 0), mul3(mul3(k2_sq, k2), inv27)), mul3(mul3(k1k3, k2), inv3_q)),
        mul3(k0, mul3(k3, k3)),
    )

    def ec_add(P1, P2):
        if P1 is None:
            return P2
        if P2 is None:
            return P1
        x1, y1 = P1
        x2, y2 = P2
        if x1 == x2:
            if y1 == sub3((0, 0, 0), y2):
                return None
            lam = mul3(add3(mul3((3, 0, 0), mul3(x1, x1)), A_W), inv3(mul3((2, 0, 0), y1)))
        else:
            lam = mul3(sub3(y2, y1), inv3(sub3(x2, x1)))
        x3 = sub3(sub3(mul3(lam, lam), x1), x2)
        return (x3, sub3(mul3(lam, sub3(x1, x3)), y1))

    def ec_mul(k, P):
        res = None
        base = P
        while k > 0:
            if k & 1:
                res = ec_add(res, base)
            base = ec_add(base, base)
            k >>= 1
        return res

    def poly3_mul(pa, pb):
        res = [(0, 0, 0)] * (len(pa) + len(pb) - 1)
        for i, ai in enumerate(pa):
            for j, bj in enumerate(pb):
                res[i + j] = add3(res[i + j], mul3(ai, bj))
        return res
    def poly3_add(pa, pb):
        n = max(len(pa), len(pb))
        return [add3(pa[i] if i < len(pa) else (0, 0, 0), pb[i] if i < len(pb) else (0, 0, 0)) for i in range(n)]
    def poly3_sub(pa, pb):
        n = max(len(pa), len(pb))
        return [sub3(pa[i] if i < len(pa) else (0, 0, 0), pb[i] if i < len(pb) else (0, 0, 0)) for i in range(n)]
    def poly3_trim(pa):
        while len(pa) > 1 and pa[-1] == (0, 0, 0):
            pa.pop()
        return pa
    def poly3_divmod(pa, pb):
        pa = list(pa)
        poly3_trim(pa)
        poly3_trim(pb)
        db = len(pb) - 1
        inv_lb = inv3(pb[-1])
        if len(pa) - 1 < db:
            return [(0, 0, 0)], pa
        quo = [(0, 0, 0)] * (len(pa) - db)
        while len(pa) - 1 >= db and not (len(pa) == 1 and pa[0] == (0, 0, 0)):
            sh = len(pa) - 1 - db
            cf = mul3(pa[-1], inv_lb)
            quo[sh] = cf
            for i in range(db + 1):
                pa[sh + i] = sub3(pa[sh + i], mul3(cf, pb[i]))
            poly3_trim(pa)
        return poly3_trim(quo), pa
    def poly3_xgcd(pa, pb):
        r0, r1 = list(pa), list(pb)
        poly3_trim(r0)
        poly3_trim(r1)
        s0, s1 = [(1, 0, 0)], [(0, 0, 0)]
        t0, t1 = [(0, 0, 0)], [(1, 0, 0)]
        while not (len(r1) == 1 and r1[0] == (0, 0, 0)):
            quo, rem = poly3_divmod(r0, r1)
            r0, r1 = r1, rem
            s0, s1 = s1, poly3_sub(s0, poly3_mul(quo, s1))
            t0, t1 = t1, poly3_sub(t0, poly3_mul(quo, t1))
        inv_l = inv3(r0[-1])
        return [mul3(c, inv_l) for c in r0], [mul3(c, inv_l) for c in s0], [mul3(c, inv_l) for c in t0]

    def pullback(P):
        if P is None:
            return ([1], [0])
        Xw, Yw = P
        w = mul3(sub3(Xw, k2_3), inv3(k3))
        V = mul3(Yw, inv3(k3))
        inv_w = inv3(w)
        u = add3(r0, inv_w)
        Y = mul3(V, mul3(inv_w, inv_w))
        m = add3(C0, mul3(e0, u))
        if m == (0, 0, 0):
            return None
        inv_m = inv3(m)
        U0 = [inv_m, sub3((0, 0, 0), mul3(u, inv_m)), (1, 0, 0)]
        one_minus_e0t = [(1, 0, 0), sub3((0, 0, 0), e0)]
        _, V0 = poly3_divmod(poly3_mul([(0, 0, 0), (0, 0, 0), Y], poly3_mul(one_minus_e0t, one_minus_e0t)), U0)
        U1 = [frob3(c) for c in U0]
        V1 = [frob3(c) for c in V0]
        U2 = [frob3(c) for c in U1]
        V2 = [frob3(c) for c in V1]
        U01 = poly3_mul(U0, U1)
        g01, s01, _ = poly3_xgcd(U0, U1)
        if len(g01) > 1:
            return None
        _, d01 = poly3_divmod(poly3_mul(poly3_sub(V1, V0), s01), U1)
        _, V01 = poly3_divmod(poly3_add(V0, poly3_mul(U0, d01)), U01)
        g012, s012, _ = poly3_xgcd(U01, U2)
        if len(g012) > 1:
            return None
        U012 = poly3_mul(U01, U2)
        _, d012 = poly3_divmod(poly3_mul(poly3_sub(V2, V01), s012), U2)
        _, V012 = poly3_divmod(poly3_add(V01, poly3_mul(U01, d012)), U012)
        for c in U012 + V012:
            assert c[1] == 0 and c[2] == 0
        U_fq = p_trim([c[0] for c in U012])
        V_fq = p_trim([c[0] for c in V012])
        assert p_mod(p_sub(h7, p_mul(V_fq, V_fq, q), q), U_fq, q) == [0]
        return cantor_add(cantor_reduce(U_fq, V_fq, h7, 3, q), D0, h7, 3, q)

    rng = random.Random(2026 + q)
    while True:
        Xw = (rng.randrange(q), rng.randrange(q), rng.randrange(q))
        Yw = sqrt3(add3(add3(mul3(Xw, mul3(Xw, Xw)), mul3(A_W, Xw)), B_W))
        if Yw is None:
            continue
        P = ec_mul(N // r, (Xw, Yw))
        if P is None:
            continue
        DP = pullback(P)
        if DP is None or DP == ([1], [0]):
            continue
        break
    assert ec_mul(r, P) is None
    assert cantor_mul(r, DP, h7, 3, q) == ([1], [0])
    for kt in (1, 2, 3, 5, 11):
        assert pullback(ec_mul(kt, P)) == cantor_mul(kt, DP, h7, 3, q)
    Q = ec_mul(secret_k, P)
    DQ = pullback(Q)
    assert DQ == cantor_mul(secret_k, DP, h7, 3, q)

    return {
        "h7": h7, "c1": c1, "D0": D0[0], "A_W": list(A_W), "B_W": list(B_W),
        "P": [list(P[0]), list(P[1])], "Q": [list(Q[0]), list(Q[1])],
        "DP": DP, "DQ": DQ, "ec_mul": ec_mul, "P_raw": P, "Q_raw": Q,
    }


# ---------------------------------------------------------------------------
# 5. Family C: Explicit n=4 Tower Cover (C_2/F_{q0^2} -> E_4/F_{q0^4})
# ---------------------------------------------------------------------------

def run_n4_tower_instance():
    """Explicit n=4 quartic extension E_4 / F_{23^4} descended to genus-2 C_2 / F_{23^2}."""
    t0 = time.time()
    q0 = 23
    d0 = 5  # non-square mod 23
    Q = q0 * q0  # 529
    d = (1, 1)  # non-square in F_{23^2}
    N = 280552
    r = 35069
    secret_k = 21047
    assert is_prime(q0) and is_prime(r) and N == 8 * r

    Z0 = (0, 0)
    O0 = (1, 0)
    def add0(a, b): return ((a[0] + b[0]) % q0, (a[1] + b[1]) % q0)
    def sub0(a, b): return ((a[0] - b[0]) % q0, (a[1] - b[1]) % q0)
    def neg0(a): return ((-a[0]) % q0, (-a[1]) % q0)
    def mul0(a, b): return ((a[0] * b[0] + d0 * a[1] * b[1]) % q0, (a[0] * b[1] + a[1] * b[0]) % q0)
    def pow0(a, e):
        res = O0
        base = a
        while e > 0:
            if e & 1:
                res = mul0(res, base)
            base = mul0(base, base)
            e >>= 1
        return res
    def inv0(a):
        norm = (a[0] * a[0] - d0 * a[1] * a[1]) % q0
        inv_n = pow(norm, q0 - 2, q0)
        return ((a[0] * inv_n) % q0, ((-a[1]) * inv_n) % q0)
    def is_sq0(a): return a == Z0 or pow0(a, (Q - 1) // 2) == O0
    def sqrt0(a):
        if a == Z0:
            return Z0
        if not is_sq0(a):
            return None
        m = Q - 1
        s = 0
        while m % 2 == 0:
            m //= 2
            s += 1
        z = (1, 1)
        while is_sq0(z):
            z = ((z[0] + 1) % q0, z[1])
        c = pow0(z, m)
        x = pow0(a, (m + 1) // 2)
        t = pow0(a, m)
        M = s
        while t != O0:
            i = 1
            tmp = mul0(t, t)
            while tmp != O0:
                tmp = mul0(tmp, tmp)
                i += 1
            b_ts = pow0(c, 1 << (M - i - 1))
            x = mul0(x, b_ts)
            c = mul0(b_ts, b_ts)
            t = mul0(t, c)
            M = i
        return x

    # Polynomial arithmetic over F_{23^2}
    def f0_trim(a):
        while len(a) > 1 and a[-1] == Z0:
            a.pop()
        return a
    def f0_add(a, b):
        n = max(len(a), len(b))
        return f0_trim([add0(a[i] if i < len(a) else Z0, b[i] if i < len(b) else Z0) for i in range(n)])
    def f0_sub(a, b):
        n = max(len(a), len(b))
        return f0_trim([sub0(a[i] if i < len(a) else Z0, b[i] if i < len(b) else Z0) for i in range(n)])
    def f0_mul(a, b):
        res = [Z0] * (len(a) + len(b) - 1)
        for i, ai in enumerate(a):
            if ai == Z0:
                continue
            for j, bj in enumerate(b):
                res[i + j] = add0(res[i + j], mul0(ai, bj))
        return f0_trim(res)
    def f0_divmod(a, b):
        a = list(a)
        f0_trim(a)
        f0_trim(b)
        db = len(b) - 1
        inv_lb = inv0(b[-1])
        if len(a) - 1 < db:
            return [Z0], a
        quo = [Z0] * (len(a) - db)
        while len(a) - 1 >= db and not (len(a) == 1 and a[0] == Z0):
            sh = len(a) - 1 - db
            cf = mul0(a[-1], inv_lb)
            quo[sh] = cf
            for i in range(db + 1):
                a[sh + i] = sub0(a[sh + i], mul0(cf, b[i]))
            f0_trim(a)
        return f0_trim(quo), a
    def f0_mod(a, b): return f0_divmod(a, b)[1]
    def f0_monic(a):
        a = list(a)
        f0_trim(a)
        if len(a) == 1 and a[0] == Z0:
            return a
        inv_l = inv0(a[-1])
        return [mul0(c, inv_l) for c in a]
    def f0_xgcd(a, b):
        r0, r1 = list(a), list(b)
        f0_trim(r0)
        f0_trim(r1)
        s0, s1 = [O0], [Z0]
        t0, t1 = [Z0], [O0]
        while not (len(r1) == 1 and r1[0] == Z0):
            quo, rem = f0_divmod(r0, r1)
            r0, r1 = r1, rem
            s0, s1 = s1, f0_sub(s0, f0_mul(quo, s1))
            t0, t1 = t1, f0_sub(t0, f0_mul(quo, t1))
        if len(r0) == 1 and r0[0] == Z0:
            return [Z0], [Z0], [Z0]
        inv_l = inv0(r0[-1])
        return [mul0(c, inv_l) for c in r0], [mul0(c, inv_l) for c in s0], [mul0(c, inv_l) for c in t0]
    def f0_eval(a, x):
        res = Z0
        for c in reversed(a):
            res = add0(mul0(res, x), c)
        return res

    # Cantor arithmetic on genus-2 curve over F_{23^2}
    def c0_reduce(u, v, f):
        u = list(u)
        v = list(v)
        while len(u) - 1 > 2:
            u_new, rem = f0_divmod(f0_sub(f, f0_mul(v, v)), u)
            assert rem == [Z0]
            u = f0_monic(u_new)
            v = f0_mod([neg0(c) for c in v], u)
        return f0_monic(u), f0_mod(v, u)

    def c0_add(D1, D2, f):
        u1, v1 = D1
        u2, v2 = D2
        d1, e1, e2 = f0_xgcd(u1, u2)
        dg, c1, c2 = f0_xgcd(d1, f0_add(v1, v2))
        s1 = f0_mul(c1, e1)
        s2 = f0_mul(c1, e2)
        s3 = c2
        u = f0_divmod(f0_mul(u1, u2), f0_mul(dg, dg))[0]
        v_num = f0_add(
            f0_add(f0_mul(f0_mul(s1, u1), v2), f0_mul(f0_mul(s2, u2), v1)),
            f0_mul(s3, f0_add(f0_mul(v1, v2), f)),
        )
        v, rem = f0_divmod(v_num, dg)
        assert rem == [Z0]
        u = f0_monic(u)
        return c0_reduce(u, f0_mod(v, u), f)

    def c0_mul(k, D, f):
        res = ([O0], [Z0])
        base = D
        while k > 0:
            if k & 1:
                res = c0_add(res, base, f)
            base = c0_add(base, base, f)
            k >>= 1
        return res

    # F_{23^4} = F_{23^2}(alpha), alpha^2 = d
    assert not is_sq0(d)
    def add4(u, v): return (add0(u[0], v[0]), add0(u[1], v[1]))
    def sub4(u, v): return (sub0(u[0], v[0]), sub0(u[1], v[1]))
    def mul4(u, v): return (add0(mul0(u[0], v[0]), mul0(d, mul0(u[1], v[1]))), add0(mul0(u[0], v[1]), mul0(u[1], v[0])))
    def pow4(u, e):
        res = (O0, Z0)
        base = u
        while e > 0:
            if e & 1:
                res = mul4(res, base)
            base = mul4(base, base)
            e >>= 1
        return res
    def inv4(u):
        norm = sub0(mul0(u[0], u[0]), mul0(d, mul0(u[1], u[1])))
        inv_n = inv0(norm)
        return (mul0(u[0], inv_n), mul0(neg0(u[1]), inv_n))
    def frob4(u): return (u[0], neg0(u[1]))
    def is_sq4(u): return u == (Z0, Z0) or is_sq0(sub0(mul0(u[0], u[0]), mul0(d, mul0(u[1], u[1]))))
    def sqrt4(u):
        if u == (Z0, Z0):
            return (Z0, Z0)
        if not is_sq4(u):
            return None
        m = Q * Q - 1
        s = 0
        while m % 2 == 0:
            m //= 2
            s += 1
        z = (O0, O0)
        while is_sq4(z):
            z = (add0(z[0], O0), add0(z[1], (0, 1)))
        c = pow4(z, m)
        x = pow4(u, (m + 1) // 2)
        t = pow4(u, m)
        M = s
        while t != (O0, Z0):
            i = 1
            tmp = mul4(t, t)
            while tmp != (O0, Z0):
                tmp = mul4(tmp, tmp)
                i += 1
            b_ts = pow4(c, 1 << (M - i - 1))
            x = mul4(x, b_ts)
            c = mul4(b_ts, b_ts)
            t = mul4(t, c)
            M = i
        return x

    # Curve parameters: c6=(1,0), c5=(2,1), c4=(14,0) normalized so h5(t) is monic over F_{23^2}
    d2 = mul0(d, d)
    d3 = mul0(d2, d)
    c6, c5, c4 = O0, (2, 1), (14, 0)
    c3 = neg0(add0(add0(mul0(c6, add0(O0, d3)), mul0(c5, add0(O0, d2))), mul0(c4, add0(O0, d))))
    fp1 = add0(
        add0(mul0((6, 0), c6), mul0(c5, add0((5, 0), d2))),
        add0(mul0(c4, add0((4, 0), mul0((2, 0), d))), mul0((3, 0), c3)),
    )
    inv_fp = inv0(fp1)
    c6, c5, c4, c3 = [mul0(c, inv_fp) for c in (c6, c5, c4, c3)]
    f6 = [mul0(c6, d3), mul0(c5, d2), mul0(c4, d), c3, c4, c5, c6]
    h5 = [Z0]
    tp1 = [O0]
    for j in range(7):
        h5 = f0_add(h5, [Z0] * (6 - j) + [mul0(f6[j], c) for c in tp1])
        tp1 = f0_mul(tp1, [O0, O0])
    assert len(h5) == 6 and h5[-1] == O0

    # Weierstrass E_4 / F_{23^4}
    inv3_0 = (pow(3, q0 - 2, q0), 0)
    inv27_0 = (pow(27, q0 - 2, q0), 0)
    inv_d = inv0(d)
    s0 = (Z0, ((-2) % q0, 0))
    g3 = (c6, Z0)
    g2 = (c5, Z0)
    g1 = (sub0(c4, mul0((3, 0), mul0(d, c6))), Z0)
    g0 = (sub0(c3, mul0((2, 0), mul0(d, c5))), Z0)
    gs = add4(add4(mul4(g3, pow4(s0, 3)), mul4(g2, pow4(s0, 2))), add4(mul4(g1, s0), g0))
    gps = add4(add4(mul4((mul0((3, 0), c6), Z0), pow4(s0, 2)), mul4((mul0((2, 0), c5), Z0), s0)), g1)
    gpps2 = add4(mul4((mul0((3, 0), c6), Z0), s0), g2)
    k3 = mul4((inv_d, Z0), gs)
    k2 = mul4((inv_d, Z0), gps)
    k1 = mul4((inv_d, Z0), gpps2)
    k0 = mul4((inv_d, Z0), g3)
    k2_3 = mul4(k2, (inv3_0, Z0))
    k2_sq = mul4(k2, k2)
    k1k3 = mul4(k1, k3)
    A_W = sub4(k1k3, mul4(k2_sq, (inv3_0, Z0)))
    B_W = add4(
        sub4(mul4(((2, 0), Z0), mul4(mul4(k2_sq, k2), (inv27_0, Z0))), mul4(mul4(k1k3, k2), (inv3_0, Z0))),
        mul4(k0, mul4(k3, k3)),
    )

    def ec_add(P1, P2):
        if P1 is None:
            return P2
        if P2 is None:
            return P1
        x1, y1 = P1
        x2, y2 = P2
        if x1 == x2:
            if y1 == sub4((Z0, Z0), y2):
                return None
            lam = mul4(add4(mul4(((3, 0), Z0), mul4(x1, x1)), A_W), inv4(mul4(((2, 0), Z0), y1)))
        else:
            lam = mul4(sub4(y2, y1), inv4(sub4(x2, x1)))
        x3 = sub4(sub4(mul4(lam, lam), x1), x2)
        return (x3, sub4(mul4(lam, sub4(x1, x3)), y1))

    def ec_mul(k, P):
        res = None
        base = P
        while k > 0:
            if k & 1:
                res = ec_add(res, base)
            base = ec_add(base, base)
            k >>= 1
        return res

    # Pullback psi: E_4(F_{23^4}) -> Jac(C_2)(F_{23^2})
    Z4 = (Z0, Z0)
    O4 = (O0, Z0)
    def p4_mul(pa, pb):
        res = [Z4] * (len(pa) + len(pb) - 1)
        for i, ai in enumerate(pa):
            for j, bj in enumerate(pb):
                res[i + j] = add4(res[i + j], mul4(ai, bj))
        return res
    def p4_add(pa, pb):
        n = max(len(pa), len(pb))
        return [add4(pa[i] if i < len(pa) else Z4, pb[i] if i < len(pb) else Z4) for i in range(n)]
    def p4_sub(pa, pb):
        n = max(len(pa), len(pb))
        return [sub4(pa[i] if i < len(pa) else Z4, pb[i] if i < len(pb) else Z4) for i in range(n)]
    def p4_trim(pa):
        while len(pa) > 1 and pa[-1] == Z4:
            pa.pop()
        return pa
    def p4_divmod(pa, pb):
        pa = list(pa)
        p4_trim(pa)
        p4_trim(pb)
        db = len(pb) - 1
        inv_lb = inv4(pb[-1])
        if len(pa) - 1 < db:
            return [Z4], pa
        quo = [Z4] * (len(pa) - db)
        while len(pa) - 1 >= db and not (len(pa) == 1 and pa[0] == Z4):
            sh = len(pa) - 1 - db
            cf = mul4(pa[-1], inv_lb)
            quo[sh] = cf
            for i in range(db + 1):
                pa[sh + i] = sub4(pa[sh + i], mul4(cf, pb[i]))
            p4_trim(pa)
        return p4_trim(quo), pa
    def p4_xgcd(pa, pb):
        r0, r1 = list(pa), list(pb)
        p4_trim(r0)
        p4_trim(r1)
        s0, s1 = [O4], [Z4]
        t0, t1 = [Z4], [O4]
        while not (len(r1) == 1 and r1[0] == Z4):
            quo, rem = p4_divmod(r0, r1)
            r0, r1 = r1, rem
            s0, s1 = s1, p4_sub(s0, p4_mul(quo, s1))
            t0, t1 = t1, p4_sub(t0, p4_mul(quo, t1))
        inv_l = inv4(r0[-1])
        return [mul4(c, inv_l) for c in r0], [mul4(c, inv_l) for c in s0], [mul4(c, inv_l) for c in t0]

    def pullback(P):
        if P is None:
            return ([O0], [Z0])
        Xw, Yw = P
        w = mul4(sub4(Xw, k2_3), inv4(k3))
        V = mul4(Yw, inv4(k3))
        inv_w = inv4(w)
        u = add4(s0, inv_w)
        Y = mul4(V, mul4(inv_w, inv_w))
        m = add4(sub4(O4, u), (d, Z0))
        if m == Z4:
            return None
        inv_m = inv4(m)
        U0 = [inv_m, mul4(sub4(((2, 0), Z0), u), inv_m), O4]
        aY = mul4((Z0, O0), Y)
        num = [Z4, Z4, aY, mul4(((2, 0), Z0), aY), aY]
        den = [O4, (O0, O0)]
        gd, sd, _ = p4_xgcd(den, U0)
        if len(gd) > 1:
            return None
        _, V0 = p4_divmod(p4_mul(num, sd), U0)
        U1 = [frob4(c) for c in U0]
        V1 = [frob4(c) for c in V0]
        g01, s01, _ = p4_xgcd(U0, U1)
        if len(g01) > 1:
            return None
        U01 = p4_mul(U0, U1)
        _, d01 = p4_divmod(p4_mul(p4_sub(V1, V0), s01), U1)
        _, V01 = p4_divmod(p4_add(V0, p4_mul(U0, d01)), U01)
        for c in U01 + V01:
            assert c[1] == Z0
        U_f0 = f0_trim([c[0] for c in U01])
        V_f0 = f0_trim([c[0] for c in V01])
        assert f0_mod(f0_sub(h5, f0_mul(V_f0, V_f0)), U_f0) == [Z0]
        return c0_reduce(U_f0, V_f0, h5)

    rng = random.Random(4026)
    while True:
        Xw = ((rng.randrange(q0), rng.randrange(q0)), (rng.randrange(q0), rng.randrange(q0)))
        Yw = sqrt4(add4(add4(mul4(Xw, mul4(Xw, Xw)), mul4(A_W, Xw)), B_W))
        if Yw is None:
            continue
        P = ec_mul(N // r, (Xw, Yw))
        if P is None:
            continue
        DP = pullback(P)
        if DP is None or DP == ([O0], [Z0]):
            continue
        break
    assert ec_mul(r, P) is None
    assert c0_mul(r, DP, h5) == ([O0], [Z0])
    for kt in (1, 2, 3, 5, 11):
        assert pullback(ec_mul(kt, P)) == c0_mul(kt, DP, h5)
    Q_pt = ec_mul(secret_k, P)
    DQ = pullback(Q_pt)
    assert DQ == c0_mul(secret_k, DP, h5)

    # Enumerate F_{23^2}-rational points on C_2 (canonical representative y < -y lexicographically)
    all_pts = []
    for a0 in range(q0):
        for a1 in range(q0):
            x = (a0, a1)
            val = f0_eval(h5, x)
            if val != Z0:
                y = sqrt0(val)
                if y is not None:
                    y_can = min(y, neg0(y))
                    all_pts.append((x, y_can))
    Bmax = len(all_pts)
    B = int(round(Q ** 0.5))  # 23 (DLP balanced for g=2 over F_{529})
    fb_map = {x: (idx, y) for idx, (x, y) in enumerate(all_pts[:B])}
    all_map = {x: y for x, y in all_pts}

    # Split degree <= 2 monic polynomial over F_{23^2}
    inv2_0 = (pow(2, q0 - 2, q0), 0)
    def split_deg2_f0(u):
        dg = len(u) - 1
        if dg == 0:
            return []
        if dg == 1:
            return [neg0(u[0])]
        disc = sub0(mul0(u[1], u[1]), mul0((4, 0), u[0]))
        sq = sqrt0(disc)
        if sq is None:
            return None
        return [mul0(add0(neg0(u[1]), sq), inv2_0), mul0(sub0(neg0(u[1]), sq), inv2_0)]

    # Run real DLP index calculus over F_{23^2}!
    W = 32
    steps = []
    for _ in range(W):
        sa = rng.randrange(1, r)
        sb = rng.randrange(1, r)
        steps.append((sa, sb, c0_add(c0_mul(sa, DP, h5), c0_mul(sb, DQ, h5), h5)))
    cur_a = rng.randrange(1, r)
    cur_b = rng.randrange(1, r)
    cur_D = c0_add(c0_mul(cur_a, DP, h5), c0_mul(cur_b, DQ, h5), h5)

    lp_pivots = {}
    rels_rows = []
    rels_ab = []
    seen_div = set()
    walk_steps = 0
    fq_split = 0
    n_full = 0
    n_slp = 0
    n_dlp = 0
    n_cycles = 0
    while len(rels_rows) < B + 3:
        sa, sb, sD = steps[rng.randrange(W)]
        cur_a = (cur_a + sa) % r
        cur_b = (cur_b + sb) % r
        cur_D = c0_add(cur_D, sD, h5)
        walk_steps += 1
        u_cur, v_cur = cur_D
        if len(u_cur) <= 1:
            continue
        rts = split_deg2_f0(u_cur)
        if rts is None:
            continue
        fq_split += 1
        key = (tuple(u_cur), tuple(v_cur))
        if key in seen_div:
            continue
        seen_div.add(key)
        fb_row = {}
        lp_dict = {}
        for x in rts:
            if x not in all_map:
                continue
            y_can = all_map[x]
            y_val = f0_eval(v_cur, x)
            sgn = 1 if y_val == y_can else -1
            if x in fb_map:
                col = fb_map[x][0]
                fb_row[col] = (fb_row.get(col, 0) + sgn) % r
                if fb_row[col] == 0:
                    del fb_row[col]
            else:
                lp_dict[x] = (lp_dict.get(x, 0) + sgn) % r
                if lp_dict[x] == 0:
                    del lp_dict[x]
        k_lp = len(lp_dict)
        if k_lp == 0:
            n_full += 1
            rels_rows.append(fb_row)
            rels_ab.append((cur_a, cur_b))
        elif k_lp in (1, 2):
            if k_lp == 1:
                n_slp += 1
            else:
                n_dlp += 1
            ca, cb = cur_a, cur_b
            while lp_dict:
                lp = min(lp_dict.keys())
                if lp in lp_pivots:
                    p_lp, p_fb, p_a, p_b = lp_pivots[lp]
                    sc = (-lp_dict[lp]) % r
                    add_row_scaled(lp_dict, p_lp, sc, r)
                    add_row_scaled(fb_row, p_fb, sc, r)
                    ca = (ca + sc * p_a) % r
                    cb = (cb + sc * p_b) % r
                else:
                    inv_v = pow(lp_dict[lp], r - 2, r)
                    lp_dict = {k: (v * inv_v) % r for k, v in lp_dict.items()}
                    fb_row = {k: (v * inv_v) % r for k, v in fb_row.items()}
                    lp_pivots[lp] = (lp_dict, fb_row, (ca * inv_v) % r, (cb * inv_v) % r)
                    break
            else:
                n_cycles += 1
                rels_rows.append(fb_row)
                rels_ab.append((ca, cb))

    ker, la_ops = solve_sparse_kernel_mod_r(rels_rows, r)
    assert ker is not None
    A_sum = sum(c * rels_ab[i][0] for i, c in ker.items()) % r
    B_sum = sum(c * rels_ab[i][1] for i, c in ker.items()) % r
    k_rec = (-A_sum * pow(B_sum, r - 2, r)) % r
    assert ec_mul(k_rec, P) == Q_pt and k_rec == secret_k
    rho = math.sqrt(math.pi * r / 2.0)

    return {
        "name": "n4_tower_16b_g2_over_Fq0sq",
        "n_ext": 4,
        "n_descent_step": 2,
        "g": 2,
        "q0": q0,
        "base_field_size": Q,
        "ext_field_size": Q * Q,
        "N": N,
        "r": r,
        "r_bits": r.bit_length(),
        "cofactor": N // r,
        "rho_expected": round(rho, 2),
        "secret_k": secret_k,
        "homomorphism_verified": True,
        "log_verified_kP_eq_Q": True,
        "runs": [{
            "mode": "dlp",
            "B": B,
            "Bmax": Bmax,
            "walk_steps": walk_steps,
            "steps_over_rho": round(walk_steps / rho, 4),
            "fq_split": fq_split,
            "full_rels": n_full,
            "slp_partials": n_slp,
            "dlp_partials": n_dlp,
            "lp_cycles": n_cycles,
            "la_pivot_ops": la_ops,
            "recovered_k": k_rec,
            "elapsed_s": round(time.time() - t0, 3),
        }],
    }


# ---------------------------------------------------------------------------
# 6. Main Verification Driver
# ---------------------------------------------------------------------------

def main():
    t_all = time.time()
    base_dir = os.path.dirname(os.path.abspath(__file__))

    instances = []
    verified_recoveries = 0

    # --- Family A: n=2, g=2 (16-bit, 20-bit, 24-bit) ---
    n2_specs = [
        (367, 3, 1, 10, 135316, 33829, 17777, True),
        (1451, 2, 3, 7, 2103356, 525839, 314159, True),
        (5801, 3, 1, 13, 33661756, 8415439, 5432109, False),  # 24-bit: DLP full recovery + census (plain takes ~45k steps)
    ]
    for q, d, c5, c4, N, r, sk, run_plain in n2_specs:
        inst = build_n2_g2(q, d, c5, c4, N, r, sk)
        rho = math.sqrt(math.pi * r / 2.0)
        Bp = int(round(q ** (2.0 / 3.0)))
        Bd = int(round(q ** 0.5))
        census = run_smoothness_census(inst["h5"], 2, q, r, inst["DP"], inst["DQ"], Bp, Bd, 2500, 900 + q)
        runs = []
        if run_plain:
            res_p = index_calculus_fq(inst["h5"], 2, q, r, inst["DP"], inst["DQ"], Bp, "plain", 100 + q)
            assert inst["ec_mul"](res_p["recovered_k"], inst["P_raw"]) == inst["Q_raw"]
            assert res_p["recovered_k"] == sk
            res_p["steps_over_rho"] = round(res_p["walk_steps"] / rho, 4)
            runs.append(res_p)
            verified_recoveries += 1
        res_d = index_calculus_fq(inst["h5"], 2, q, r, inst["DP"], inst["DQ"], Bd, "dlp", 150 + q)
        assert inst["ec_mul"](res_d["recovered_k"], inst["P_raw"]) == inst["Q_raw"]
        assert res_d["recovered_k"] == sk
        res_d["steps_over_rho"] = round(res_d["walk_steps"] / rho, 4)
        runs.append(res_d)
        verified_recoveries += 1
        instances.append({
            "name": f"n2_g2_{r.bit_length()}b_q{q}",
            "n_ext": 2, "n_descent_step": 2, "g": 2,
            "q": q, "d_nonsq": d, "c5_in": c5, "c4_in": c4,
            "h_poly": inst["h5"],
            "E_Weierstrass_A": inst["A_W"], "E_Weierstrass_B": inst["B_W"],
            "N": N, "r": r, "r_bits": r.bit_length(), "cofactor": N // r,
            "rho_expected": round(rho, 2),
            "asymptotic_plain_exp": "2/3",
            "asymptotic_dlp_exp": "1/2",
            "secret_k": sk,
            "homomorphism_verified": True,
            "log_verified_kP_eq_Q": True,
            "census": census,
            "runs": runs,
        })

    # --- Family B: n=3, g=3 (16-bit, 20-bit, 24-bit — FIRST STRICT SUB-RHO CROSSOVER!) ---
    n3_specs = [
        (53, 1, 14, 149452, 37363, 12345),
        (137, 4, 12, 2570804, 642701, 412345),
        (337, 2, 8, 38270644, 9567661, 6123456),
    ]
    for q, a, b, N, r, sk in n3_specs:
        inst = build_n3_g3(q, a, b, N, r, sk)
        rho = math.sqrt(math.pi * r / 2.0)
        Bp = int(round(q ** 0.75))
        Bd = int(round(q ** (2.0 / 3.0)))
        census = run_smoothness_census(inst["h7"], 3, q, r, inst["DP"], inst["DQ"], Bp, Bd, 2500, 950 + q)
        runs = []
        for mode, B_tgt, seed_off in [("plain", Bp, 200), ("dlp", Bd, 250), ("plain", 9999, 300)]:
            res = index_calculus_fq(inst["h7"], 3, q, r, inst["DP"], inst["DQ"], B_tgt, mode, seed_off + q)
            assert inst["ec_mul"](res["recovered_k"], inst["P_raw"]) == inst["Q_raw"]
            assert res["recovered_k"] == sk
            res["steps_over_rho"] = round(res["walk_steps"] / rho, 4)
            runs.append(res)
            verified_recoveries += 1
        instances.append({
            "name": f"n3_g3_{r.bit_length()}b_q{q}",
            "n_ext": 3, "n_descent_step": 3, "g": 3,
            "q": q, "cubic_a": a, "cubic_b": b, "c1": inst["c1"],
            "h_poly": inst["h7"], "D0_poly": inst["D0"],
            "E_Weierstrass_A": inst["A_W"], "E_Weierstrass_B": inst["B_W"],
            "N": N, "r": r, "r_bits": r.bit_length(), "cofactor": N // r,
            "rho_expected": round(rho, 2),
            "asymptotic_plain_exp": "1/2",
            "asymptotic_dlp_exp": "4/9",
            "secret_k": sk,
            "homomorphism_verified": True,
            "log_verified_kP_eq_Q": True,
            "census": census,
            "runs": runs,
        })

    # --- Family C: n=4 tower (16-bit E_4/F_{23^4} -> C_2/F_{23^2}) ---
    n4_inst = run_n4_tower_instance()
    verified_recoveries += 1
    instances.append(n4_inst)

    # Check key empirical crossover assertions:
    # 1. All 15 real index-calculus runs recovered exact k with [k]P == Q verified on E(F_{q^n})
    assert verified_recoveries == 15
    # 2. On n=3, g=3 (DLP): steps/rho < 1 at ALL 3 bit sizes AND decreases from 16b to 24b!
    n3_dlp_ratios = [
        next(run["steps_over_rho"] for run in inst["runs"] if run["mode"] == "dlp")
        for inst in instances if inst["n_ext"] == 3
    ]
    assert all(x < 1.0 for x in n3_dlp_ratios), f"n=3 DLP not sub-rho: {n3_dlp_ratios}"
    assert n3_dlp_ratios[2] < n3_dlp_ratios[0], f"n=3 DLP ratio did not decrease: {n3_dlp_ratios}"
    # 3. On n=2, g=2 (plain): steps/rho > 1 and INCREASES from 16b to 20b!
    n2_plain_ratios = [
        next(run["steps_over_rho"] for run in inst["runs"] if run["mode"] == "plain")
        for inst in instances if inst["n_ext"] == 2 and any(run["mode"] == "plain" for run in inst["runs"])
    ]
    assert all(x > 1.0 for x in n2_plain_ratios) and n2_plain_ratios[1] > n2_plain_ratios[0]

    elapsed_total = round(time.time() - t_all, 2)
    # Strip wall-clock elapsed_s before deterministic JSON comparison
    out = {
        "task": "T-1137",
        "instances_count": len(instances),
        "verified_recoveries": verified_recoveries,
        "all_homomorphisms_verified": True,
        "all_logs_verified_kP_eq_Q": True,
        "n3_g3_dlp_steps_over_rho": n3_dlp_ratios,
        "n2_g2_plain_steps_over_rho": n2_plain_ratios,
        "no_prime_field_sub_sqrt_claim": True,
        "instances": instances,
    }

    def strip_timings(obj):
        if isinstance(obj, dict):
            return {k: strip_timings(v) for k, v in obj.items() if k != "elapsed_s"}
        if isinstance(obj, list):
            return [strip_timings(x) for x in obj]
        return obj

    json_path = os.path.join(base_dir, "t1137_results.json")
    clean_out = strip_timings(out)
    if "--write" in sys.argv:
        with open(json_path, "w", encoding="utf-8") as f:
            json.dump(clean_out, f, indent=2, sort_keys=True)
        print(f"Wrote {json_path}")
    elif os.path.exists(json_path):
        with open(json_path, "r", encoding="utf-8") as f:
            stored = json.load(f)
        assert json.loads(json.dumps(clean_out)) == stored, "Mismatch vs stored t1137_results.json!"
        print("Stored t1137_results.json matches live recomputation verbatim (100%).")

    print(f"T-1137 VERIFICATION PASSED in {elapsed_total:.2f}s")
    for inst in instances:
        print(f"  {inst['name']:28s} r={inst['r']:7d} ({inst['r_bits']}b) rho={inst['rho_expected']:6.1f}")
        for run in inst["runs"]:
            print(f"    [{run['mode']:13s}] B={run['B']:3d}/{run['Bmax']:3d} steps={run['walk_steps']:5d} "
                  f"st/rho={run['steps_over_rho']:.3f} full={run['full_rels']:3d} "
                  f"slp={run['slp_partials']:3d} dlp={run['dlp_partials']:4d} cyc={run['lp_cycles']:3d} "
                  f"la={run['la_pivot_ops']:5d} k={run['recovered_k']} [k]P==Q OK")

    summary_json = {
        "instances_count": len(instances),
        "verified_recoveries": verified_recoveries,
        "all_homomorphisms_verified": True,
        "all_logs_verified_kP_eq_Q": True,
        "n3_16b_dlp_steps_over_rho": n3_dlp_ratios[0],
        "n3_20b_dlp_steps_over_rho": n3_dlp_ratios[1],
        "n3_24b_dlp_steps_over_rho": n3_dlp_ratios[2],
        "n2_16b_plain_steps_over_rho": n2_plain_ratios[0],
        "n2_20b_plain_steps_over_rho": n2_plain_ratios[1],
        "n4_16b_dlp_steps_over_rho": n4_inst["runs"][0]["steps_over_rho"],
        "no_prime_field_sub_sqrt_claim": True,
    }
    print(json.dumps(summary_json, sort_keys=True))


if __name__ == "__main__":
    main()
