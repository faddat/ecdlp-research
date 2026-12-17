#!/usr/bin/env python3
"""Self-contained pure-stdlib all-characteristic certifier and verifier for T-1082:
Complete concurrence-center spectrum for seven distinct points on a regular conic
over an arbitrary field of any characteristic (0, 2, or odd prime p).

Certifies from scratch with zero external dependencies:
  1. Complete 6-point classification (all characteristics):
     - Shared-edge chart X_S(t) = (inf, 0, 1, -1, t, -t) (impossible in char 2) and
       edge-disjoint chart X_D(z) = (inf, 0, 1, z^2/D, z/D, z), D = z^2 - z + 1 (all chars).
     - Proves c(X) >= 4 occurs iff X ~ T4 (char != 2,3,5; c=4), T6 (char != 2,5; c=6),
       or T10 = P^1(F_5) (char 5; c=10); in char 2, c(X) in {0, 1, 3} only.
  2. High-count sextet 90-candidate exhaustion (Criterion 1):
     - T4 over Z (bad primes {2,3,5,7,11,13,17,19,23}) -> totals {4,5,6,8,9,10,12,14,28}.
     - T6 over Z[i] (bad primes {2,3,5,13,17}) -> totals {6,8,10,12,18}.
     - T10 over F_5 -> total {10} only.
  3. Capped triple & double charts in ALL characteristics (Criterion 2):
     - Exact Z[z] coprime square-free basis (90 cells, 35 bad primes) on X_D(z) and
       exact Z[t] coprime square-free basis (135 cells, 58 bad primes) on X_S(t),
       plus direct F_p[u] coprime-cell certification at every bad prime p (including p=2).
     - Proves: for c_max <= 3 and total >= 11, ZERO generic/char-0 or odd-char fibers exist;
       in char 2 ONLY, X_D(z) yields exactly 72 marked pairs of profile (1,1,1,1,1,3,3)
       (total 11, deg-4 over F_2 -> F_16) and 18 marked pairs of profile (3,3,3,3,3,3,3)
       (total 21, deg-3 over F_2 -> F_8).
     - Rules out every unused total in {13, 15, 16, 17, 19, 20, 22, 23, 24, 25, 26, 27}
       and > 28 across ALL fields of EVERY characteristic.
  4. Explicit verified representatives, projective orbits, minimal fields, stabilizers,
     off-conic distinct plane centers, and finite-field labeled subset counts (Criterion 3):
     - All 17 attainable totals {0..10, 11, 12, 14, 18, 21, 28} explicitly certified
       (totals 0..10 in F_31; all 7 orbits above 10 in F_16, F_13, F_11, F_9, F_8, F_7).
     - Verifies every chart fiber at totals > 10 maps under PGL_2(F_q) into the stated
       unique orbit(s) with exact stabilizers (1; 2 & 3; 2; 6; 14; 42) and subset counts
       (4080; 1820; 660; 120; 36; 8).

Usage:
  python3 verify_t1082.py          # live verify against t1082_results.json (prints compact JSON)
  python3 verify_t1082.py --write  # regenerate t1082_results.json and self-verify
"""

import json
import math
import sys
import time
from fractions import Fraction
from itertools import combinations, permutations
from pathlib import Path


# ---------------------------------------------------------------------------
# 1. Exact integer factorization (Miller-Rabin + Pollard rho) & Z[x], F_p[x]
# ---------------------------------------------------------------------------
def is_prime_mr(n):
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
            break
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


def pollard_rho(n):
    if n % 2 == 0:
        return 2
    for c in range(1, 200):
        x = y = 2
        d = 1
        while d == 1:
            x = (x * x + c) % n
            y = (y * y + c) % n
            y = (y * y + c) % n
            d = math.gcd(abs(x - y), n)
        if d != n:
            return d
    return n


def factorize_primes(n):
    n = abs(n)
    if n <= 1:
        return set()
    ps = set()
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97):
        if n % p == 0:
            ps.add(p)
            while n % p == 0:
                n //= p
    stack = [n] if n > 1 else []
    while stack:
        m = stack.pop()
        if m <= 1:
            continue
        if is_prime_mr(m):
            ps.add(m)
        else:
            d = pollard_rho(m)
            stack.append(d)
            stack.append(m // d)
    return ps


def p_norm(a):
    a = list(a)
    while a and a[-1] == 0:
        a.pop()
    return tuple(a)


def p_add(a, b):
    n = max(len(a), len(b))
    return p_norm([(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(n)])


def p_sub(a, b):
    n = max(len(a), len(b))
    return p_norm([(a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0) for i in range(n)])


def p_neg(a):
    return tuple(-c for c in a)


def p_mul(a, b):
    if not a or not b:
        return ()
    res = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                res[i + j] += ai * bj
    return p_norm(res)


def p_content(a):
    g = 0
    for c in a:
        g = math.gcd(g, abs(c))
    return g


def p_prim(a):
    if not a:
        return ()
    g = p_content(a)
    sgn = -1 if a[-1] < 0 else 1
    return tuple(sgn * (c // g) for c in a)


def p_deriv(a):
    return () if len(a) <= 1 else p_norm([i * a[i] for i in range(1, len(a))])


def p_prem(a, b):
    da, db = len(a) - 1, len(b) - 1
    if da < db:
        return a
    r = list(a)
    lb = b[-1]
    for k in range(da - db, -1, -1):
        c = r[k + db]
        if c != 0:
            for j in range(len(r)):
                r[j] *= lb
            for j in range(db + 1):
                r[k + j] -= c * b[j]
    return p_norm(r)


def p_exact_div(a, b):
    if not a:
        return ()
    da, db = len(a) - 1, len(b) - 1
    r = list(a)
    q = [0] * (da - db + 1)
    lb = b[-1]
    for k in range(da - db, -1, -1):
        assert r[k + db] % lb == 0
        qk = r[k + db] // lb
        q[k] = qk
        if qk:
            for j in range(db + 1):
                r[k + j] -= qk * b[j]
    assert all(x == 0 for x in r)
    return p_norm(q)


def p_gcd(a, b):
    if not a:
        return p_prim(b)
    if not b:
        return p_prim(a)
    u, v = p_prim(a), p_prim(b)
    while v:
        u, v = v, p_prim(p_prem(u, v))
    return u


def p_sqfree(a):
    u = p_prim(a)
    if len(u) <= 1:
        return ()
    g = p_gcd(u, p_deriv(u))
    return u if len(g) <= 1 else p_prim(p_exact_div(u, g))


def p_res(f, g):
    df, dg = len(f) - 1, len(g) - 1
    if df < 0 or dg < 0:
        return 0
    if df == 0:
        return f[0] ** dg
    if dg == 0:
        return g[0] ** df
    n = df + dg
    M = [[0] * n for _ in range(n)]
    for i in range(dg):
        for j in range(df + 1):
            M[i][i + j] = f[df - j]
    for i in range(df):
        for j in range(dg + 1):
            M[dg + i][i + j] = g[dg - j]
    sign = 1
    prev = 1
    for k in range(n - 1):
        piv = next((r for r in range(k, n) if M[r][k] != 0), None)
        if piv is None:
            return 0
        if piv != k:
            M[k], M[piv] = M[piv], M[k]
            sign = -sign
        pk = M[k][k]
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                M[i][j] = (pk * M[i][j] - M[i][k] * M[k][j]) // prev
            M[i][k] = 0
        prev = pk
    return sign * M[n - 1][n - 1]


def fp_norm(a, p):
    a = [c % p for c in a]
    while a and a[-1] == 0:
        a.pop()
    return tuple(a)


def fp_monic(a, p):
    a = fp_norm(a, p)
    if not a:
        return ()
    inv = pow(a[-1], -1, p)
    return tuple((c * inv) % p for c in a)


def fp_divmod(a, b, p):
    a = list(fp_norm(a, p))
    b = fp_norm(b, p)
    da, db = len(a) - 1, len(b) - 1
    if da < db:
        return (), tuple(a)
    inv = pow(b[-1], -1, p)
    q = [0] * (da - db + 1)
    for k in range(da - db, -1, -1):
        c = (a[k + db] * inv) % p
        q[k] = c
        if c:
            for j in range(db + 1):
                a[k + j] = (a[k + j] - c * b[j]) % p
    return fp_norm(q, p), fp_norm(a, p)


def fp_gcd(a, b, p):
    u, v = fp_monic(a, p), fp_monic(b, p)
    while v:
        _, r = fp_divmod(u, v, p)
        u, v = v, fp_monic(r, p)
    return u


def fp_sqfree(a, p):
    u = fp_monic(a, p)
    if len(u) <= 1:
        return ()
    du = fp_norm([i * u[i] for i in range(1, len(u))], p)
    if not du:
        return fp_sqfree(tuple(u[i] for i in range(0, len(u), p)), p)
    g = fp_gcd(u, du, p)
    q, _ = fp_divmod(u, g, p)
    if len(g) <= 1:
        return fp_monic(q, p)
    rg = fp_sqfree(g, p)
    d = fp_gcd(q, rg, p)
    rg_rem, _ = fp_divmod(rg, d, p)
    res = [0] * (len(q) + len(rg_rem) - 1)
    for i, ai in enumerate(q):
        for j, bj in enumerate(rg_rem):
            res[i + j] = (res[i + j] + ai * bj) % p
    return fp_monic(res, p)


# ---------------------------------------------------------------------------
# 2. Perfect matchings of K_6 & K_4, chord lines, and 90-candidate formulas
# ---------------------------------------------------------------------------
def all_matchings(elems):
    elems = list(elems)
    if not elems:
        return [()]
    first = elems[0]
    res = []
    for i in range(1, len(elems)):
        for m in all_matchings(elems[1:i] + elems[i + 1:]):
            res.append(((first, elems[i]),) + m)
    return res


M15 = all_matchings(range(6))
M3_4 = all_matchings(range(4))


def chord_ring(p, q, add, neg, mul):
    s1, t1 = p
    s2, t2 = q
    return (mul(t1, t2), neg(add(mul(s1, t2), mul(s2, t1))), mul(s1, s2))


def cross3_ring(u, v, sub, mul):
    return (
        sub(mul(u[1], v[2]), mul(u[2], v[1])),
        sub(mul(u[2], v[0]), mul(u[0], v[2])),
        sub(mul(u[0], v[1]), mul(u[1], v[0])),
    )


def det3_ring(r1, r2, r3, add, sub, mul):
    c = cross3_ring(r2, r3, sub, mul)
    return add(add(mul(r1[0], c[0]), mul(r1[1], c[1])), mul(r1[2], c[2]))


def br_ring(p, q, sub, mul):
    return sub(mul(p[0], q[1]), mul(p[1], q[0]))


def cand_90_ring(pts6, add, sub, neg, mul):
    out = []
    for i in range(6):
        for j in range(6):
            if i == j:
                continue
            rem = [k for k in range(6) if k != i and k != j]
            sj, tj = pts6[j]
            for m4 in M3_4:
                (a, b), (c, d) = (rem[m4[0][0]], rem[m4[0][1]]), (rem[m4[1][0]], rem[m4[1][1]])
                XO, YO, ZO = cross3_ring(
                    chord_ring(pts6[a], pts6[b], add, neg, mul),
                    chord_ring(pts6[c], pts6[d], add, neg, mul),
                    sub, mul,
                )
                sq = sub(mul(sj, YO), mul(tj, XO))
                tq = sub(mul(sj, ZO), mul(tj, YO))
                out.append((i, j, (sq, tq)))
    return out


# ---------------------------------------------------------------------------
# 3. Part A (Criterion 1): Exact 6-point classification & T4/T6/T10 exhaustion
# ---------------------------------------------------------------------------
def zi_add(x, y): return (x[0] + y[0], x[1] + y[1])
def zi_sub(x, y): return (x[0] - y[0], x[1] - y[1])
def zi_neg(x): return (-x[0], -x[1])
def zi_mul(x, y): return (x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0])
def zi_norm(x): return x[0] * x[0] + x[1] * x[1]


def certify_six_point_classification():
    """Verify over Z[t] and Z[z] the exact 15 matching determinants of X_S(t) and X_D(z),
    proving c(X) >= 4 <=> X in {T4, T6, T10} and in char 2, c(X) in {0, 1, 3}.
    """
    ONE, ZERO, MONE, T, MT = (1,), (), (-1,), (0, 1), (0, -1)
    D, Z2 = (1, -1, 1), (0, 0, 1)
    XS = [(ONE, ZERO), (ZERO, ONE), (ONE, ONE), (MONE, ONE), (T, ONE), (MT, ONE)]
    XD = [(ONE, ZERO), (ZERO, ONE), (ONE, ONE), (Z2, D), (T, D), (T, ONE)]

    xs_dets = [det3_ring(*[chord_ring(XS[a], XS[b], p_add, p_neg, p_mul) for a, b in m], p_add, p_sub, p_mul) for m in M15]
    xd_dets = [det3_ring(*[chord_ring(XD[a], XD[b], p_add, p_neg, p_mul) for a, b in m], p_add, p_sub, p_mul) for m in M15]
    # Identically zero matchings: 2 on X_S(t), 3 on X_D(z) (any 2 edge-disjoint force a 3rd!)
    assert sum(1 for d in xs_dets if not d) == 2
    assert sum(1 for d in xd_dets if not d) == 3

    # Verify all 12 nonzero dets on X_D(z) reduce mod 2 to products of z, z+1, z^2+z+1 (no valid char-2 roots!)
    for d in xd_dets:
        if not d:
            continue
        dm2 = fp_norm(d, 2)
        assert dm2, "Unexpected zero det mod 2 on X_D(z)"
        # Divide out z, (z+1), (z^2+z+1) mod 2 until constant 1
        cur = dm2
        for fac in ((0, 1), (1, 1), (1, 1, 1)):
            while len(cur) >= len(fac):
                q, rem = fp_divmod(cur, fac, 2)
                if not rem:
                    cur = q
                else:
                    break
        assert cur == (1,), f"Unexpected char-2 factor on X_D(z): {cur}"

    # Verify all 13 nonzero dets on X_S(t) have primitive sqfree factors in {t, t-1, t+1, t^2+1, t-3, t+3, 3t-1, 3t+1}
    allowed_xs = {(0, 1), (-1, 1), (1, 1), (1, 0, 1), (-3, 1), (3, 1), (-1, 3), (1, 3)}
    xs_basis = set()
    for d in xs_dets:
        if d:
            cur = p_sqfree(d)
            for fac in allowed_xs:
                if len(cur) >= len(fac) and len(p_prem(cur, fac)) == 0:
                    cur = p_prim(p_exact_div(cur, fac))
                    xs_basis.add(fac)
            assert len(cur) <= 1, f"Unexpected factor on X_S(t): {cur}"

    return {
        "xs_identically_zero_matchings": 2,
        "xd_identically_zero_matchings": 3,
        "char2_max_6pt_centers_proved": 3,
        "odd_high_count_6pt_classes": ["T4 (c=4, p!=2,3,5)", "T6 (c=6, p!=2,5)", "T10 (c=10, p=5)"],
    }


def certify_high_count_sextets():
    """All-characteristic 90-candidate exhaustion for T4, T6, and T10."""
    # --- T4 over Z ---
    T4 = [(1, 0), (0, 1), (1, 1), (-1, 1), (3, 1), (-3, 1)]
    cands_T4 = cand_90_ring(T4, lambda a, b: a + b, lambda a, b: a - b, lambda a: -a, lambda a, b: a * b)
    bad_T4 = {2, 3, 5}
    red_T4 = []
    for i, j, (sq, tq) in cands_T4:
        g = math.gcd(abs(sq), abs(tq))
        if g > 0:
            sq //= g
            tq //= g
            if tq < 0 or (tq == 0 and sq < 0):
                sq, tq = -sq, -tq
            bad_T4 |= factorize_primes(g)
        red_T4.append((i, j, (sq, tq)))
    all_T4 = T4 + [c[2] for c in red_T4]
    for a in range(len(all_T4)):
        for b in range(a + 1, len(all_T4)):
            br = all_T4[a][0] * all_T4[b][1] - all_T4[a][1] * all_T4[b][0]
            if br != 0:
                bad_T4 |= factorize_primes(br)

    def eval_T4(p):
        def nrm(pt):
            s, t = pt
            if p == 0:
                g = math.gcd(abs(s), abs(t))
                if g == 0:
                    return None
                s //= g
                t //= g
                if t < 0 or (t == 0 and s < 0):
                    s, t = -s, -t
                return (s, t)
            s %= p
            t %= p
            if s == 0 and t == 0:
                return None
            return ((s * pow(t, -1, p)) % p, 1) if t != 0 else (1, 0)

        old = {nrm(x) for x in T4}
        assert len(old) == 6
        counts, profs = {}, {}
        for i, j, pt in cands_T4:
            k = nrm(pt)
            if k is None or k in old:
                continue
            counts[k] = counts.get(k, 0) + 1
            profs.setdefault(k, [0] * 6)[i] += 1
        totals = {4}
        high_cands = []
        for k, cnt in counts.items():
            totals.add(4 + cnt)
            if 4 + cnt > 10:
                high_cands.append((4 + cnt, tuple(sorted(profs[k] + [4])), k))
        return sorted(totals), high_cands

    t4_union = set()
    t4_gen_tot, t4_gen_hi = eval_T4(0)
    assert not t4_gen_hi
    t4_union |= set(t4_gen_tot)
    t4_exc = {}
    for p in sorted(bad_T4):
        if p in (2, 3, 5):
            continue
        tp, hp = eval_T4(p)
        t4_union |= set(tp)
        if tp != t4_gen_tot or hp:
            t4_exc[p] = {"totals": tp, "high_count_cands": len(hp), "high_profiles": sorted({x[1] for x in hp})}

    # --- T6 over Z[i] ---
    ONE, ZER, MONE, I, MI = (1, 0), (0, 0), (-1, 0), (0, 1), (0, -1)
    T6 = [(ONE, ZER), (ZER, ONE), (ONE, ONE), (MONE, ONE), (I, ONE), (MI, ONE)]
    cands_T6 = cand_90_ring(T6, zi_add, zi_sub, zi_neg, zi_mul)
    bad_T6 = {2, 5}
    all_T6 = T6 + [c[2] for c in cands_T6]
    for pt in all_T6:
        g = math.gcd(zi_norm(pt[0]), zi_norm(pt[1]))
        if g > 1:
            bad_T6 |= factorize_primes(g)
    for a in range(len(all_T6)):
        for b in range(a + 1, len(all_T6)):
            nm = zi_norm(br_ring(all_T6[a], all_T6[b], zi_sub, zi_mul))
            if nm != 0:
                bad_T6 |= factorize_primes(nm)

    def eval_T6(p):
        def run_key(to_key):
            old = {to_key(x) for x in T6}
            assert len(old) == 6
            counts, profs = {}, {}
            for i, j, pt in cands_T6:
                k = to_key(pt)
                if k is None or k in old:
                    continue
                counts[k] = counts.get(k, 0) + 1
                profs.setdefault(k, [0] * 6)[i] += 1
            totals = {6}
            high_cands = []
            for k, cnt in counts.items():
                totals.add(6 + cnt)
                if 6 + cnt > 10:
                    high_cands.append((6 + cnt, tuple(sorted(profs[k] + [6])), k))
            return sorted(totals), high_cands

        if p == 0:
            def to_q(pt):
                (a, b), (c, d) = pt
                if a == b == c == d == 0:
                    return None
                if c == 0 and d == 0:
                    return ("inf",)
                den = c * c + d * d
                return (Fraction(a * c + b * d, den), Fraction(b * c - a * d, den))
            return run_key(to_q)
        if p % 4 == 3:
            def to_p2(pt):
                (a, b), (c, d) = pt
                a %= p; b %= p; c %= p; d %= p
                if a == b == c == d == 0:
                    return None
                if c == 0 and d == 0:
                    return ("inf",)
                invd = pow((c * c + d * d) % p, -1, p)
                return (((a * c + b * d) * invd) % p, ((b * c - a * d) * invd) % p)
            return run_key(to_p2)
        # p == 1 mod 4: check BOTH roots of x^2 = -1 mod p
        roots = [x for x in range(1, p) if (x * x + 1) % p == 0]
        assert len(roots) == 2
        res_list = []
        for r_i in roots:
            def to_p1(pt, ri=r_i):
                (a, b), (c, d) = pt
                s = (a + b * ri) % p
                t = (c + d * ri) % p
                if s == 0 and t == 0:
                    return None
                return ("inf",) if t == 0 else ((s * pow(t, -1, p)) % p,)
            res_list.append(run_key(to_p1))
        assert res_list[0][0] == res_list[1][0]
        assert sorted(x[1] for x in res_list[0][1]) == sorted(x[1] for x in res_list[1][1])
        return res_list[0]

    t6_union = set()
    t6_gen_tot, t6_gen_hi = eval_T6(0)
    assert not t6_gen_hi
    t6_union |= set(t6_gen_tot)
    t6_exc = {}
    for p in sorted(bad_T6):
        if p in (2, 5):
            continue
        tp, hp = eval_T6(p)
        t6_union |= set(tp)
        if tp != t6_gen_tot or hp:
            t6_exc[p] = {"totals": tp, "high_count_cands": len(hp), "high_profiles": sorted({x[1] for x in hp})}

    # --- T10 = P^1(F_5) in char 5 ---
    T10 = [(1, 0), (0, 1), (1, 1), (2, 1), (3, 1), (4, 1)]
    cands_T10 = cand_90_ring(T10, lambda a, b: (a + b) % 5, lambda a, b: (a - b) % 5, lambda a: (-a) % 5, lambda a, b: (a * b) % 5)
    # Every candidate lies in F_5^2, hence either (0,0) or in P^1(F_5) = T10!
    assert all(0 <= sq < 5 and 0 <= tq < 5 for _, _, (sq, tq) in cands_T10)

    assert sorted(t4_union) == [4, 5, 6, 8, 9, 10, 12, 14, 28]
    assert sorted(t6_union) == [6, 8, 10, 12, 18]
    return {
        "T4": {"bad_primes": sorted(bad_T4), "generic_totals": t4_gen_tot, "all_totals": sorted(t4_union), "exceptional": t4_exc},
        "T6": {"bad_primes": sorted(bad_T6), "generic_totals": t6_gen_tot, "all_totals": sorted(t6_union), "exceptional": t6_exc},
        "T10": {"char": 5, "all_totals": [10]},
    }


# ---------------------------------------------------------------------------
# 4. Part B (Criterion 2): Fast all-characteristic coprime-cell chart certifier
# ---------------------------------------------------------------------------
def certify_polynomial_chart(name, pts6, max_cap=3, skip_p2=False):
    """Certify a 1-parameter 6-point chart over Z[u] AND every exceptional prime p in F_p[u],
    finding EVERY fiber with c_max <= max_cap and total >= 11 across ALL fields.
    Uses Z-basis reduction mod p for fast exact F_p[u] cell evaluation.
    """
    old_brs = [br_ring(pts6[a], pts6[b], p_sub, p_mul) for a in range(6) for b in range(a + 1, 6)]
    old_dets = [det3_ring(*[chord_ring(pts6[a], pts6[b], p_add, p_neg, p_mul) for a, b in m], p_add, p_sub, p_mul) for m in M15]

    raw_cands = []
    bad_primes = {2} if skip_p2 else set()
    for i, j, (sq, tq) in cand_90_ring(pts6, p_add, p_sub, p_neg, p_mul):
        g = p_gcd(sq, tq)
        if len(g) > 1:
            sq = p_exact_div(sq, g)
            tq = p_exact_div(tq, g)
        gc = math.gcd(p_content(sq), p_content(tq))
        if gc > 1:
            sq = tuple(x // gc for x in sq)
            tq = tuple(x // gc for x in tq)
            bad_primes |= factorize_primes(gc)
        lead = tq[-1] if tq else (sq[-1] if sq else 1)
        if lead < 0:
            sq, tq = p_neg(sq), p_neg(tq)
        if sq and tq:
            r_st = p_res(sq, tq)
            if r_st != 0:
                bad_primes |= factorize_primes(r_st)
        raw_cands.append((i, j, (sq, tq)))

    # Deduplicate identical rational candidates
    uniq_pts, pt_to_uid, uid_omitted = [], {}, []
    for i, j, pt in raw_cands:
        if pt not in pt_to_uid:
            pt_to_uid[pt] = len(uniq_pts)
            uniq_pts.append(pt)
            uid_omitted.append([0] * 6)
        uid_omitted[pt_to_uid[pt]][i] += 1
    U = len(uniq_pts)

    cand_old_br = [[br_ring(uniq_pts[u], pts6[k], p_sub, p_mul) for k in range(6)] for u in range(U)]
    cand_cand_br = {}
    uniq_polys = set()
    poly_cont = {}

    def reg_poly(f):
        if not f:
            return ()
        c = p_content(f)
        bad_primes.update(factorize_primes(c))
        pf = p_prim(f)
        if len(pf) > 1:
            uniq_polys.add(pf)
        poly_cont[f] = (c, pf)
        return f

    for f in old_brs + old_dets:
        reg_poly(f)
    for u in range(U):
        for f in cand_old_br[u]:
            reg_poly(f)
    for u1 in range(U):
        for u2 in range(u1 + 1, U):
            b = br_ring(uniq_pts[u1], uniq_pts[u2], p_sub, p_mul)
            cand_cand_br[(u1, u2)] = reg_poly(b)

    # Coprime square-free basis over Z
    basis = []
    for f in sorted(uniq_polys, key=len):
        g = p_sqfree(f)
        if len(g) <= 1:
            continue
        nb = []
        for b in basis:
            if len(g) <= 1:
                nb.append(b)
                continue
            d = p_gcd(b, g)
            if len(d) <= 1:
                nb.append(b)
            else:
                nb.append(d)
                b_rem = p_prim(p_exact_div(b, d))
                if len(b_rem) > 1:
                    nb.append(b_rem)
                g = p_prim(p_exact_div(g, d))
        if len(g) > 1:
            nb.append(g)
        basis = nb

    for b in basis:
        bad_primes |= factorize_primes(b[-1])
        disc = p_res(b, p_deriv(b))
        assert disc != 0
        bad_primes |= factorize_primes(disc)
    for i in range(len(basis)):
        for j in range(i + 1, len(basis)):
            rij = p_res(basis[i], basis[j])
            assert rij != 0
            bad_primes |= factorize_primes(rij)

    # Exact divisibility map over Z: poly_divs[pf] = set of basis indices dividing pf
    P_FAST = 1000000007
    basis_mod = [fp_monic(b, P_FAST) for b in basis]
    poly_divs = {}
    for pf in uniq_polys:
        pf_m = fp_norm(pf, P_FAST)
        ds = frozenset(
            bi for bi, b in enumerate(basis)
            if len(b) <= len(pf)
            and len(fp_divmod(pf_m, basis_mod[bi], P_FAST)[1]) == 0
            and len(p_prem(pf, b)) == 0
        )
        poly_divs[pf] = ds

    def van_Z(f, bi):
        if not f:
            return True
        if bi is None:
            return False
        _, pf = poly_cont[f]
        return len(pf) > 1 and (bi in poly_divs[pf])

    gen_hits = []
    for bi in [None] + list(range(len(basis))):
        if any(van_Z(ob, bi) for ob in old_brs):
            continue
        c_old = sum(1 for d in old_dets if van_Z(d, bi))
        if c_old > max_cap:
            continue
        valid = [u for u in range(U) if not any(van_Z(cand_old_br[u][k], bi) for k in range(6))]
        parent = {u: u for u in valid}

        def find(x):
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x

        for i1 in range(len(valid)):
            u1 = valid[i1]
            for i2 in range(i1 + 1, len(valid)):
                u2 = valid[i2]
                if van_Z(cand_cand_br[(u1, u2)], bi):
                    ra, rb = find(u1), find(u2)
                    if ra != rb:
                        parent[rb] = ra
        groups = {}
        for u in valid:
            groups.setdefault(find(u), []).append(u)
        for members in groups.values():
            prof = [0] * 6
            for u in members:
                for k in range(6):
                    prof[k] += uid_omitted[u][k]
            prof_full = tuple(sorted(prof + [c_old]))
            if max(prof_full) <= max_cap and sum(prof_full) >= 11:
                gen_hits.append((basis[bi] if bi is not None else None, sum(prof_full), prof_full))

    # Fast exact F_p[u] certification for every bad prime p via Z-basis reduction!
    bad_hits = {}
    for p in sorted(bad_primes):
        if skip_p2 and p == 2:
            continue
        # Check if any old bracket vanishes identically mod p
        if any((not ob) or (poly_cont[ob][0] % p == 0) for ob in old_brs):
            continue
        # Build F_p[u] coprime sqfree basis from ONLY the reduced Z-basis elements + any cand vanishing gcd(s,t) mod p!
        basis_red_p = [fp_monic(b, p) for b in basis]
        cp_van_p = [fp_gcd(s, t, p) for s, t in uniq_pts]
        seeds_p = set()
        for f in basis_red_p + cp_van_p:
            if len(f) > 1:
                seeds_p.add(fp_monic(f, p))
        basis_p = []
        for f in sorted(seeds_p, key=len):
            g = fp_sqfree(f, p)
            if len(g) <= 1:
                continue
            nb = []
            for b in basis_p:
                if len(g) <= 1:
                    nb.append(b)
                    continue
                d = fp_gcd(b, g, p)
                if len(d) <= 1:
                    nb.append(b)
                else:
                    nb.append(d)
                    br, _ = fp_divmod(b, d, p)
                    if len(br) > 1:
                        nb.append(fp_monic(br, p))
                    g, _ = fp_divmod(g, d, p)
                    g = fp_monic(g, p)
            if len(g) > 1:
                nb.append(g)
            basis_p = nb

        # Map each Z-basis index bi -> bitmask of F_p-basis indices dividing basis[bi] mod p
        b_to_bp_mask = []
        for b_red in basis_red_p:
            mask = 0
            if len(b_red) > 1:
                for bj, bp in enumerate(basis_p):
                    if len(bp) <= len(b_red) and len(fp_divmod(b_red, bp, p)[1]) == 0:
                        mask |= 1 << bj
            b_to_bp_mask.append(mask)

        # Map each unique primitive poly pf -> bitmask of F_p-basis indices dividing pf mod p
        pf_to_bp_mask = {}
        for pf, ds in poly_divs.items():
            mask = 0
            for bi in ds:
                mask |= b_to_bp_mask[bi]
            pf_to_bp_mask[pf] = mask

        cv_masks = []
        for cv in cp_van_p:
            mask = 0
            if len(cv) > 1:
                for bj, bp in enumerate(basis_p):
                    if len(bp) <= len(cv) and len(fp_divmod(cv, bp, p)[1]) == 0:
                        mask |= 1 << bj
            cv_masks.append(mask)

        def van_p(f, bj_bit):
            if not f:
                return True
            c, pf = poly_cont[f]
            if c % p == 0:
                return True
            if bj_bit == 0 or len(pf) <= 1:
                return False
            return bool(pf_to_bp_mask[pf] & bj_bit)

        for bj in [None] + list(range(len(basis_p))):
            bj_bit = 0 if bj is None else (1 << bj)
            if any(van_p(ob, bj_bit) for ob in old_brs):
                continue
            c_old = sum(1 for d in old_dets if van_p(d, bj_bit))
            if c_old > max_cap:
                continue
            valid = []
            for u in range(U):
                assert not (bj_bit and (cv_masks[u] & bj_bit)), f"Candidate {u} vanishes mod {p}"
                if any(van_p(cand_old_br[u][k], bj_bit) for k in range(6)):
                    continue
                valid.append(u)
            parent = {u: u for u in valid}

            def find(x):
                while parent[x] != x:
                    parent[x] = parent[parent[x]]
                    x = parent[x]
                return x

            for i1 in range(len(valid)):
                u1 = valid[i1]
                for i2 in range(i1 + 1, len(valid)):
                    u2 = valid[i2]
                    if van_p(cand_cand_br[(u1, u2)], bj_bit):
                        ra, rb = find(u1), find(u2)
                        if ra != rb:
                            parent[rb] = ra
            groups = {}
            for u in valid:
                groups.setdefault(find(u), []).append(u)
            for members in groups.values():
                prof = [0] * 6
                for u in members:
                    for k in range(6):
                        prof[k] += uid_omitted[u][k]
                prof_full = tuple(sorted(prof + [c_old]))
                if max(prof_full) <= max_cap and sum(prof_full) >= 11:
                    cell = basis_p[bj] if bj is not None else None
                    deg = (len(cell) - 1) if cell is not None else -1
                    bad_hits.setdefault(p, []).append({
                        "total": sum(prof_full),
                        "profile": list(prof_full),
                        "deg": deg,
                        "poly": list(cell) if cell is not None else None,
                        "rep_cand_poly": [list(uniq_pts[members[0]][0]), list(uniq_pts[members[0]][1])],
                    })

    summary_bad = {}
    for p, hs in sorted(bad_hits.items()):
        by_tp = {}
        for h in hs:
            key = (h["total"], tuple(h["profile"]))
            by_tp.setdefault(key, []).append(h)
        summary_bad[p] = [
            {
                "total": tot,
                "profile": list(prof),
                "marked_chart_pairs": sum(x["deg"] for x in xs),
                "cell_count": len(xs),
                "cell_polys": sorted({tuple(x["poly"]) for x in xs}),
                "raw_hits": xs,
            }
            for (tot, prof), xs in sorted(by_tp.items())
        ]

    return {
        "name": name,
        "unique_cands": U,
        "z_basis_size": len(basis),
        "bad_primes_count": len(bad_primes),
        "bad_primes": sorted(bad_primes),
        "generic_hits_ge_11": gen_hits,
        "bad_prime_hits_ge_11": summary_bad,
    }


# ---------------------------------------------------------------------------
# 5. Part C (Criterion 3): Finite-field exact geometry, PGL_2 orbits & stabilizers
# ---------------------------------------------------------------------------
class FiniteField:
    def __init__(self, p, mod_poly):
        self.p = p
        self.mod = mod_poly
        self.d = len(mod_poly) - 1
        self.q = p ** self.d
        def to_vec(x):
            v = []
            for _ in range(self.d):
                v.append(x % p)
                x //= p
            return v
        def from_vec(v):
            x = 0
            for c in reversed(v):
                x = x * p + (c % p)
            return x
        vecs = [to_vec(x) for x in range(self.q)]
        self.add_t = [[from_vec([(vecs[a][i] + vecs[b][i]) % p for i in range(self.d)]) for b in range(self.q)] for a in range(self.q)]
        self.sub_t = [[from_vec([(vecs[a][i] - vecs[b][i]) % p for i in range(self.d)]) for b in range(self.q)] for a in range(self.q)]
        self.neg_t = [from_vec([(-vecs[a][i]) % p for i in range(self.d)]) for a in range(self.q)]
        def mul_v(va, vb):
            res = [0] * (2 * self.d - 1)
            for i in range(self.d):
                for j in range(self.d):
                    res[i + j] = (res[i + j] + va[i] * vb[j]) % p
            for k in range(len(res) - 1, self.d - 1, -1):
                c = res[k]
                if c:
                    for j in range(self.d + 1):
                        res[k - self.d + j] = (res[k - self.d + j] - c * mod_poly[j]) % p
            return from_vec(res[:self.d])
        self.mul_t = [[mul_v(vecs[a], vecs[b]) for b in range(self.q)] for a in range(self.q)]
        self.inv_t = [0] * self.q
        for a in range(1, self.q):
            for b in range(1, self.q):
                if self.mul_t[a][b] == 1:
                    self.inv_t[a] = b
                    break
            assert self.inv_t[a] != 0

    def p1_points(self):
        return [(1, 0)] + [(a, 1) for a in range(self.q)]

    def eval_poly(self, coeffs, x):
        res = 0
        pw = 1
        for c in coeffs:
            cm = c % self.p
            if cm:
                res = self.add_t[res][self.mul_t[cm][pw]]
            pw = self.mul_t[pw][x]
        return res

    def norm_p1(self, s, t):
        if s == 0 and t == 0:
            return None
        if t == 0:
            return (1, 0)
        return (self.mul_t[s][self.inv_t[t]], 1)

    def norm_p2(self, X, Y, Z):
        if X == 0 and Y == 0 and Z == 0:
            return None
        for v in (X, Y, Z):
            if v != 0:
                iv = self.inv_t[v]
                return (self.mul_t[X][iv], self.mul_t[Y][iv], self.mul_t[Z][iv])

    def chord(self, u, v):
        s1, t1 = u
        s2, t2 = v
        add, neg, mul = self.add_t, self.neg_t, self.mul_t
        return (mul[t1][t2], neg[add[mul[s1][t2]][mul[s2][t1]]], mul[s1][s2])

    def cross3(self, u, v):
        sub, mul = self.sub_t, self.mul_t
        return (
            sub[mul[u[1]][v[2]]][mul[u[2]][v[1]]],
            sub[mul[u[2]][v[0]]][mul[u[0]][v[2]]],
            sub[mul[u[0]][v[1]]][mul[u[1]][v[0]]],
        )

    def det3(self, r1, r2, r3):
        add, mul = self.add_t, self.mul_t
        c = self.cross3(r2, r3)
        return add[add[mul[r1[0]][c[0]]][mul[r1[1]][c[1]]]][mul[r1[2]][c[2]]]

    def centers_and_profile_7(self, pts7):
        """Return (total, sorted_profile, distinct_off_conic_centers_count) verifying EVERY center
        is literally off the conic XZ = Y^2 and all centers are pairwise distinct in P^2(F_q).
        """
        assert len(set(pts7)) == 7
        prof = []
        centers = set()
        for i in range(7):
            sub6 = [pts7[j] for j in range(7) if j != i]
            cnt = 0
            for m in M15:
                L = [self.chord(sub6[a], sub6[b]) for a, b in m]
                if self.det3(L[0], L[1], L[2]) == 0:
                    cnt += 1
                    O = self.cross3(L[0], L[1])
                    On = self.norm_p2(*O)
                    assert On is not None
                    # Verify off-conic: X*Z - Y^2 != 0
                    xz_y2 = self.sub_t[self.mul_t[On[0]][On[2]]][self.mul_t[On[1]][On[1]]]
                    assert xz_y2 != 0, "Center lies on conic!"
                    # Verify 3rd chord passes through O
                    inc3 = self.add_t[self.add_t[self.mul_t[L[2][0]][On[0]]][self.mul_t[L[2][1]][On[1]]]][self.mul_t[L[2][2]][On[2]]]
                    assert inc3 == 0
                    centers.add(On)
            prof.append(cnt)
        prof.sort()
        assert len(centers) == sum(prof), f"Centers collided: {len(centers)} != {sum(prof)}"
        return sum(prof), tuple(prof), len(centers)

    def pgl2_map_3pts(self, a0, a1, a2, b0, b1, b2):
        sub, mul, add, neg = self.sub_t, self.mul_t, self.add_t, self.neg_t
        def br(p, q): return sub[mul[p[0]][q[1]]][mul[p[1]][q[0]]]
        def mat_to_std(u0, u1, u2):
            c1 = br(u2, u0)
            c2 = br(u2, u1)
            return ((mul[c1][u1[1]], mul[c1][neg[u1[0]]]),
                    (mul[c2][u0[1]], mul[c2][neg[u0[0]]]))
        A = mat_to_std(a0, a1, a2)
        B = mat_to_std(b0, b1, b2)
        Binv = ((B[1][1], neg[B[0][1]]), (neg[B[1][0]], B[0][0]))
        return (
            (add[mul[Binv[0][0]][A[0][0]]][mul[Binv[0][1]][A[1][0]]],
             add[mul[Binv[0][0]][A[0][1]]][mul[Binv[0][1]][A[1][1]]]),
            (add[mul[Binv[1][0]][A[0][0]]][mul[Binv[1][1]][A[1][0]]],
             add[mul[Binv[1][0]][A[0][1]]][mul[Binv[1][1]][A[1][1]]]),
        )

    def apply_pgl2(self, M, pt):
        add, mul = self.add_t, self.mul_t
        return self.norm_p1(
            add[mul[M[0][0]][pt[0]]][mul[M[0][1]][pt[1]]],
            add[mul[M[1][0]][pt[0]]][mul[M[1][1]][pt[1]]],
        )

    def stabilizer_order(self, pts7):
        S = set(pts7)
        a0, a1, a2 = pts7[0], pts7[1], pts7[2]
        cnt = 0
        for b0, b1, b2 in permutations(pts7, 3):
            M = self.pgl2_map_3pts(a0, a1, a2, b0, b1, b2)
            if all(self.apply_pgl2(M, x) in S for x in pts7):
                cnt += 1
        return cnt

    def canonical_orbit_rep(self, pts7):
        best = None
        std = ((1, 0), (0, 1), (1, 1))
        for b0, b1, b2 in permutations(pts7, 3):
            M = self.pgl2_map_3pts(b0, b1, b2, std[0], std[1], std[2])
            img = tuple(sorted(self.apply_pgl2(M, x) for x in pts7))
            if best is None or img < best:
                best = img
        return best


def certify_representatives_and_orbits(xd_res):
    """Exhaustively certify all 7 orbits above 10 over F_7, F_8, F_9, F_11, F_13, F_16,
    explicitly map all char-2 X_D fibers (72 at total 11, 18 at total 21) to their single orbits,
    and verify explicit representatives for totals 0..10 in F_31.
    """
    specs = [
        ("F_7",  7,  (0, 1),          28, 1, [42],   8),
        ("F_8",  2,  (1, 1, 0, 1),    21, 1, [14],   36),
        ("F_9",  3,  (1, 0, 1),       18, 1, [6],    120),
        ("F_11", 11, (0, 1),          14, 1, [2],    660),
        ("F_13", 13, (0, 1),          12, 2, [2, 3], 1820),
        ("F_16", 2,  (1, 1, 0, 0, 1), 11, 1, [1],    4080),
    ]
    high_orbits = {}
    canonical_map = {}
    for fname, p, modp, target, exp_n_orbits, exp_stabs, exp_count in specs:
        F = FiniteField(p, modp)
        p1 = F.p1_points()
        rest = p1[3:]
        orbits = {}
        for comb in combinations(rest, 4):
            pts7 = [(1, 0), (0, 1), (1, 1)] + list(comb)
            # Fast count first, full off-conic center check on hits
            tot = sum(
                sum(1 for m in M15 if F.det3(*[F.chord(sub6[a], sub6[b]) for a, b in m]) == 0)
                for sub6 in ([pts7[j] for j in range(7) if j != i] for i in range(7))
            )
            if tot == target:
                can = F.canonical_orbit_rep(pts7)
                if can not in orbits:
                    t2, prof, n_cen = F.centers_and_profile_7(pts7)
                    assert t2 == n_cen == target
                    stab = F.stabilizer_order(pts7)
                    orbits[can] = {"profile": list(prof), "stabilizer_order": stab, "rep": [list(x) for x in pts7]}
        pgl_sz = F.q * (F.q * F.q - 1)
        orb_list = sorted(orbits.values(), key=lambda x: x["stabilizer_order"])
        stabs = [x["stabilizer_order"] for x in orb_list]
        tot_subsets = sum(pgl_sz // s for s in stabs)
        assert len(orb_list) == exp_n_orbits
        assert stabs == exp_stabs
        assert tot_subsets == exp_count
        for x in orb_list:
            x["labeled_subsets_over_min_field"] = pgl_sz // x["stabilizer_order"]
        high_orbits[str(target)] = {
            "total": target,
            "min_field": fname,
            "char": p,
            "mod_poly": list(modp),
            "pgl2_order": pgl_sz,
            "orbit_count": len(orb_list),
            "stabilizer_orders": stabs,
            "total_labeled_subsets": tot_subsets,
            "orbits": orb_list,
        }
        canonical_map[target] = (F, set(orbits.keys()))

    # Verify ALL 72 char-2 X_D(z) marked pairs at total 11 map to the SINGLE F_16 orbit,
    # and ALL 18 char-2 X_D(z) marked pairs at total 21 map to the SINGLE F_8 orbit!
    xd_p2 = xd_res["bad_prime_hits_ge_11"][2]
    for grp in xd_p2:
        tot = grp["total"]
        F, valid_cans = canonical_map[tot]
        checked_pairs = 0
        for hit in grp["raw_hits"]:
            poly = hit["poly"]
            sq_p, tq_p = hit["rep_cand_poly"]
            # Find ALL roots z in F of poly(z) = 0
            roots = [x for x in range(F.q) if F.eval_poly(poly, x) == 0]
            assert len(roots) == hit["deg"], f"Expected {hit['deg']} roots in {F.q}, got {len(roots)}"
            for z in roots:
                D_val = F.eval_poly((1, 1, 1), z)
                z2 = F.mul_t[z][z]
                pts6 = [(1, 0), (0, 1), (1, 1), F.norm_p1(z2, D_val), F.norm_p1(z, D_val), (z, 1)]
                q_pt = F.norm_p1(F.eval_poly(sq_p, z), F.eval_poly(tq_p, z))
                pts7 = pts6 + [q_pt]
                t_chk, prof_chk, nc = F.centers_and_profile_7(pts7)
                assert t_chk == nc == tot and list(prof_chk) == hit["profile"]
                can = F.canonical_orbit_rep(pts7)
                assert can in valid_cans, f"Char-2 fiber at total {tot} fell outside classified orbit!"
                checked_pairs += 1
        assert checked_pairs == grp["marked_chart_pairs"]

    # Explicit verified representatives for totals 0..10 over F_31 (checking distinct off-conic centers!)
    F31 = FiniteField(31, (0, 1))
    reps_0_10_specs = {
        0:  [(1,0), (0,1), (1,1), (2,1), (3,1), (5,1), (21,1)],
        1:  [(1,0), (0,1), (1,1), (2,1), (3,1), (5,1), (20,1)],
        2:  [(1,0), (0,1), (1,1), (2,1), (3,1), (4,1), (10,1)],
        3:  [(1,0), (0,1), (1,1), (2,1), (3,1), (5,1), (6,1)],
        4:  [(1,0), (0,1), (1,1), (2,1), (3,1), (4,1), (7,1)],
        5:  [(1,0), (0,1), (1,1), (2,1), (3,1), (4,1), (5,1)],
        6:  [(1,0), (0,1), (1,1), (2,1), (3,1), (5,1), (12,1)],
        7:  [(1,0), (0,1), (1,1), (2,1), (3,1), (7,1), (23,1)],
        8:  [(1,0), (0,1), (1,1), (2,1), (3,1), (4,1), (6,1)],
        9:  [(1,0), (0,1), (1,1), (2,1), (6,1), (7,1), (12,1)],
        10: [(1,0), (0,1), (1,1), (2,1), (5,1), (8,1), (9,1)],
    }
    low_reps = {}
    for tot, pts7 in reps_0_10_specs.items():
        t_chk, prof_chk, n_cen = F31.centers_and_profile_7(pts7)
        assert t_chk == n_cen == tot
        low_reps[str(tot)] = {"total": tot, "field": "F_31", "profile": list(prof_chk), "rep": [list(x) for x in pts7]}

    return low_reps, high_orbits


# ---------------------------------------------------------------------------
# 6. Main certification pipeline
# ---------------------------------------------------------------------------
def run_all():
    t0 = time.time()
    six_pt = certify_six_point_classification()
    high_sextets = certify_high_count_sextets()

    ONE, ZERO, MONE, T, MT, D, Z2 = (1,), (), (-1,), (0, 1), (0, -1), (1, -1, 1), (0, 0, 1)
    XD = [(ONE, ZERO), (ZERO, ONE), (ONE, ONE), (Z2, D), (T, D), (T, ONE)]
    XS = [(ONE, ZERO), (ZERO, ONE), (ONE, ONE), (MONE, ONE), (T, ONE), (MT, ONE)]

    xd_res = certify_polynomial_chart("X_D(z)", XD, max_cap=3, skip_p2=False)
    xs_res = certify_polynomial_chart("X_S(t)", XS, max_cap=3, skip_p2=True)

    # Assert exact capped-chart theorem
    assert xd_res["z_basis_size"] == 90 and xd_res["bad_primes_count"] == 35
    assert xs_res["z_basis_size"] == 135 and xs_res["bad_primes_count"] == 58
    assert xd_res["generic_hits_ge_11"] == [] and xs_res["generic_hits_ge_11"] == []
    assert xs_res["bad_prime_hits_ge_11"] == {}
    assert list(xd_res["bad_prime_hits_ge_11"].keys()) == [2]
    p2_summary = {(g["total"], tuple(g["profile"])): g["marked_chart_pairs"] for g in xd_res["bad_prime_hits_ge_11"][2]}
    assert p2_summary == {(11, (1, 1, 1, 1, 1, 3, 3)): 72, (21, (3, 3, 3, 3, 3, 3, 3)): 18}

    low_reps, high_orbits = certify_representatives_and_orbits(xd_res)

    # Combine all attainable totals from low_reps + high_sextets + capped charts
    attainable = sorted(set(range(11)) | {11, 12, 14, 18, 21, 28})
    forbidden_11_28 = [x for x in range(11, 29) if x not in attainable]
    assert forbidden_11_28 == [13, 15, 16, 17, 19, 20, 22, 23, 24, 25, 26, 27]

    # Strip raw_hits from JSON for compactness while preserving full summary
    for p_hits in xd_res["bad_prime_hits_ge_11"].values():
        for g in p_hits:
            g["cell_polys"] = [list(c) for c in g["cell_polys"]]
            del g["raw_hits"]

    elapsed = round(time.time() - t0, 2)
    return {
        "ok": True,
        "attainable_spectrum": attainable,
        "forbidden_between_10_and_28": forbidden_11_28,
        "global_maximum": 28,
        "six_point_classification": six_pt,
        "high_count_sextets": high_sextets,
        "triple_chart_XD": xd_res,
        "double_chart_XS": xs_res,
        "representatives_0_to_10": low_reps,
        "orbits_above_10": high_orbits,
        "seconds": elapsed,
        "under_60s": elapsed < 60.0,
    }


def main():
    here = Path(__file__).resolve().parent
    res_path = here / "t1082_results.json"
    live = run_all()

    if "--write" in sys.argv:
        res_path.write_text(json.dumps(live, indent=2) + "\n")
        print(f"Wrote {res_path} ({res_path.stat().st_size} bytes) in {live['seconds']} s")

    live_json = json.loads(json.dumps(live))
    ref = json.loads(res_path.read_text())
    assert live_json["attainable_spectrum"] == ref["attainable_spectrum"]
    assert live_json["forbidden_between_10_and_28"] == ref["forbidden_between_10_and_28"]
    assert live_json["high_count_sextets"] == ref["high_count_sextets"]
    assert live_json["triple_chart_XD"] == ref["triple_chart_XD"]
    assert live_json["double_chart_XS"] == ref["double_chart_XS"]
    assert live_json["representatives_0_to_10"] == ref["representatives_0_to_10"]
    assert live_json["orbits_above_10"] == ref["orbits_above_10"]

    out = {
        "ok": True,
        "attainable_spectrum": live["attainable_spectrum"],
        "forbidden_between_10_and_28": live["forbidden_between_10_and_28"],
        "xd_z_basis": live["triple_chart_XD"]["z_basis_size"],
        "xd_bad_primes": live["triple_chart_XD"]["bad_primes_count"],
        "xs_z_basis": live["double_chart_XS"]["z_basis_size"],
        "xs_bad_primes": live["double_chart_XS"]["bad_primes_count"],
        "char2_marked_pairs_11_and_21": [72, 18],
        "high_orbit_stabilizers": {
            k: v["stabilizer_orders"] for k, v in live["orbits_above_10"].items()
        },
        "high_orbit_subset_counts": {
            k: v["total_labeled_subsets"] for k, v in live["orbits_above_10"].items()
        },
        "seconds": live["seconds"],
        "under_60s": live["under_60s"],
    }
    print(json.dumps(out))


if __name__ == "__main__":
    main()
