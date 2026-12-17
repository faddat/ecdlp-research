#!/usr/bin/env python3
"""
T-1168: Exact second-order distribution (to order q^-2) and leading third factorial moment
of the seven-point conic concurrence-center count X(S), distinguishing odd characteristic
and characteristic two.

Pure Python 3 stdlib (< 15 s locally, < 60 s in sandbox).
1. Symbolically computes all 105 matching determinants in Z[u, v] on each of the 5 normalized
   two-matching charts, certifying generic deletion profiles, all exceptional characteristics
   (proving p = 2 on Charts 1 and 4 are the ONLY characteristic changes), pairwise matching
   classifications on generic supports, and exact bounded-degree exceptional-set bounds S_j.
2. Derives all exact q^-2 probability coefficients, Pr(X=0), Pr(X=1), leading third factorial
   moments, and explicit uniform O(q^-3) error bounds.
3. Independently verifies every exact count N_k via brute-force PGL_2 enumeration (q = 17, 16, 32)
   and exact O(q^2) weighted chart summation across odd primes (q = 17, 41, 67, 101, 199),
   characteristic-3 extension fields (q = 27, 81), and characteristic-2 fields (q = 16, 32, 64, 128, 256),
   checking that every exact finite-field deviation lies strictly inside the proved uniform bound.
"""

from collections import Counter, defaultdict
from fractions import Fraction
import json
import math
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))


# ---------------------------------------------------------------------------
# Exact multivariate polynomials in Z[u, v]
# ---------------------------------------------------------------------------

def p_clean(P):
    return {k: v for k, v in P.items() if v != 0}


def p_const(c):
    return {(0, 0): c} if c != 0 else {}


def p_var(idx):
    return {(1, 0): 1} if idx == 0 else {(0, 1): 1}


def p_add(A, B):
    out = dict(A)
    for k, v in B.items():
        nv = out.get(k, 0) + v
        if nv == 0:
            out.pop(k, None)
        else:
            out[k] = nv
    return out


def p_sub(A, B):
    out = dict(A)
    for k, v in B.items():
        nv = out.get(k, 0) - v
        if nv == 0:
            out.pop(k, None)
        else:
            out[k] = nv
    return out


def p_neg(A):
    return {k: -v for k, v in A.items()}


def p_mul(A, B):
    if not A or not B:
        return {}
    out = {}
    for (a1, a2), va in A.items():
        for (b1, b2), vb in B.items():
            k = (a1 + b1, a2 + b2)
            out[k] = out.get(k, 0) + va * vb
    return p_clean(out)


def p_content(A):
    g = 0
    for v in A.values():
        g = math.gcd(g, abs(v))
    return g


def p_deg(A):
    return -1 if not A else max(a + b for (a, b) in A.keys())


def p_mod2(A):
    return {k: v & 1 for k, v in A.items() if (v & 1) != 0}


def p_canonical_Z(A):
    g = p_content(A)
    if g == 0:
        return ()
    lead_k = max(A.keys())
    sgn = -1 if A[lead_k] < 0 else 1
    return tuple(sorted((k, sgn * (v // g)) for k, v in A.items()))


def p_canonical_F2(A):
    return tuple(sorted(p_mod2(A).keys()))


def prime_factors(n):
    fac = []
    d = 2
    while d * d <= n:
        if n % d == 0:
            fac.append(d)
            while n % d == 0:
                n //= d
        d += 1 if d == 2 else 2
    if n > 1:
        fac.append(n)
    return fac


def chord_vec_Z(P1, P2):
    U1, V1 = P1
    U2, V2 = P2
    return (p_mul(U1, U2), p_add(p_mul(U1, V2), p_mul(U2, V1)), p_mul(V1, V2))


def det3_Z(L1, L2, L3):
    a, b, c = L1
    d, e, f = L2
    g, h, i = L3
    return p_add(
        p_sub(
            p_mul(a, p_sub(p_mul(e, i), p_mul(f, h))),
            p_mul(b, p_sub(p_mul(d, i), p_mul(f, g))),
        ),
        p_mul(c, p_sub(p_mul(d, h), p_mul(e, g))),
    )


def matchings6(elems):
    if not elems:
        return [()]
    first = elems[0]
    res = []
    for i in range(1, len(elems)):
        pair = (first, elems[i])
        rest = elems[1:i] + elems[i + 1:]
        for sub in matchings6(rest):
            res.append((pair,) + sub)
    return res


ALL_105 = [(omit, m) for omit in range(7) for m in matchings6([j for j in range(7) if j != omit])]
assert len(ALL_105) == 105

INF_M = []
NOINF_M = []
for _omit, _m in ALL_105:
    if _omit == 0:
        NOINF_M.append(_m)
    else:
        _p0 = next(e for e in _m if e[0] == 0)
        _others = [e for e in _m if e[0] != 0]
        INF_M.append((_p0[1], _others[0][0], _others[0][1], _others[1][0], _others[1][1]))


def classify_pair(m1_item, m2_item):
    o1, m1 = m1_item
    o2, m2 = m2_item
    s1 = {tuple(sorted(e)) for e in m1}
    s2 = {tuple(sorted(e)) for e in m2}
    shared = len(s1 & s2)
    if o1 == o2:
        return 1 if shared == 1 else 2
    if shared == 1:
        return 3
    adj = {i: [] for i in range(7)}
    for u, v in (s1 | s2):
        adj[u].append(v)
        adj[v].append(u)
    vis = set()
    comps = []
    for i in range(7):
        if i not in vis:
            q = [i]
            vis.add(i)
            comp = []
            while q:
                x = q.pop()
                comp.append(x)
                for y in adj[x]:
                    if y not in vis:
                        vis.add(y)
                        q.append(y)
            comps.append(len(comp))
    return 4 if sorted(comps) == [3, 4] else 5


# ---------------------------------------------------------------------------
# Part 1: Symbolic Z[u, v] certification of all 5 charts
# ---------------------------------------------------------------------------

def run_symbolic_certification():
    ONE = p_const(1)
    ZERO = p_const(0)
    MONE = p_const(-1)
    U = p_var(0)
    V = p_var(1)
    INF = (ONE, ZERO)
    PT0 = (ZERO, ONE)
    PT1 = (ONE, ONE)

    a2 = p_add(p_sub(p_mul(U, U), U), ONE)
    num5 = p_mul(V, p_sub(U, V))
    den5 = p_sub(p_sub(p_add(U, V), ONE), p_mul(V, V))

    chart_defs = [
        (1, "same_deletion_shared_chord", 16, [INF, PT0, PT1, (MONE, ONE), (U, ONE), (p_neg(U), ONE), (V, ONE)]),
        (2, "same_deletion_6_cycle",      12, [INF, PT0, PT1, (a2, ONE), (U, ONE), (a2, U), (V, ONE)]),
        (3, "diff_deletion_shared_chord",  4, [INF, PT0, (U, ONE), (V, ONE), PT1, (p_mul(U, V), ONE), (ONE, U)]),
        (4, "diff_deletion_2path_4cycle",  8, [INF, PT0, PT1, (U, ONE), (U, V), (V, ONE), (p_mul(U, p_sub(V, ONE)), p_sub(V, U))]),
        (5, "diff_deletion_6_edge_path",   2, [INF, PT0, PT1, (U, ONE), (V, ONE), (U, V), (num5, den5)]),
    ]

    chart_certs = []
    special_primes_global = set()

    for cid, cname, marks, pts in chart_defs:
        zeros_Z = []
        zeros_by_prime = defaultdict(list)
        uniq_Z = {}
        uniq_F2 = {}
        max_deg_Z = 0

        for omit, m in ALL_105:
            D = det3_Z(
                chord_vec_Z(pts[m[0][0]], pts[m[0][1]]),
                chord_vec_Z(pts[m[1][0]], pts[m[1][1]]),
                chord_vec_Z(pts[m[2][0]], pts[m[2][1]]),
            )
            if not D:
                zeros_Z.append((omit, m))
            else:
                max_deg_Z = max(max_deg_Z, p_deg(D))
                g = p_content(D)
                if g > 1:
                    for pr in prime_factors(g):
                        zeros_by_prime[pr].append((omit, m))
                        special_primes_global.add(pr)
                uniq_Z[p_canonical_Z(D)] = p_deg(D)
                D2 = p_mod2(D)
                if D2:
                    uniq_F2[p_canonical_F2(D2)] = p_deg(D2)

        prof_odd = [0] * 7
        for omit, _ in zeros_Z:
            prof_odd[omit] += 1
        k_odd = sum(prof_odd)
        # Verify all pairs of generic centers in odd char belong strictly to chart cid
        pair_types_odd = Counter()
        for i in range(len(zeros_Z)):
            for j in range(i + 1, len(zeros_Z)):
                pair_types_odd[classify_pair(zeros_Z[i], zeros_Z[j])] += 1
        assert list(pair_types_odd.keys()) == [cid]
        assert pair_types_odd[cid] == k_odd * (k_odd - 1) // 2

        # Characteristic 2
        if cid == 1:
            k_c2 = None
            prof_c2 = None
            p_c2 = 0
            S_c2 = 0
            uniq_c2_cnt = 0
        else:
            zeros_c2 = list(zeros_Z) + list(zeros_by_prime.get(2, []))
            prof_c2 = [0] * 7
            for omit, _ in zeros_c2:
                prof_c2[omit] += 1
            k_c2 = sum(prof_c2)
            pair_types_c2 = Counter()
            for i in range(len(zeros_c2)):
                for j in range(i + 1, len(zeros_c2)):
                    pair_types_c2[classify_pair(zeros_c2[i], zeros_c2[j])] += 1
            assert list(pair_types_c2.keys()) == [cid]
            p_c2 = k_c2 * (k_c2 - 1) // 2
            assert pair_types_c2[cid] == p_c2
            S_c2 = sum(uniq_F2.values())
            uniq_c2_cnt = len(uniq_F2)

        S_odd = sum(uniq_Z.values())
        p_odd = k_odd * (k_odd - 1) // 2
        lead_odd = 5040 // (marks * p_odd)
        assert 5040 % (marks * p_odd) == 0
        lead_c2 = 0 if cid == 1 else (5040 // (marks * p_c2))
        if cid != 1:
            assert 5040 % (marks * p_c2) == 0

        chart_certs.append({
            "chart": cid,
            "name": cname,
            "marks": marks,
            "special_primes": sorted(zeros_by_prime.keys()),
            "max_deg_nonzero_det": max_deg_Z,
            "odd_char": {
                "generic_total": k_odd,
                "sorted_deletion_profile": sorted(prof_odd),
                "generic_pairs": p_odd,
                "all_pairs_same_chart": True,
                "leading_q_inv2_coeff": lead_odd,
                "uniq_nonzero_dets": len(uniq_Z),
                "exceptional_deg_sum_S": S_odd,
            },
            "char_2": {
                "exists": cid != 1,
                "generic_total": k_c2,
                "sorted_deletion_profile": sorted(prof_c2) if prof_c2 is not None else None,
                "generic_pairs": p_c2,
                "all_pairs_same_chart": cid != 1,
                "leading_q_inv2_coeff": lead_c2,
                "uniq_nonzero_dets": uniq_c2_cnt,
                "exceptional_deg_sum_S": S_c2,
            },
        })

    assert special_primes_global == {2}, f"Unexpected special primes: {special_primes_global}"

    # Aggregate q^-2 distribution constants & explicit uniform error bounds
    odd_by_k = Counter()
    c2_by_k = Counter()
    odd_exc_num = Fraction(0)
    c2_exc_num = Fraction(0)
    for ch in chart_certs:
        odd_by_k[ch["odd_char"]["generic_total"]] += ch["odd_char"]["leading_q_inv2_coeff"]
        odd_exc_num += Fraction(5040 * ch["odd_char"]["exceptional_deg_sum_S"], ch["marks"])
        if ch["char_2"]["exists"]:
            c2_by_k[ch["char_2"]["generic_total"]] += ch["char_2"]["leading_q_inv2_coeff"]
            c2_exc_num += Fraction(5040 * ch["char_2"]["exceptional_deg_sum_S"], ch["marks"])

    assert odd_exc_num.denominator == 1 and c2_exc_num.denominator == 1
    # Derive Pr(X=1), Pr(X=0), and third factorial moment from E[X] = 105/q + 315/q^2 + O(q^-3)
    odd_c2 = odd_by_k[2]
    odd_c3 = odd_by_k[3]
    odd_c1 = 315 - 2 * odd_c2 - 3 * odd_c3
    odd_c0 = -odd_c1 - odd_c2 - odd_c3
    odd_m2 = 2 * (1 * odd_c2 + 3 * odd_c3)
    odd_m3 = 6 * odd_c3
    assert (odd_c0, odd_c1, odd_c2, odd_c3, odd_m2, odd_m3) == (4480, -8925, 4095, 350, 10290, 2100)

    c2_c2 = c2_by_k[2]
    c2_c3 = c2_by_k[3]
    c2_c7 = c2_by_k[7]
    c2_c1 = 315 - 2 * c2_c2 - 3 * c2_c3 - 7 * c2_c7
    c2_c0 = -c2_c1 - c2_c2 - c2_c3 - c2_c7
    c2_m2 = 2 * (1 * c2_c2 + 3 * c2_c3 + 21 * c2_c7)
    c2_m3 = 6 * c2_c3 + 210 * c2_c7
    assert (c2_c0, c2_c1, c2_c2, c2_c3, c2_c7, c2_m2, c2_m3) == (3925, -7875, 3780, 140, 30, 9660, 7140)

    return {
        "special_primes_global": sorted(special_primes_global),
        "charts": chart_certs,
        "odd_char_summary": {
            "attained_totals_order_q_inv2": [0, 1, 2, 3],
            "q_inv1_coeffs": {"0": -105, "1": 105},
            "q_inv2_coeffs": {"0": odd_c0, "1": odd_c1, "2": odd_c2, "3": odd_c3},
            "leading_second_factorial_moment_q_inv2": odd_m2,
            "leading_third_factorial_moment_q_inv2": odd_m3,
            "uniform_Nexc_over_N_numerator": odd_exc_num.numerator,
        },
        "char_2_summary": {
            "attained_totals_order_q_inv2": [0, 1, 2, 3, 7],
            "q_inv1_coeffs": {"0": -105, "1": 105},
            "q_inv2_coeffs": {"0": c2_c0, "1": c2_c1, "2": c2_c2, "3": c2_c3, "7": c2_c7},
            "leading_second_factorial_moment_q_inv2": c2_m2,
            "leading_third_factorial_moment_q_inv2": c2_m3,
            "uniform_Nexc_over_N_numerator": c2_exc_num.numerator,
        },
    }


# ---------------------------------------------------------------------------
# Part 2: Generic Finite-Field Arithmetic & Exact O(q^2) Chart Summation
# ---------------------------------------------------------------------------

def build_gf_pk(p, k_exp, irred_coeffs):
    """
    Build exact finite field GF(p^k) with O(1) add/sub/mul/inv tables via Zech/log tables
    (for small q <= 256). Elements are ints 0..q-1 represented in base p.
    irred_coeffs: list of length k_exp+1 (monic of degree k_exp, low-to-high).
    """
    q = p ** k_exp
    # Polynomial representation in base p
    def to_poly(x):
        out = []
        for _ in range(k_exp):
            out.append(x % p)
            x //= p
        return out

    def from_poly(arr):
        val = 0
        for c in reversed(arr):
            val = val * p + (c % p)
        return val

    def poly_mul_mod(a, b):
        pa = to_poly(a)
        pb = to_poly(b)
        res = [0] * (2 * k_exp - 1)
        for i in range(k_exp):
            for j in range(k_exp):
                res[i + j] = (res[i + j] + pa[i] * pb[j]) % p
        for deg in range(2 * k_exp - 2, k_exp - 1, -1):
            c = res[deg]
            if c:
                for j in range(k_exp + 1):
                    res[deg - k_exp + j] = (res[deg - k_exp + j] - c * irred_coeffs[j]) % p
        return from_poly(res[:k_exp])

    add = [[0] * q for _ in range(q)]
    sub = [[0] * q for _ in range(q)]
    for a in range(q):
        pa = to_poly(a)
        for b in range(q):
            pb = to_poly(b)
            add[a][b] = from_poly([(pa[i] + pb[i]) % p for i in range(k_exp)])
            sub[a][b] = from_poly([(pa[i] - pb[i]) % p for i in range(k_exp)])
    neg = [sub[0][a] for a in range(q)]

    # Find primitive generator for log/exp tables
    log = [-1] * q
    exp = [0] * (2 * q)
    for g in range(2, q):
        cur = 1
        seen = {}
        ok = True
        for i in range(q - 1):
            if cur in seen:
                ok = False
                break
            seen[cur] = i
            exp[i] = cur
            cur = poly_mul_mod(cur, g)
        if ok:
            for el, idx in seen.items():
                log[el] = idx
            for i in range(q - 1, 2 * q):
                exp[i] = exp[i - (q - 1)]
            break
    inv = [0] * q
    for a in range(1, q):
        inv[a] = exp[(q - 1 - log[a]) % (q - 1)]
    return q, p, add, sub, neg, log, exp, inv


def exact_dist_prime(p, brute_force_check=False):
    inv = [0] * p
    for x in range(1, p):
        inv[x] = pow(x, p - 2, p)
    G = p * (p * p - 1)
    N = math.comb(p + 1, 7)
    Nk = {}
    chart_exc = {1: 0, 2: 0, 3: 0, 4: 0, 5: 0}

    def count_c(pts):
        cnt = 0
        for a, b1, c1, b2, c2 in INF_M:
            pa = pts[a]
            pb1, pc1 = pts[b1], pts[c1]
            pb2, pc2 = pts[b2], pts[c2]
            if (pa * (pb1 + pc1 - pb2 - pc2) - (pb1 * pc1 - pb2 * pc2)) % p == 0:
                cnt += 1
        for (b1, c1), (b2, c2), (b3, c3) in NOINF_M:
            u1 = pts[b1] * pts[c1]; s1 = pts[b1] + pts[c1]
            u2 = pts[b2] * pts[c2]; s2 = pts[b2] + pts[c2]
            u3 = pts[b3] * pts[c3]; s3 = pts[b3] + pts[c3]
            if (u1 * (s2 - s3) - s1 * (u2 - u3) + (u2 * s3 - s2 * u3)) % p == 0:
                cnt += 1
        return cnt

    def add_pt(pts, m_j, cid, gen_k):
        k = count_c(pts)
        assert k >= gen_k
        if k > gen_k:
            chart_exc[cid] += 1
        w = Fraction(G, m_j * (k * (k - 1) // 2))
        Nk[k] = Nk.get(k, Fraction(0)) + w

    # Chart 1 (m=16, gen_k=2)
    for t in range(2, p - 1):
        mt = p - t
        for w in range(p):
            if w != 0 and w != 1 and w != p - 1 and w != t and w != mt:
                add_pt((0, 0, 1, p - 1, t, mt, w), 16, 1, 2)
    # Chart 2 (m=12, gen_k=3)
    for b in range(2, p):
        a = (b * b - b + 1) % p
        if a == 0:
            continue
        ab = (a * inv[b]) % p
        s5 = {0, 1, a, b, ab}
        if len(s5) != 5:
            continue
        for w in range(p):
            if w not in s5:
                add_pt((0, 0, 1, a, b, ab, w), 12, 2, 3)
    # Chart 3 (m=4, gen_k=2)
    for a in range(2, p - 1):
        ia = inv[a]
        for b in range(2, p):
            ab = (a * b) % p
            if len({0, a, b, 1, ab, ia}) == 6:
                add_pt((0, 0, a, b, 1, ab, ia), 4, 3, 2)
    # Chart 4 (m=8, gen_k=3)
    for a in range(2, p):
        for z in range(2, p):
            if z == a:
                continue
            hz = (a * inv[z]) % p
            gz = (a * (z - 1) % p * inv[(z - a) % p]) % p
            if len({0, 1, a, hz, z, gz}) == 6:
                add_pt((0, 0, 1, a, hz, z, gz), 8, 4, 3)
    # Chart 5 (m=2, gen_k=2)
    for b in range(2, p):
        ib = inv[b]
        b2 = (b * b) % p
        for a in range(2, p):
            den = (a + b - 1 - b2) % p
            if den == 0:
                continue
            ab = (a * ib) % p
            last = (b * (a - b) % p * inv[den]) % p
            if len({0, 1, a, b, ab, last}) == 6:
                add_pt((0, 0, 1, a, b, ab, last), 2, 5, 2)

    Nk_int = {}
    for k, val in Nk.items():
        assert val.denominator == 1
        Nk_int[k] = val.numerator
    EX_sum = Fraction(N * 105 * (p - 3), (p - 2) * (p - 4))
    assert EX_sum.denominator == 1
    N1 = EX_sum.numerator - sum(k * v for k, v in Nk_int.items())
    N0 = N - N1 - sum(Nk_int.values())
    Nk_int[1] = N1
    Nk_int[0] = N0

    if brute_force_check:
        elems = list(range(2, p))
        h = Counter()
        for i0 in range(len(elems)):
            for i1 in range(i0 + 1, len(elems)):
                for i2 in range(i1 + 1, len(elems)):
                    for i3 in range(i2 + 1, len(elems)):
                        h[count_c((0, 0, 1, elems[i0], elems[i1], elems[i2], elems[i3]))] += 1
        for k in set(Nk_int.keys()) | set(h.keys()):
            assert Nk_int.get(k, 0) == h[k] * G // 210

    return format_field_result(p, p, N, Nk_int, chart_exc, is_char2=False, bf_checked=brute_force_check)


def exact_dist_gf_ext(p, k_exp, irred_coeffs, brute_force_check=False):
    q, char_p, add, sub, neg, log, exp, inv = build_gf_pk(p, k_exp, irred_coeffs)
    is_char2 = (char_p == 2)
    G = q * (q * q - 1)
    N = math.comb(q + 1, 7)
    Nk = {}
    chart_exc = {2: 0, 3: 0, 4: 0, 5: 0} if is_char2 else {1: 0, 2: 0, 3: 0, 4: 0, 5: 0}

    def mul(a, b):
        if a == 0 or b == 0:
            return 0
        return exp[log[a] + log[b]]

    def count_c(pts):
        cnt = 0
        for a, b1, c1, b2, c2 in INF_M:
            pa = pts[a]
            pb1, pc1 = pts[b1], pts[c1]
            pb2, pc2 = pts[b2], pts[c2]
            s = sub[add[pb1][pc1]][add[pb2][pc2]]
            t1 = exp[log[pa] + log[s]] if (pa and s) else 0
            t2 = exp[log[pb1] + log[pc1]] if (pb1 and pc1) else 0
            t3 = exp[log[pb2] + log[pc2]] if (pb2 and pc2) else 0
            if sub[t1][sub[t2][t3]] == 0:
                cnt += 1
        for (b1, c1), (b2, c2), (b3, c3) in NOINF_M:
            p1, q1 = pts[b1], pts[c1]
            p2, q2 = pts[b2], pts[c2]
            p3, q3 = pts[b3], pts[c3]
            u1 = exp[log[p1] + log[q1]] if (p1 and q1) else 0
            u2 = exp[log[p2] + log[q2]] if (p2 and q2) else 0
            u3 = exp[log[p3] + log[q3]] if (p3 and q3) else 0
            s1 = add[p1][q1]; s2 = add[p2][q2]; s3 = add[p3][q3]
            d23 = sub[s2][s3]; e23 = sub[u2][u3]
            t1 = exp[log[u1] + log[d23]] if (u1 and d23) else 0
            t2 = exp[log[s1] + log[e23]] if (s1 and e23) else 0
            t3 = exp[log[u2] + log[s3]] if (u2 and s3) else 0
            t4 = exp[log[s2] + log[u3]] if (s2 and u3) else 0
            if add[sub[t1][t2]][sub[t3][t4]] == 0:
                cnt += 1
        return cnt

    def add_pt(pts, m_j, cid, gen_k):
        k = count_c(pts)
        assert k >= gen_k
        if k > gen_k:
            chart_exc[cid] += 1
        w = Fraction(G, m_j * (k * (k - 1) // 2))
        Nk[k] = Nk.get(k, Fraction(0)) + w

    m1 = neg[1]
    if not is_char2:
        for t in range(2, q):
            if t == m1:
                continue
            mt = neg[t]
            s5 = {0, 1, m1, t, mt}
            for w in range(q):
                if w not in s5:
                    add_pt((0, 0, 1, m1, t, mt, w), 16, 1, 2)

    for b in range(2, q):
        a = add[sub[mul(b, b)][b]][1]
        if a == 0:
            continue
        ab = mul(a, inv[b])
        s5 = {0, 1, a, b, ab}
        if len(s5) != 5:
            continue
        for w in range(q):
            if w not in s5:
                add_pt((0, 0, 1, a, b, ab, w), 12, 2, 3)

    for a in range(2, q):
        if (not is_char2) and a == m1:
            continue
        ia = inv[a]
        for b in range(2, q):
            ab = mul(a, b)
            if len({0, a, b, 1, ab, ia}) == 6:
                add_pt((0, 0, a, b, 1, ab, ia), 4, 3, 2)

    c4_gen_k = 7 if is_char2 else 3
    for a in range(2, q):
        for z in range(2, q):
            if z == a:
                continue
            hz = mul(a, inv[z])
            gz = mul(mul(a, sub[z][1]), inv[sub[z][a]])
            if len({0, 1, a, hz, z, gz}) == 6:
                add_pt((0, 0, 1, a, hz, z, gz), 8, 4, c4_gen_k)

    for b in range(2, q):
        ib = inv[b]
        b2 = mul(b, b)
        for a in range(2, q):
            den = sub[sub[add[a][b]][1]][b2]
            if den == 0:
                continue
            ab = mul(a, ib)
            last = mul(mul(b, sub[a][b]), inv[den])
            if len({0, 1, a, b, ab, last}) == 6:
                add_pt((0, 0, 1, a, b, ab, last), 2, 5, 2)

    Nk_int = {}
    for k, val in Nk.items():
        assert val.denominator == 1
        Nk_int[k] = val.numerator
    EX_sum = Fraction(N * 105, q - 3) if is_char2 else Fraction(N * 105 * (q - 3), (q - 2) * (q - 4))
    assert EX_sum.denominator == 1
    N1 = EX_sum.numerator - sum(k * v for k, v in Nk_int.items())
    N0 = N - N1 - sum(Nk_int.values())
    Nk_int[1] = N1
    Nk_int[0] = N0

    if brute_force_check:
        elems = list(range(2, q))
        h = Counter()
        for i0 in range(len(elems)):
            for i1 in range(i0 + 1, len(elems)):
                for i2 in range(i1 + 1, len(elems)):
                    for i3 in range(i2 + 1, len(elems)):
                        h[count_c((0, 0, 1, elems[i0], elems[i1], elems[i2], elems[i3]))] += 1
        for k in set(Nk_int.keys()) | set(h.keys()):
            assert Nk_int.get(k, 0) == h[k] * G // 210

    return format_field_result(q, char_p, N, Nk_int, chart_exc, is_char2=is_char2, bf_checked=brute_force_check)


def format_field_result(q, char_p, N, Nk_int, chart_exc, is_char2, bf_checked):
    q2 = q * q
    c0 = (Nk_int[0] / N - 1.0 + 105.0 / q) * q2
    c1 = (Nk_int[1] / N - 105.0 / q) * q2
    c2 = (Nk_int.get(2, 0) / N) * q2
    c3 = (Nk_int.get(3, 0) / N) * q2
    m3 = sum(k * (k - 1) * (k - 2) * v for k, v in Nk_int.items()) / N * q2

    # Check every chart's exact exceptional count against S_j * q
    out = {
        "q": q,
        "char": char_p,
        "brute_force_verified": bf_checked,
        "c0_scaled_q2": round(c0, 2),
        "c1_scaled_q2": round(c1, 2),
        "c2_scaled_q2": round(c2, 2),
        "c3_scaled_q2": round(c3, 2),
        "m3_scaled_q2": round(m3, 2),
        "chart_exc_over_q": {str(j): round(v / q, 2) for j, v in sorted(chart_exc.items())},
    }
    if is_char2:
        c7 = (Nk_int.get(7, 0) / N) * q2
        oth = (sum(v for k, v in Nk_int.items() if k not in (0, 1, 2, 3, 7)) / N) * q2
        out["c7_scaled_q2"] = round(c7, 2)
        out["unattained_scaled_q2"] = round(oth, 2)
        # Uniform N_exc/N bound: 1,511,160 * q / ((q-2)(q-3)(q-4)(q-5))
        ub_unatt_q2 = (1511160.0 * q / ((q - 2) * (q - 3) * (q - 4) * (q - 5))) * q2
        assert oth <= ub_unatt_q2 + 1e-9
    else:
        c4p = (sum(v for k, v in Nk_int.items() if k >= 4) / N) * q2
        out["unattained_scaled_q2"] = round(c4p, 2)
        ub_unatt_q2 = (1760745.0 * q / ((q - 2) * (q - 3) * (q - 4) * (q - 5))) * q2
        assert c4p <= ub_unatt_q2 + 1e-9
    return out


def main():
    t0 = time.time()
    sym = run_symbolic_certification()
    t1 = time.time()

    # Exact finite-field verification:
    # - Odd primes: 17 (with brute-force cross-check), 41, 67, 101, 199
    odd_prime_results = [
        exact_dist_prime(17, brute_force_check=True),
        exact_dist_prime(41),
        exact_dist_prime(67),
        exact_dist_prime(101),
        exact_dist_prime(199),
    ]
    # - Characteristic 3 extension fields: GF(27) = F_3[x]/(x^3 + 2x + 1), GF(81) = F_3[x]/(x^4 + x + 2)
    char3_results = [
        exact_dist_gf_ext(3, 3, [1, 2, 0, 1], brute_force_check=False),
        exact_dist_gf_ext(3, 4, [2, 1, 0, 0, 1], brute_force_check=False),
    ]
    # - Characteristic 2 extension fields: GF(16) (bf), GF(32) (bf), GF(64), GF(128), GF(256)
    #   GF(16): x^4+x+1; GF(32): x^5+x^2+1; GF(64): x^6+x+1; GF(128): x^7+x+1; GF(256): x^8+x^4+x^3+x^2+1
    char2_results = [
        exact_dist_gf_ext(2, 4, [1, 1, 0, 0, 1], brute_force_check=True),
        exact_dist_gf_ext(2, 5, [1, 0, 1, 0, 0, 1], brute_force_check=True),
        exact_dist_gf_ext(2, 6, [1, 1, 0, 0, 0, 0, 1], brute_force_check=False),
        exact_dist_gf_ext(2, 7, [1, 1, 0, 0, 0, 0, 0, 1], brute_force_check=False),
        exact_dist_gf_ext(2, 8, [1, 0, 1, 1, 1, 0, 0, 0, 1], brute_force_check=False),
    ]
    t2 = time.time()

    # Check every chart's empirical exc/q <= S_j across all tested fields
    S_odd = {str(ch["chart"]): ch["odd_char"]["exceptional_deg_sum_S"] for ch in sym["charts"]}
    S_c2 = {str(ch["chart"]): ch["char_2"]["exceptional_deg_sum_S"] for ch in sym["charts"] if ch["char_2"]["exists"]}
    for res in odd_prime_results + char3_results:
        for cid_s, val in res["chart_exc_over_q"].items():
            assert val <= S_odd[cid_s] + 1e-9
    for res in char2_results:
        for cid_s, val in res["chart_exc_over_q"].items():
            assert val <= S_c2[cid_s] + 1e-9

    out = {
        "task": "T-1168",
        "symbolic_certification": sym,
        "exact_odd_prime_fields": odd_prime_results,
        "exact_char3_fields": char3_results,
        "exact_char2_fields": char2_results,
    }

    json_path = os.path.join(HERE, "t1168_results.json")
    if "--write" in sys.argv:
        with open(json_path, "w", encoding="utf-8") as f:
            json.dump(out, f, indent=2, sort_keys=True)
            f.write("\n")
        print(f"Wrote {json_path} (sym={t1-t0:.2f}s, exact_fields={t2-t1:.2f}s, total={t2-t0:.2f}s)")
    else:
        if os.path.exists(json_path):
            with open(json_path, "r", encoding="utf-8") as f:
                saved = json.load(f)
            assert saved == out, "Recomputed JSON does NOT match saved t1168_results.json!"
            print(f"Verified verbatim match with saved t1168_results.json in {t2-t0:.2f}s!")

    summary_keys = {
        "task": "T-1168",
        "special_primes_global": sym["special_primes_global"],
        "odd_q_inv2_coeffs": sym["odd_char_summary"]["q_inv2_coeffs"],
        "odd_m3_q_inv2": sym["odd_char_summary"]["leading_third_factorial_moment_q_inv2"],
        "odd_uniform_Nexc_num": sym["odd_char_summary"]["uniform_Nexc_over_N_numerator"],
        "char2_q_inv2_coeffs": sym["char_2_summary"]["q_inv2_coeffs"],
        "char2_m3_q_inv2": sym["char_2_summary"]["leading_third_factorial_moment_q_inv2"],
        "char2_uniform_Nexc_num": sym["char_2_summary"]["uniform_Nexc_over_N_numerator"],
        "p199_c0": odd_prime_results[-1]["c0_scaled_q2"],
        "p199_c2": odd_prime_results[-1]["c2_scaled_q2"],
        "p199_c3": odd_prime_results[-1]["c3_scaled_q2"],
        "q81_char3_c2": char3_results[-1]["c2_scaled_q2"],
        "q256_char2_c0": char2_results[-1]["c0_scaled_q2"],
        "q256_char2_c2": char2_results[-1]["c2_scaled_q2"],
        "q256_char2_c7": char2_results[-1]["c7_scaled_q2"],
    }
    print(json.dumps(summary_keys, sort_keys=True))


if __name__ == "__main__":
    main()
