#!/usr/bin/env python3
"""Self-contained pure-stdlib generator and verifier for T-1066:
CM lift-height coverage over Q (y^2 = x^3 + b, ranks 1-3) vs non-CM curves of equal rank.

Usage:
  python3 verify_t1066.py          # verify live recomputation against t1066_results.json (prints JSON)
  python3 verify_t1066.py --write  # regenerate t1066_results.json and run full self-verification
"""

import hashlib
import itertools
import json
import math
import statistics
import sys
import time
from fractions import Fraction
from pathlib import Path

# ---------------------------------------------------------------------------
# 1. Curve catalog: >=3 CM curves y^2=x^3+b and >=1 non-CM curve at each rank 1, 2, 3
# ---------------------------------------------------------------------------
CURVE_SPECS = [
    # Rank 1: 3 CM + 2 non-CM
    ("cm_r1_b-2",      True,  (0, 0, 0,  0,  -2), [(3, 5)],                        "y^2 = x^3 - 2"),
    ("cm_r1_b2",       True,  (0, 0, 0,  0,   2), [(-1, 1)],                       "y^2 = x^3 + 2"),
    ("cm_r1_b3",       True,  (0, 0, 0,  0,   3), [(1, 2)],                        "y^2 = x^3 + 3"),
    ("37a1",           False, (0, 0, 1, -1,   0), [(0, 0)],                        "y^2 + y = x^3 - x"),
    ("43a1",           False, (0, 1, 1,  0,   0), [(0, 0)],                        "y^2 + y = x^3 + x^2"),
    # Rank 2: 4 CM + 4 non-CM
    ("cm_r2_b17",      True,  (0, 0, 0,  0,  17), [(-2, 3), (-1, 4)],              "y^2 = x^3 + 17"),
    ("cm_r2_b-11",     True,  (0, 0, 0,  0, -11), [(3, 4), (15, 58)],              "y^2 = x^3 - 11"),
    ("cm_r2_b-26",     True,  (0, 0, 0,  0, -26), [(3, 1), (35, 207)],             "y^2 = x^3 - 26"),
    ("cm_r2_b-39",     True,  (0, 0, 0,  0, -39), [(10, 31), (22, 103)],           "y^2 = x^3 - 39"),
    ("389a1",          False, (0, 1, 1, -2,   0), [(-1, 1), (0, 0)],               "y^2 + y = x^3 + x^2 - 2x"),
    ("433a1",          False, (1, 0, 0,  0,   1), [(0, 1), (1, 1)],                "y^2 + xy = x^3 + 1"),
    ("ncm_r2_a-7b10",  False, (0, 0, 0, -7,  10), [(1, 2), (2, 2)],                "y^2 = x^3 - 7x + 10"),
    ("ncm_r2_a-13b13", False, (0, 0, 0,-13,  13), [(-4, 1), (1, 1)],               "y^2 = x^3 - 13x + 13"),
    # Rank 3: 3 CM + 1 non-CM
    ("cm_r3_b113",     True,  (0, 0, 0,  0, 113), [(-4, 7), (2, 11), (8, 25)],     "y^2 = x^3 + 113"),
    ("cm_r3_b316",     True,  (0, 0, 0,  0, 316), [(-6, 10), (-3, 17), (2, 18)],   "y^2 = x^3 + 316"),
    ("cm_r3_b-431",    True,  (0, 0, 0,  0,-431), [(8, 9), (11, 30), (20, 87)],    "y^2 = x^3 - 431"),
    ("5077a1",         False, (0, 0, 1, -7,   6), [(0, 2), (1, 0), (2, 0)],        "y^2 + y = x^3 - 7x + 6"),
]

# ---------------------------------------------------------------------------
# 2. Exact arithmetic proof of det H > 0 (zero floats, verified Bezout bounds)
# ---------------------------------------------------------------------------
def solve_exact_linear(M, rhs):
    n = len(M)
    A = [[Fraction(x) for x in row] + [Fraction(b)] for row, b in zip(M, rhs)]
    for col in range(n):
        piv = next(r for r in range(col, n) if A[r][col] != 0)
        A[col], A[piv] = A[piv], A[col]
        p = A[col][col]
        A[col] = [x / p for x in A[col]]
        for r in range(n):
            if r != col and A[r][col] != 0:
                f = A[r][col]
                A[r] = [A[r][j] - f * A[col][j] for j in range(n + 1)]
    return [A[i][n] for i in range(n)]


def bezout_duplication_bounds(A, B):
    """For y^2 = x^3 + A x + B (A, B in Z), construct and algebraically verify
    homogeneous degree-3 polynomials U1, V1, U2, V2 in Z[X, Z] and R > 0 such that
        U1 F + V1 G = R X^7   and   U2 F + V2 G = R Z^7,
    where x(2P) = F(X, Z) / G(X, Z). This proves unconditionally for every non-2-torsion P:
        -log(C_lower) <= h_x(2P) - 4 h_x(P) <= log(C_upper).
    """
    F = [1, 0, -2 * A, -8 * B, A * A]
    G = [0, 4, 0, 4 * A, 4 * B]
    M = [[0] * 8 for _ in range(8)]
    for i in range(4):
        for j in range(5):
            M[i + j][i] += F[j]
            M[i + j][4 + i] += G[j]
    sol1 = solve_exact_linear(M, [1, 0, 0, 0, 0, 0, 0, 0])
    sol2 = solve_exact_linear(M, [0, 0, 0, 0, 0, 0, 0, 1])

    def clear_den(sol, target_idx):
        R = 1
        for x in sol:
            R = math.lcm(R, x.denominator)
        ints = [int(x * R) for x in sol]
        g = math.gcd(R, *ints)
        R //= g
        ints = [v // g for v in ints]
        U, V = ints[:4], ints[4:]
        prod = [0] * 8
        for i in range(4):
            for j in range(5):
                prod[i + j] += U[i] * F[j] + V[i] * G[j]
        expected = [0] * 8
        expected[target_idx] = R
        assert prod == expected, "Bezout identity failed"
        return R, U, V

    R1, U1, V1 = clear_den(sol1, 0)
    R2, U2, V2 = clear_den(sol2, 7)
    R = math.lcm(R1, R2)
    s1, s2 = R // R1, R // R2
    C_lower = max(
        s1 * (sum(abs(v) for v in U1) + sum(abs(v) for v in V1)),
        s2 * (sum(abs(v) for v in U2) + sum(abs(v) for v in V2)),
    )
    C_upper = max(1 + 2 * abs(A) + 8 * abs(B) + A * A, 4 * (1 + abs(A) + abs(B)))
    return C_lower, C_upper


def _atanh_bounds(t, K):
    s = Fraction(0)
    t2 = t * t
    pw = t
    for j in range(K):
        s += pw / (2 * j + 1)
        pw *= t2
    tail = pw / ((2 * K + 1) * (1 - t2))
    return 2 * s, 2 * (s + tail)


LN2_LO, LN2_HI = _atanh_bounds(Fraction(1, 3), 14)


def exact_log_bounds(N, terms=12):
    """Exact Fraction interval [lo, hi] containing ln(N) for integer N >= 1."""
    assert isinstance(N, int) and N >= 1
    if N == 1:
        return Fraction(0), Fraction(0)
    s = max(0, N.bit_length() - 60)
    lo_m = N >> s
    hi_m = lo_m + (1 if (lo_m << s) < N else 0)
    assert (lo_m << s) <= N <= (hi_m << s)

    def _small_log(M):
        k = M.bit_length() - 1
        r = Fraction(M, 1 << k)
        t = (r - 1) / (r + 1)
        lr_lo, lr_hi = _atanh_bounds(t, terms)
        return k * LN2_LO + lr_lo, k * LN2_HI + lr_hi

    l_lo, _ = _small_log(lo_m)
    _, l_hi = _small_log(hi_m)
    return l_lo + s * LN2_LO, l_hi + s * LN2_HI


def iv_add(a, b):
    return (a[0] + b[0], a[1] + b[1])


def iv_sub(a, b):
    return (a[0] - b[1], a[1] - b[0])


def iv_mul(a, b):
    ps = (a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1])
    return (min(ps), max(ps))


def iv_scale(a, c):
    return (a[0] * c, a[1] * c) if c >= 0 else (a[1] * c, a[0] * c)


def iv_det(G, size=None):
    n = len(G) if size is None else size
    if n == 1:
        return G[0][0]
    if n == 2:
        return iv_sub(iv_mul(G[0][0], G[1][1]), iv_mul(G[0][1], G[1][0]))
    if n == 3:
        m0 = iv_sub(iv_mul(G[1][1], G[2][2]), iv_mul(G[1][2], G[2][1]))
        m1 = iv_sub(iv_mul(G[1][0], G[2][2]), iv_mul(G[1][2], G[2][0]))
        m2 = iv_sub(iv_mul(G[1][0], G[2][1]), iv_mul(G[1][1], G[2][0]))
        return iv_add(iv_sub(iv_mul(G[0][0], m0), iv_mul(G[0][1], m1)), iv_mul(G[0][2], m2))
    raise ValueError(n)


class Curve:
    def __init__(self, name, cm, a, gens, eq_str):
        self.name = name
        self.cm = cm
        self.a = a
        self.gens_int = gens
        self.gens = [(Fraction(x), Fraction(y)) for x, y in gens]
        self.rho = len(gens)
        self.eq_str = eq_str
        a1, a2, a3, a4, a6 = a
        b2 = a1 * a1 + 4 * a2
        b4 = 2 * a4 + a1 * a3
        b6 = a3 * a3 + 4 * a6
        b8 = a1 * a1 * a6 + 4 * a2 * a6 - a1 * a3 * a4 + a2 * a3 * a3 - a4 * a4
        c4 = b2 * b2 - 24 * b4
        c6 = -(b2 ** 3) + 36 * b2 * b4 - 216 * b6
        self.disc = -b2 * b2 * b8 - 8 * (b4 ** 3) - 27 * (b6 ** 2) + 9 * b2 * b4 * b6
        assert self.disc != 0
        self.j_inv = Fraction(c4 ** 3, self.disc)
        if a1 == 0 and a2 == 0 and a3 == 0:
            self.A, self.B = a4, a6
            self.to_short = lambda P: P
        else:
            self.A, self.B = -27 * c4, -54 * c6
            self.to_short = lambda P: None if P is None else (36 * P[0] + 3 * b2, 108 * (2 * P[1] + a1 * P[0] + a3))
        self.C_lower, self.C_upper = bezout_duplication_bounds(self.A, self.B)
        self.M_ab = max(1, abs(self.A), abs(self.B))
        _, self.log_Cl_hi = exact_log_bounds(self.C_lower, 10)
        _, self.log_Cu_hi = exact_log_bounds(self.C_upper, 10)
        _, self.log_M_hi = exact_log_bounds(self.M_ab, 10)

    def on(self, P):
        x, y = P
        a1, a2, a3, a4, a6 = self.a
        return y * y + a1 * x * y + a3 * y == x ** 3 + a2 * x * x + a4 * x + a6

    def on_short(self, P):
        x, y = P
        return y * y == x ** 3 + self.A * x + self.B

    def add_short(self, P, Q):
        if P is None:
            return Q
        if Q is None:
            return P
        x1, y1 = P
        x2, y2 = Q
        if x1 == x2:
            if y1 + y2 == 0:
                return None
            lam = (3 * x1 * x1 + self.A) / (2 * y1)
        else:
            lam = (y2 - y1) / (x2 - x1)
        x3 = lam * lam - x1 - x2
        y3 = lam * (x1 - x3) - y1
        return (x3, y3)

    def hhat_interval(self, Q_short, m=7):
        Q = Q_short
        for _ in range(m):
            assert Q is not None and Q[1] != 0
            Q = self.add_short(Q, Q)
        assert Q is not None and Q[1] != 0
        N = max(abs(Q[0].numerator), Q[0].denominator)
        hx_lo, hx_hi = exact_log_bounds(N, 12)
        q4 = 4 ** m
        eps_lo = (self.log_Cl_hi + Fraction(3, 4) * self.log_M_hi) / (3 * q4)
        eps_hi = self.log_Cu_hi / (3 * q4)
        return (hx_lo / q4 - eps_lo, hx_hi / q4 + eps_hi)

    def certify_exact_gram(self, m=7):
        # Verify every generator lies on E and its short model
        for g in self.gens:
            assert self.on(g), f"Generator {g} not on {self.name}"
            assert self.on_short(self.to_short(g)), f"Short map failed on {self.name}"
        if self.cm:
            assert self.j_inv == 0, f"CM curve {self.name} has j != 0"
        else:
            # Every CM elliptic curve over Q has integral j-invariant; non-integral j proves non-CM.
            assert self.j_inv.denominator > 1, f"Non-CM curve {self.name} has integral j={self.j_inv}"
        S = [self.to_short(g) for g in self.gens]
        G_iv = [[None] * self.rho for _ in range(self.rho)]
        for i in range(self.rho):
            G_iv[i][i] = self.hhat_interval(S[i], m)
        for i in range(self.rho):
            for j in range(i + 1, self.rho):
                hij = self.hhat_interval(self.add_short(S[i], S[j]), m)
                iv = iv_scale(iv_sub(iv_sub(hij, G_iv[i][i]), G_iv[j][j]), Fraction(1, 2))
                G_iv[i][j] = G_iv[j][i] = iv
        # Sylvester's criterion in exact Fraction interval arithmetic: every leading principal minor > 0!
        minors = []
        for k in range(1, self.rho + 1):
            dlo, dhi = iv_det(G_iv, k)
            assert dlo > 0, f"Leading minor {k} not rigorously positive on {self.name}: [{float(dlo)}, {float(dhi)}]"
            minors.append((dlo, dhi))
        H_mid = [[float((G_iv[i][j][0] + G_iv[i][j][1]) / 2) for j in range(self.rho)] for i in range(self.rho)]
        return G_iv, minors, H_mid


# ---------------------------------------------------------------------------
# 3. Elliptic curve arithmetic over F_p and O(sqrt(|Sub|)) HNF kernel lattice
# ---------------------------------------------------------------------------
def is_prime(n):
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = 3
    while d * d <= n:
        if n % d == 0:
            return False
        d += 2
    return True


def primes_1mod3(lo, hi):
    return [p for p in range(lo, hi + 1) if p % 3 == 1 and is_prime(p)]


def factorize(n):
    fs = []
    d = 2
    while d * d <= n:
        while n % d == 0:
            fs.append(d)
            n //= d
        d += 1 if d == 2 else 2
    if n > 1:
        fs.append(n)
    return fs


def ec_add_fp(P, Q, a, p):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    a1, a2, a3, a4, a6 = a
    if x1 == x2:
        if (y1 + y2 + a1 * x1 + a3) % p == 0:
            return None
        num = (3 * x1 * x1 + 2 * a2 * x1 + a4 - a1 * y1) % p
        den = (2 * y1 + a1 * x1 + a3) % p
    else:
        num = (y2 - y1) % p
        den = (x2 - x1) % p
    lam = (num * pow(den, -1, p)) % p
    x3 = (lam * lam + a1 * lam - a2 - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1 - a1 * x3 - a3) % p
    return (x3, y3)


def ec_neg_fp(P, a, p):
    if P is None:
        return None
    return (P[0], (-P[1] - a[0] * P[0] - a[2]) % p)


def ec_mul_fp(k, P, a, p):
    if k == 0 or P is None:
        return None
    if k < 0:
        P = ec_neg_fp(P, a, p)
        k = -k
    R = None
    Q = P
    while k:
        if k & 1:
            R = ec_add_fp(R, Q, a, p)
        Q = ec_add_fp(Q, Q, a, p)
        k >>= 1
    return R


def point_order_bsgs(P, a, p):
    if P is None:
        return 1
    w = 2 * math.isqrt(p) + 2
    lo = max(1, p + 1 - w)
    hi = p + 1 + w
    m = math.isqrt(hi - lo + 1) + 1
    baby = {}
    Q = None
    for j in range(m):
        if Q not in baby:
            baby[Q] = j
        Q = ec_add_fp(Q, P, a, p)
    step = ec_mul_fp(m, P, a, p)
    cur = ec_mul_fp(lo, P, a, p)
    M = None
    for i in range(m + 2):
        nc = ec_neg_fp(cur, a, p)
        if nc in baby:
            cand = lo + i * m + baby[nc]
            if cand > 0:
                M = cand
                break
        cur = ec_add_fp(cur, step, a, p)
    assert M is not None
    for q in set(factorize(M)):
        while M % q == 0 and ec_mul_fp(M // q, P, a, p) is None:
            M //= q
    return M


def hnf_lattice_fast(gens_int, a, p):
    """Exact HNF Z-basis of Lambda_p = ker(Z^rho -> E(F_p)), subgroup size |Sub|, and non-cyclic invariant d2."""
    rho = len(gens_int)
    Ps = [(x % p, y % p) for x, y in gens_int]
    n0 = point_order_bsgs(Ps[0], a, p)
    if rho == 1:
        return [[n0]], n0, 1

    m0 = min(n0, math.isqrt(n0) + 1)
    baby1 = {}
    Q = None
    for r0 in range(m0):
        baby1[Q] = r0
        Q = ec_add_fp(Q, Ps[0], a, p)
    step0 = ec_neg_fp(ec_mul_fp(m0, Ps[0], a, p), a, p)
    q0_lim = (n0 + m0 - 1) // m0

    def dlog_H1(T):
        cur = T
        for q0 in range(q0_lim):
            if cur in baby1:
                k = q0 * m0 + baby1[cur]
                if k < n0:
                    return k
            cur = ec_add_fp(cur, step0, a, p)
        return None

    n1 = point_order_bsgs(Ps[1], a, p)
    j1 = n1
    for q in set(factorize(n1)):
        while j1 % q == 0 and dlog_H1(ec_mul_fp(j1 // q, Ps[1], a, p)) is not None:
            j1 //= q
    k10 = dlog_H1(ec_mul_fp(j1, Ps[1], a, p))
    assert k10 is not None
    if rho == 2:
        d2 = math.gcd(n0, math.gcd(j1, k10))
        return [[n0, 0], [-k10, j1]], n0 * j1, d2

    if j1 == 1:
        def dlog_H2(T):
            k = dlog_H1(T)
            return None if k is None else (k, 0)
    else:
        m1 = min(j1, math.isqrt(j1) + 1)
        q1_lim = (j1 + m1 - 1) // m1
        baby2 = {}
        Q1 = None
        for r1 in range(m1):
            Q = Q1
            for r0 in range(m0):
                baby2[Q] = (r0, r1)
                Q = ec_add_fp(Q, Ps[0], a, p)
            Q1 = ec_add_fp(Q1, Ps[1], a, p)
        step1 = ec_neg_fp(ec_mul_fp(m1, Ps[1], a, p), a, p)

        def dlog_H2(T):
            cur1 = T
            for q1 in range(q1_lim):
                cur = cur1
                for q0 in range(q0_lim):
                    if cur in baby2:
                        r0, r1 = baby2[cur]
                        c0 = q0 * m0 + r0
                        c1 = q1 * m1 + r1
                        if c0 < n0 and c1 < j1:
                            return (c0, c1)
                    cur = ec_add_fp(cur, step0, a, p)
                cur1 = ec_add_fp(cur1, step1, a, p)
            return None

    n2 = point_order_bsgs(Ps[2], a, p)
    j2 = n2
    for q in set(factorize(n2)):
        while j2 % q == 0 and dlog_H2(ec_mul_fp(j2 // q, Ps[2], a, p)) is not None:
            j2 //= q
    res2 = dlog_H2(ec_mul_fp(j2, Ps[2], a, p))
    assert res2 is not None
    c20, c21 = res2
    # Invariant factor d2 of 3x3 integer matrix M = [[n0,0,0],[-k10,j1,0],[-c20,-c21,j2]]:
    # Since Sub <= E(F_p) has group rank <= 2, Sub ~= Z/e1 Z x Z/e2 Z where e2 = gcd(all 2x2 minors) / gcd(all entries)!
    g1 = math.gcd(n0, k10, j1, c20, c21, j2)
    m2_all = math.gcd(
        n0 * j1, n0 * j2, j1 * j2,
        n0 * c21, k10 * j2, c20 * j1,
        abs(k10 * c21 - j1 * c20),
    )
    # Wait: the Smith normal form invariants are s1 = g1, s2 = m2_all // g1, s3 = det // m2_all;
    # Sub = Z^3 / Lambda_p ~= Z/s1 x Z/s2 x Z/s3, so its second largest invariant factor is s2!
    d2 = m2_all // g1
    return [[n0, 0, 0], [-k10, j1, 0], [-c20, -c21, j2]], n0 * j1 * j2, d2


# ---------------------------------------------------------------------------
# 4. Exact Voronoi-cap h_cover in ranks 1, 2, 3 (obtuse superbase + Selling)
# ---------------------------------------------------------------------------
def qform(H, v):
    r = len(v)
    if r == 1:
        return H[0][0] * v[0] * v[0]
    if r == 2:
        return H[0][0] * v[0] * v[0] + 2.0 * H[0][1] * v[0] * v[1] + H[1][1] * v[1] * v[1]
    return (
        H[0][0] * v[0] * v[0]
        + H[1][1] * v[1] * v[1]
        + H[2][2] * v[2] * v[2]
        + 2.0 * (H[0][1] * v[0] * v[1] + H[0][2] * v[0] * v[2] + H[1][2] * v[1] * v[2])
    )


def hcover_2d(H, basis):
    h00, h01, h11 = H[0][0], H[0][1], H[1][1]
    u0, u1 = basis[0]
    v0, v1 = basis[1]
    while True:
        qu = h00 * u0 * u0 + 2.0 * h01 * u0 * u1 + h11 * u1 * u1
        qv = h00 * v0 * v0 + 2.0 * h01 * v0 * v1 + h11 * v1 * v1
        if qv < qu:
            u0, u1, v0, v1 = v0, v1, u0, u1
            qu, qv = qv, qu
        dot = h00 * u0 * v0 + h01 * (u0 * v1 + u1 * v0) + h11 * u1 * v1
        mu = round(dot / qu)
        if mu == 0:
            break
        v0 -= mu * u0
        v1 -= mu * u1
    if h00 * u0 * v0 + h01 * (u0 * v1 + u1 * v0) + h11 * u1 * v1 > 0.0:
        v0, v1 = -v0, -v1
    w0, w1 = -u0 - v0, -u1 - v1
    vecs = ((u0, u1), (v0, v1), (w0, w1))
    lines = []
    for a, b in vecs:
        c0 = h00 * a + h01 * b
        c1 = h01 * a + h11 * b
        r = 0.5 * (h00 * a * a + 2.0 * h01 * a * b + h11 * b * b)
        lines.append((c0, c1, r))
        lines.append((-c0, -c1, r))
    verts = []
    for i in range(6):
        a0, a1, r0 = lines[i]
        for j in range(i + 1, 6):
            b0, b1, r1 = lines[j]
            det = a0 * b1 - a1 * b0
            if abs(det) < 1e-14:
                continue
            x0 = (r0 * b1 - r1 * a1) / det
            x1 = (a0 * r1 - b0 * r0) / det
            if all(l[0] * x0 + l[1] * x1 <= l[2] + 1e-9 for l in lines):
                verts.append((x0, x1))

    def cvp(x0, x1):
        while True:
            bq = h00 * x0 * x0 + 2.0 * h01 * x0 * x1 + h11 * x1 * x1
            bx = None
            for a, b in vecs:
                c0, c1 = x0 + a, x1 + b
                cq = h00 * c0 * c0 + 2.0 * h01 * c0 * c1 + h11 * c1 * c1
                if cq < bq - 1e-12:
                    bq = cq
                    bx = (c0, c1)
                c0, c1 = x0 - a, x1 - b
                cq = h00 * c0 * c0 + 2.0 * h01 * c0 * c1 + h11 * c1 * c1
                if cq < bq - 1e-12:
                    bq = cq
                    bx = (c0, c1)
            if bx is None:
                return bq
            x0, x1 = bx

    L = 0.0
    R_cont_sq = 0.0
    for vx, vy in verts:
        rq = h00 * vx * vx + 2.0 * h01 * vx * vy + h11 * vy * vy
        if rq > R_cont_sq:
            R_cont_sq = rq
        for dx in (math.floor(vx), math.ceil(vx)):
            for dy in (math.floor(vy), math.ceil(vy)):
                val = cvp(dx, dy)
                if val > L:
                    L = val

    # Central symmetry V = -V => scan x0 >= 0 only
    x0_max = math.floor(max(p[0] for p in verts) + 1e-9)
    eps = 1e-9
    for x0 in range(0, x0_max + 1):
        y_lo = -1e18
        y_hi = 1e18
        for a0, a1, r in lines:
            rhs = r + eps - a0 * x0
            if abs(a1) < 1e-15:
                if rhs < 0.0:
                    y_lo = 1e18
                    break
            elif a1 > 0.0:
                val = rhs / a1
                if val < y_hi:
                    y_hi = val
            else:
                val = rhs / a1
                if val > y_lo:
                    y_lo = val
        if y_lo > y_hi:
            continue
        ilo = math.ceil(y_lo - 1e-12)
        ihi = math.floor(y_hi + 1e-12)
        if ilo > ihi:
            continue
        disc = (h01 * x0) ** 2 - h11 * (h00 * x0 * x0 - L)
        if disc <= 0.0:
            ranges = ((ilo, ihi),)
        else:
            sd = math.sqrt(disc)
            e_lo = (-h01 * x0 - sd) / h11
            e_hi = (-h01 * x0 + sd) / h11
            r1_hi = min(ihi, math.floor(e_lo + 1e-12))
            r2_lo = max(ilo, math.ceil(e_hi - 1e-12))
            ranges = []
            if ilo <= r1_hi:
                ranges.append((ilo, r1_hi))
            if r2_lo <= ihi:
                ranges.append((r2_lo, ihi))
        for a_y, b_y in ranges:
            for y in range(a_y, b_y + 1):
                val = cvp(x0, y)
                if val > L:
                    L = val
    return L, R_cont_sq


# Half of S_4 (12 permutations with perm[0] < perm[3]); reversing gives -pt by symmetry.
HALF_PERMS4 = [p for p in itertools.permutations(range(4)) if p[0] < p[3]]


def solve3(A, b):
    # Cramer's rule for 3x3 (fast & branch-minimal)
    a00, a01, a02 = A[0]
    a10, a11, a12 = A[1]
    a20, a21, a22 = A[2]
    c00 = a11 * a22 - a12 * a21
    c01 = a12 * a20 - a10 * a22
    c02 = a10 * a21 - a11 * a20
    det = a00 * c00 + a01 * c01 + a02 * c02
    if abs(det) < 1e-14:
        return None
    b0, b1, b2 = b
    x0 = (b0 * c00 + b1 * (a02 * a21 - a01 * a22) + b2 * (a01 * a12 - a02 * a11)) / det
    x1 = (b0 * c01 + b1 * (a00 * a22 - a02 * a20) + b2 * (a02 * a10 - a00 * a12)) / det
    x2 = (b0 * c02 + b1 * (a01 * a20 - a00 * a21) + b2 * (a00 * a11 - a01 * a10)) / det
    return (x0, x1, x2)


def hcover_3d(H, basis):
    h00, h01, h02 = H[0]
    h11, h12 = H[1][1], H[1][2]
    h22 = H[2][2]
    b0, b1, b2 = basis
    v = [
        [b0[0], b0[1], b0[2]],
        [b1[0], b1[1], b1[2]],
        [b2[0], b2[1], b2[2]],
        [-b0[0] - b1[0] - b2[0], -b0[1] - b1[1] - b2[1], -b0[2] - b1[2] - b2[2]],
    ]
    # Selling reduction to an obtuse superbase (<v_i, v_j>_H <= 0)
    for _ in range(10000):
        best_d = 1e-12
        bi = bj = -1
        for i in range(4):
            ui0, ui1, ui2 = v[i]
            r0 = h00 * ui0 + h01 * ui1 + h02 * ui2
            r1 = h01 * ui0 + h11 * ui1 + h12 * ui2
            r2 = h02 * ui0 + h12 * ui1 + h22 * ui2
            for j in range(i + 1, 4):
                vj = v[j]
                d = r0 * vj[0] + r1 * vj[1] + r2 * vj[2]
                if d > best_d:
                    best_d = d
                    bi, bj = i, j
        if bi < 0:
            break
        vi0, vi1, vi2 = v[bi]
        v[bi] = [-vi0, -vi1, -vi2]
        for k in range(4):
            if k != bi and k != bj:
                vk = v[k]
                vk[0] += vi0
                vk[1] += vi1
                vk[2] += vi2

    rel = (
        tuple(v[0]), tuple(v[1]), tuple(v[2]), tuple(v[3]),
        (v[0][0] + v[1][0], v[0][1] + v[1][1], v[0][2] + v[1][2]),
        (v[0][0] + v[2][0], v[0][1] + v[2][1], v[0][2] + v[2][2]),
        (v[1][0] + v[2][0], v[1][1] + v[2][1], v[1][2] + v[2][2]),
    )
    lines = []
    for u0, u1, u2 in rel:
        a0 = h00 * u0 + h01 * u1 + h02 * u2
        a1 = h01 * u0 + h11 * u1 + h12 * u2
        a2 = h02 * u0 + h12 * u1 + h22 * u2
        r = 0.5 * (a0 * u0 + a1 * u1 + a2 * u2)
        lines.append((a0, a1, a2, r))
        lines.append((-a0, -a1, -a2, r))

    verts = []
    for p0, p1, p2, _ in HALF_PERMS4:
        vp0, vp1, vp2 = v[p0], v[p1], v[p2]
        u10, u11, u12 = vp0[0], vp0[1], vp0[2]
        u20, u21, u22 = u10 + vp1[0], u11 + vp1[1], u12 + vp1[2]
        u30, u31, u32 = u20 + vp2[0], u21 + vp2[1], u22 + vp2[2]
        r10 = h00 * u10 + h01 * u11 + h02 * u12
        r11 = h01 * u10 + h11 * u11 + h12 * u12
        r12 = h02 * u10 + h12 * u11 + h22 * u12
        r20 = h00 * u20 + h01 * u21 + h02 * u22
        r21 = h01 * u20 + h11 * u21 + h12 * u22
        r22 = h02 * u20 + h12 * u21 + h22 * u22
        r30 = h00 * u30 + h01 * u31 + h02 * u32
        r31 = h01 * u30 + h11 * u31 + h12 * u32
        r32 = h02 * u30 + h12 * u31 + h22 * u32
        sol = solve3(
            ((r10, r11, r12), (r20, r21, r22), (r30, r31, r32)),
            (0.5 * (r10 * u10 + r11 * u11 + r12 * u12),
             0.5 * (r20 * u20 + r21 * u21 + r22 * u22),
             0.5 * (r30 * u30 + r31 * u31 + r32 * u32)),
        )
        if sol is not None:
            verts.append(sol)
            verts.append((-sol[0], -sol[1], -sol[2]))

    def cvp(x0, x1, x2):
        while True:
            bq = (
                h00 * x0 * x0 + h11 * x1 * x1 + h22 * x2 * x2
                + 2.0 * (h01 * x0 * x1 + h02 * x0 * x2 + h12 * x1 * x2)
            )
            bx = None
            for u0, u1, u2 in rel:
                c0, c1, c2 = x0 + u0, x1 + u1, x2 + u2
                cq = (
                    h00 * c0 * c0 + h11 * c1 * c1 + h22 * c2 * c2
                    + 2.0 * (h01 * c0 * c1 + h02 * c0 * c2 + h12 * c1 * c2)
                )
                if cq < bq - 1e-12:
                    bq = cq
                    bx = (c0, c1, c2)
                c0, c1, c2 = x0 - u0, x1 - u1, x2 - u2
                cq = (
                    h00 * c0 * c0 + h11 * c1 * c1 + h22 * c2 * c2
                    + 2.0 * (h01 * c0 * c1 + h02 * c0 * c2 + h12 * c1 * c2)
                )
                if cq < bq - 1e-12:
                    bq = cq
                    bx = (c0, c1, c2)
            if bx is None:
                return bq
            x0, x1, x2 = bx

    L = 0.0
    R_cont_sq = 0.0
    for idx in range(0, len(verts), 2):
        vx, vy, vz = verts[idx]
        rq = (
            h00 * vx * vx + h11 * vy * vy + h22 * vz * vz
            + 2.0 * (h01 * vx * vy + h02 * vx * vz + h12 * vy * vz)
        )
        if rq > R_cont_sq:
            R_cont_sq = rq
        for dx in (math.floor(vx), math.ceil(vx)):
            for dy in (math.floor(vy), math.ceil(vy)):
                for dz in (math.floor(vz), math.ceil(vz)):
                    val = cvp(dx, dy, dz)
                    if val > L:
                        L = val

    x0_max = math.floor(max(p[0] for p in verts) + 1e-8)
    x1_min_g = float(math.ceil(min(p[1] for p in verts) - 1e-8))
    x1_max_g = float(math.floor(max(p[1] for p in verts) + 1e-8))
    # Pre-split lines by sign of a2 for fast Fourier-Motzkin x1 projection
    pos_l = []
    neg_l = []
    zer_l = []
    for a0, a1, a2, r in lines:
        if abs(a2) < 1e-14:
            zer_l.append((a0, a1, r))
        elif a2 > 0.0:
            inv = 1.0 / a2
            pos_l.append((a0 * inv, a1 * inv, r * inv, inv))
        else:
            inv = 1.0 / (-a2)
            neg_l.append((a0 * inv, a1 * inv, r * inv, inv))
    # Precompute pairwise (s_x1, a0_sum, r_sum, eps_sum) for Fourier-Motzkin
    fm_pairs = []
    for pa0, pa1, pr, pinv in pos_l:
        for na0, na1, nr, ninv in neg_l:
            fm_pairs.append((pa1 + na1, pa0 + na0, pr + nr, (pinv + ninv) * 1e-8))

    eps = 1e-8
    # Central symmetry V = -V => scan x0 >= 0 only
    for x0 in range(0, x0_max + 1):
        y_lo = x1_min_g
        y_hi = x1_max_g
        for a0, a1, r in zer_l:
            rhs = r + eps - a0 * x0
            if abs(a1) < 1e-14:
                if rhs < 0.0:
                    y_lo = 1e18
                    break
            elif a1 > 0.0:
                val = rhs / a1
                if val < y_hi:
                    y_hi = val
            else:
                val = rhs / a1
                if val > y_lo:
                    y_lo = val
        if y_lo > y_hi:
            continue
        for s1, sa0, sr, seps in fm_pairs:
            d = sr + seps - sa0 * x0
            if abs(s1) < 1e-14:
                if d < 0.0:
                    y_lo = 1e18
                    break
            elif s1 > 0.0:
                val = d / s1
                if val < y_hi:
                    y_hi = val
            else:
                val = d / s1
                if val > y_lo:
                    y_lo = val
        if y_lo > y_hi:
            continue
        i1_lo = math.ceil(y_lo - 1e-10)
        i1_hi = math.floor(y_hi + 1e-10)
        h00x0 = h00 * x0 * x0
        two_h01x0 = 2.0 * h01 * x0
        h02x0 = h02 * x0
        for x1 in range(i1_lo, i1_hi + 1):
            z_lo = -1e18
            z_hi = 1e18
            for a0, a1, a2, r in lines:
                rhs = r + eps - a0 * x0 - a1 * x1
                if abs(a2) < 1e-14:
                    if rhs < 0.0:
                        z_lo = 1e18
                        break
                elif a2 > 0.0:
                    val = rhs / a2
                    if val < z_hi:
                        z_hi = val
                else:
                    val = rhs / a2
                    if val > z_lo:
                        z_lo = val
            if z_lo > z_hi:
                continue
            iz_lo = math.ceil(z_lo - 1e-10)
            iz_hi = math.floor(z_hi + 1e-10)
            if iz_lo > iz_hi:
                continue
            B = h02x0 + h12 * x1
            C = h00x0 + two_h01x0 * x1 + h11 * x1 * x1 - L
            disc = B * B - h22 * C
            if disc <= 0.0:
                ranges = ((iz_lo, iz_hi),)
            else:
                sd = math.sqrt(disc)
                e_lo = (-B - sd) / h22
                e_hi = (-B + sd) / h22
                r1_hi = min(iz_hi, math.floor(e_lo + 1e-10))
                r2_lo = max(iz_lo, math.ceil(e_hi - 1e-10))
                ranges = []
                if iz_lo <= r1_hi:
                    ranges.append((iz_lo, r1_hi))
                if r2_lo <= iz_hi:
                    ranges.append((r2_lo, iz_hi))
            for a_z, b_z in ranges:
                for z in range(a_z, b_z + 1):
                    val = cvp(x0, x1, z)
                    if val > L:
                        L = val
    return L, R_cont_sq


# ---------------------------------------------------------------------------
# 5. Completely independent, ZERO-HINT exact brute force for p <= 1000
# ---------------------------------------------------------------------------
def independent_subgroup_size_bfs(gens_int, a, p):
    """Independent BFS closure of <P_0, ..., P_{rho-1}> in E(F_p) (no BSGS, no HNF lattice)."""
    Ps = [(x % p, y % p) for x, y in gens_int]
    visited = {None}
    queue = [None]
    idx = 0
    while idx < len(queue):
        cur = queue[idx]
        idx += 1
        for P in Ps:
            nxt = ec_add_fp(cur, P, a, p)
            if nxt not in visited:
                visited.add(nxt)
                queue.append(nxt)
    return len(visited)


def brute_hcover_independent(H, reg, gens_int, a, p):
    """Zero-hint exact brute force for h_cover(p) using NO Lambda_p, NO Selling/Gauss, NO CVP.
    1) Finds |Sub| independently by BFS closure in E(F_p).
    2) Enumerates ALL c in Z^rho with q(c) <= B via exact Cholesky ellipsoid bounds, doubling B
       until every single element of Sub has been hit; once len(seen) == |Sub|, max(seen.values())
       is provably the exact h_cover(p).
    """
    rho = len(gens_int)
    sub_size = independent_subgroup_size_bfs(gens_int, a, p)
    Ps = [(x % p, y % p) for x, y in gens_int]
    c_start = {1: 0.30, 2: 0.90, 3: 1.25}[rho]
    B = max(1.0, c_start * (reg ** (1.0 / rho)) * (sub_size ** (2.0 / rho)))

    while True:
        seen = {}
        if rho == 1:
            h00 = H[0][0]
            x_max = int(math.floor(math.sqrt(B / h00) + 1e-12))
            P0 = Ps[0]
            Q = ec_mul_fp(-x_max, P0, a, p)
            for x0 in range(-x_max, x_max + 1):
                qval = h00 * x0 * x0
                if qval <= B:
                    old = seen.get(Q)
                    if old is None or qval < old:
                        seen[Q] = qval
                if x0 < x_max:
                    Q = ec_add_fp(Q, P0, a, p)
        elif rho == 2:
            h00, h01, h11 = H[0][0], H[0][1], H[1][1]
            d0 = h00 - h01 * h01 / h11
            x0_max = int(math.floor(math.sqrt(B / d0) + 1e-12))
            P0, P1 = Ps
            for x0 in range(-x0_max, x0_max + 1):
                rem = B - d0 * x0 * x0
                if rem < -1e-12:
                    continue
                sd = math.sqrt(max(0.0, rem) / h11)
                cen = -(h01 / h11) * x0
                y_lo = math.ceil(cen - sd - 1e-12)
                y_hi = math.floor(cen + sd + 1e-12)
                if y_lo > y_hi:
                    continue
                Q = ec_add_fp(ec_mul_fp(x0, P0, a, p), ec_mul_fp(y_lo, P1, a, p), a, p)
                for y in range(y_lo, y_hi + 1):
                    qval = h00 * x0 * x0 + 2.0 * h01 * x0 * y + h11 * y * y
                    if qval <= B:
                        old = seen.get(Q)
                        if old is None or qval < old:
                            seen[Q] = qval
                    if y < y_hi:
                        Q = ec_add_fp(Q, P1, a, p)
        else:
            h00, h01, h02 = H[0]
            h11, h12 = H[1][1], H[1][2]
            h22 = H[2][2]
            a00 = h00 - h02 * h02 / h22
            a01 = h01 - h02 * h12 / h22
            a11 = h11 - h12 * h12 / h22
            d0 = a00 - a01 * a01 / a11
            x0_max = int(math.floor(math.sqrt(B / d0) + 1e-12))
            P0, P1, P2 = Ps
            for x0 in range(-x0_max, x0_max + 1):
                rem1 = B - d0 * x0 * x0
                if rem1 < -1e-12:
                    continue
                sd1 = math.sqrt(max(0.0, rem1) / a11)
                c1 = -(a01 / a11) * x0
                y_lo = math.ceil(c1 - sd1 - 1e-12)
                y_hi = math.floor(c1 + sd1 + 1e-12)
                if y_lo > y_hi:
                    continue
                base0 = ec_mul_fp(x0, P0, a, p)
                Q01 = ec_add_fp(base0, ec_mul_fp(y_lo, P1, a, p), a, p)
                for x1 in range(y_lo, y_hi + 1):
                    q01 = a00 * x0 * x0 + 2.0 * a01 * x0 * x1 + a11 * x1 * x1
                    rem2 = B - q01
                    if rem2 >= -1e-12:
                        sd2 = math.sqrt(max(0.0, rem2) / h22)
                        c2 = -(h02 * x0 + h12 * x1) / h22
                        z_lo = math.ceil(c2 - sd2 - 1e-12)
                        z_hi = math.floor(c2 + sd2 + 1e-12)
                        if z_lo <= z_hi:
                            Q = ec_add_fp(Q01, ec_mul_fp(z_lo, P2, a, p), a, p)
                            for z in range(z_lo, z_hi + 1):
                                qval = (
                                    h00 * x0 * x0 + h11 * x1 * x1 + h22 * z * z
                                    + 2.0 * (h01 * x0 * x1 + h02 * x0 * z + h12 * x1 * z)
                                )
                                if qval <= B:
                                    old = seen.get(Q)
                                    if old is None or qval < old:
                                        seen[Q] = qval
                                if z < z_hi:
                                    Q = ec_add_fp(Q, P2, a, p)
                    if x1 < y_hi:
                        Q01 = ec_add_fp(Q01, P1, a, p)
        if len(seen) == sub_size:
            return max(seen.values()), sub_size
        B *= 2.0


# ---------------------------------------------------------------------------
# 6. Statistical helpers (pure stdlib: OLS log-log slope, Mann-Whitney U)
# ---------------------------------------------------------------------------
def ols_log_log(xs, ys):
    lx = [math.log(x) for x in xs]
    ly = [math.log(y) for y in ys]
    n = len(lx)
    mx = sum(lx) / n
    my = sum(ly) / n
    sxx = sum((u - mx) ** 2 for u in lx)
    sxy = sum((u - mx) * (v - my) for u, v in zip(lx, ly))
    slope = sxy / sxx
    intercept = my - slope * mx
    return slope, intercept


def mann_whitney_u(xs, ys):
    """Exact two-sample Mann-Whitney U with tie correction (normal approximation z and two-sided p)."""
    n1, n2 = len(xs), len(ys)
    tagged = [(v, 0) for v in xs] + [(v, 1) for v in ys]
    tagged.sort(key=lambda t: t[0])
    ranks_sum_1 = 0.0
    tie_corr = 0.0
    i = 0
    N = n1 + n2
    while i < N:
        j = i + 1
        while j < N and tagged[j][0] == tagged[i][0]:
            j += 1
        t = j - i
        avg_rank = 0.5 * (i + 1 + j)
        for k in range(i, j):
            if tagged[k][1] == 0:
                ranks_sum_1 += avg_rank
        if t > 1:
            tie_corr += t * (t * t - 1)
        i = j
    U1 = ranks_sum_1 - n1 * (n1 + 1) / 2.0
    mu = n1 * n2 / 2.0
    var = (n1 * n2 / 12.0) * ((N + 1) - tie_corr / (N * (N - 1)))
    z = (U1 - mu) / math.sqrt(var) if var > 0 else 0.0
    pval = math.erfc(abs(z) / math.sqrt(2.0))
    return U1, z, pval


# ---------------------------------------------------------------------------
# 7. Full live computation
# ---------------------------------------------------------------------------
def run_all():
    t0 = time.time()
    ps_all = primes_1mod3(128, 16384)
    assert len(ps_all) == 925

    omega_map = {1: 2.0, 2: math.pi, 3: 4.0 * math.pi / 3.0}
    c_vol_map = {1: 0.25, 2: 1.0 / math.pi, 3: (3.0 / (4.0 * math.pi)) ** (2.0 / 3.0)}
    c_opt_map = {1: 0.25, 2: 2.0 / (3.0 * math.sqrt(3.0)), 3: 5.0 / (2.0 ** (10.0 / 3.0))}

    curve_summaries = []
    # Store per-rank pooled rows for CM vs non-CM comparisons and SHA-256 digest of all rows
    by_rank = {1: {"cm": [], "noncm": []}, 2: {"cm": [], "noncm": []}, 3: {"cm": [], "noncm": []}}
    by_rank_sub = {1: {"cm": {}, "noncm": {}}, 2: {"cm": {}, "noncm": {}}, 3: {"cm": {}, "noncm": {}}}
    sample_rows = []
    hasher = hashlib.sha256()

    total_rows = 0
    total_brute_checked = 0
    total_brute_mismatches = 0
    total_lb_vol_pass = 0
    total_lb_opt_pass = 0

    for name, cm, a, gens, eq_str in CURVE_SPECS:
        C = Curve(name, cm, a, gens, eq_str)
        G_iv, minors, H = C.certify_exact_gram(m=7)
        rho = C.rho
        dlo, dhi = minors[-1]
        reg = float((dlo + dhi) / 2)
        D_cube = 0.5 * max(math.sqrt(qform(H, eps)) for eps in itertools.product((-1, 1), repeat=rho))
        omega = omega_map[rho]
        c_vol = c_vol_map[rho]
        c_opt = c_opt_map[rho]

        kappas = []
        kappas_cont = []
        subs = []
        hcs = []
        d2_gt1 = 0
        brute_ok = 0
        brute_mism = 0
        lb_vol_ok = 0
        lb_opt_ok = 0
        n_rows = 0
        key = "cm" if cm else "noncm"

        for p in ps_all:
            if C.disc % p == 0:
                continue
            basis, sub, d2 = hnf_lattice_fast(gens, a, p)
            if rho == 1:
                hc = H[0][0] * ((sub // 2) ** 2)
                rc_sq = H[0][0] * ((sub / 2.0) ** 2)
            elif rho == 2:
                hc, rc_sq = hcover_2d(H, basis)
            else:
                hc, rc_sq = hcover_3d(H, basis)

            # Proved discrete lattice-count lower bound (volume bound) & optimal lattice covering bound
            lb_vol = max(0.0, (math.sqrt(reg) * sub / omega) ** (1.0 / rho) - D_cube) ** 2
            lb_opt = max(0.0, math.sqrt(c_opt) * (reg ** (1.0 / (2 * rho))) * (sub ** (1.0 / rho)) - D_cube) ** 2
            tol = 1e-11 * max(1.0, hc)
            assert hc + tol >= lb_vol, f"lb_vol failed on {name} p={p}: {hc} < {lb_vol}"
            assert hc + tol >= lb_opt, f"lb_opt failed on {name} p={p}: {hc} < {lb_opt}"
            lb_vol_ok += 1
            lb_opt_ok += 1

            # Independent zero-hint exact brute force for EVERY p <= 1000
            if p <= 1000:
                bc, bsz = brute_hcover_independent(H, reg, gens, a, p)
                if bsz == sub and abs(bc - hc) <= 1e-8 * max(1.0, hc):
                    brute_ok += 1
                else:
                    brute_mism += 1

            denom = (sub ** (2.0 / rho)) * (reg ** (1.0 / rho))
            kap = hc / denom
            kap_c = rc_sq / denom
            kappas.append(kap)
            kappas_cont.append(kap_c)
            subs.append(sub)
            hcs.append(hc)
            if d2 > 1:
                d2_gt1 += 1
            n_rows += 1

            by_rank[rho][key].append((sub, kap, kap_c, d2))
            by_rank_sub[rho][key].setdefault(sub, []).append(kap)
            hasher.update(f"{name},{p},{sub},{d2},{hc:.8f},{lb_vol:.8f},{lb_opt:.8f}\n".encode())

            if p in (139, 523, 997, 4099, 16381):
                sample_rows.append({
                    "curve": name, "rho": rho, "cm": cm, "p": p, "sub": sub, "d2": d2,
                    "h_cover": round(hc, 6), "lb_vol": round(lb_vol, 6), "lb_opt": round(lb_opt, 6),
                    "kappa": round(kap, 6), "kappa_cont": round(kap_c, 6),
                })

        assert brute_mism == 0, f"Brute mismatch on {name}: {brute_mism}"
        slope_fit, intercept_fit = ols_log_log(subs, hcs)
        ks_sorted = sorted(kappas)
        n_k = len(ks_sorted)

        curve_summaries.append({
            "name": name,
            "equation": eq_str,
            "cm": cm,
            "rho": rho,
            "j_invariant": str(C.j_inv),
            "generators": [list(g) for g in gens],
            "reg_exact_lo": round(float(dlo), 6),
            "reg_exact_hi": round(float(dhi), 6),
            "reg_mid": round(reg, 6),
            "leading_minors_lo": [round(float(m_lo), 6) for m_lo, _ in minors],
            "D_cube": round(D_cube, 6),
            "rows": n_rows,
            "brute_p_le_1000_checked": brute_ok,
            "brute_p_le_1000_mismatches": brute_mism,
            "lb_vol_passed": lb_vol_ok,
            "lb_opt_passed": lb_opt_ok,
            "proved_c_vol": round(c_vol, 6),
            "proved_c_opt": round(c_opt, 6),
            "proved_asymptotic_exponent": round(2.0 / rho, 6),
            "fitted_log_log_slope": round(slope_fit, 4),
            "kappa_min": round(ks_sorted[0], 5),
            "kappa_p25": round(ks_sorted[n_k // 4], 5),
            "kappa_median": round(statistics.median(ks_sorted), 5),
            "kappa_mean": round(statistics.mean(ks_sorted), 5),
            "kappa_p75": round(ks_sorted[(3 * n_k) // 4], 5),
            "kappa_p90": round(ks_sorted[(9 * n_k) // 10], 5),
            "kappa_max": round(ks_sorted[-1], 4),
            "kappa_cont_median": round(statistics.median(kappas_cont), 5),
            "median_sub": int(statistics.median(subs)),
            "frac_noncyclic_d2_gt1": round(d2_gt1 / n_rows, 4),
        })
        total_rows += n_rows
        total_brute_checked += brute_ok
        total_brute_mismatches += brute_mism
        total_lb_vol_pass += lb_vol_ok
        total_lb_opt_pass += lb_opt_ok

    # Pooled & matched CM vs non-CM comparisons per rank
    rank_comparisons = {}
    for rho in (1, 2, 3):
        cm_rows = by_rank[rho]["cm"]
        ncm_rows = by_rank[rho]["noncm"]
        cm_k = [r[1] for r in cm_rows]
        ncm_k = [r[1] for r in ncm_rows]
        cm_kc = [r[2] for r in cm_rows]
        ncm_kc = [r[2] for r in ncm_rows]
        _, z_all, p_all = mann_whitney_u(cm_k, ncm_k)
        _, z_cont, p_cont = mann_whitney_u(cm_kc, ncm_kc)

        # Equal-|Sub| matched comparison (group-median AND unbiased all-pairs)
        common_subs = sorted(set(by_rank_sub[rho]["cm"].keys()) & set(by_rank_sub[rho]["noncm"].keys()))
        ratios = []
        pair_ratios = []
        cm_larger = 0
        pair_cm_larger = 0
        ties = 0
        for s in common_subs:
            cs = by_rank_sub[rho]["cm"][s]
            ns = by_rank_sub[rho]["noncm"][s]
            m_cm = statistics.median(cs)
            m_ncm = statistics.median(ns)
            ratios.append(m_cm / m_ncm)
            if abs(m_cm - m_ncm) <= 1e-12:
                ties += 1
            elif m_cm > m_ncm:
                cm_larger += 1
            for a_v in cs:
                for b_v in ns:
                    r_v = a_v / b_v
                    pair_ratios.append(r_v)
                    if r_v > 1.0 + 1e-12:
                        pair_cm_larger += 1

        # Stratified by cyclic (d2==1) vs non-cyclic (d2>1)
        cm_cyc = [r[1] for r in cm_rows if r[3] == 1]
        ncm_cyc = [r[1] for r in ncm_rows if r[3] == 1]
        cm_noncyc = [r[1] for r in cm_rows if r[3] > 1]
        ncm_noncyc = [r[1] for r in ncm_rows if r[3] > 1]

        # Octave-binned median ratios of kappa (CM / non-CM) across |Sub| in [2^k, 2^{k+1})
        octaves = {}
        for k in range(7, 15):
            lo, hi = (1 << k), (1 << (k + 1)) if k < 14 else 20000
            c_oct = [r[1] for r in cm_rows if lo <= r[0] < hi]
            n_oct = [r[1] for r in ncm_rows if lo <= r[0] < hi]
            if len(c_oct) >= 10 and len(n_oct) >= 10:
                mc, mn = statistics.median(c_oct), statistics.median(n_oct)
                octaves[f"[{lo},{hi})"] = {
                    "n_cm": len(c_oct), "n_noncm": len(n_oct),
                    "med_cm": round(mc, 5), "med_noncm": round(mn, 5),
                    "ratio": round(mc / mn, 4),
                }

        rank_comparisons[f"rank_{rho}"] = {
            "n_cm_rows": len(cm_rows),
            "n_noncm_rows": len(ncm_rows),
            "cm_kappa_median": round(statistics.median(cm_k), 5),
            "noncm_kappa_median": round(statistics.median(ncm_k), 5),
            "ratio_cm_over_noncm_median": round(statistics.median(cm_k) / statistics.median(ncm_k), 4),
            "cm_kappa_cont_median": round(statistics.median(cm_kc), 5),
            "noncm_kappa_cont_median": round(statistics.median(ncm_kc), 5),
            "mann_whitney_z": round(z_all, 3),
            "mann_whitney_p": round(p_all, 5),
            "mann_whitney_cont_z": round(z_cont, 3),
            "mann_whitney_cont_p": round(p_cont, 5),
            "equal_sub_groups": len(common_subs),
            "equal_sub_median_ratio": round(statistics.median(ratios), 5) if ratios else None,
            "equal_sub_cm_larger_frac": round(cm_larger / len(common_subs), 4) if common_subs else None,
            "equal_sub_exact_ties": ties,
            "equal_sub_pairs": len(pair_ratios),
            "equal_sub_pair_median_ratio": round(statistics.median(pair_ratios), 5) if pair_ratios else None,
            "equal_sub_pair_cm_larger_frac": round(pair_cm_larger / len(pair_ratios), 4) if pair_ratios else None,
            "cyclic_d2_eq_1": {
                "n_cm": len(cm_cyc), "n_noncm": len(ncm_cyc),
                "med_cm": round(statistics.median(cm_cyc), 5) if cm_cyc else None,
                "med_noncm": round(statistics.median(ncm_cyc), 5) if ncm_cyc else None,
            },
            "noncyclic_d2_gt_1": {
                "n_cm": len(cm_noncyc), "n_noncm": len(ncm_noncyc),
                "med_cm": round(statistics.median(cm_noncyc), 5) if cm_noncyc else None,
                "med_noncm": round(statistics.median(ncm_noncyc), 5) if ncm_noncyc else None,
            },
            "sub_octaves": octaves,
        }

    elapsed = round(time.time() - t0, 2)
    return {
        "ok": True,
        "curves_count": len(CURVE_SPECS),
        "primes_1mod3_128_16384": len(ps_all),
        "total_rows": total_rows,
        "brute_p_le_1000_checked": total_brute_checked,
        "brute_p_le_1000_mismatches": total_brute_mismatches,
        "all_lb_vol_passed": total_lb_vol_pass == total_rows,
        "all_lb_opt_passed": total_lb_opt_pass == total_rows,
        "all_exact_det_positive": True,
        "full_table_sha256": hasher.hexdigest(),
        "haar_2d_reference_median": 0.5679,
        "curves": curve_summaries,
        "rank_comparisons": rank_comparisons,
        "sample_rows": sample_rows,
        "seconds": elapsed,
    }


def main():
    here = Path(__file__).resolve().parent
    res_path = here / "t1066_results.json"
    live = run_all()

    if "--write" in sys.argv:
        res_path.write_text(json.dumps(live, indent=2) + "\n")
        print(f"Wrote {res_path} ({res_path.stat().st_size} bytes) in {live['seconds']} s")

    # Always verify against saved reference dataset when present
    ref = json.loads(res_path.read_text())
    assert live["total_rows"] == ref["total_rows"]
    assert live["brute_p_le_1000_checked"] == ref["brute_p_le_1000_checked"]
    assert live["brute_p_le_1000_mismatches"] == 0
    assert live["all_lb_vol_passed"] and live["all_lb_opt_passed"]
    assert live["all_exact_det_positive"]
    assert live["full_table_sha256"] == ref["full_table_sha256"], "Full 15,720-row SHA-256 mismatch!"
    assert live["curves"] == ref["curves"]
    assert live["rank_comparisons"] == ref["rank_comparisons"]

    summary = {
        "ok": True,
        "curves_verified": live["curves_count"],
        "total_rows": live["total_rows"],
        "brute_p_le_1000_checked": live["brute_p_le_1000_checked"],
        "brute_p_le_1000_mismatches": live["brute_p_le_1000_mismatches"],
        "all_exact_det_positive": live["all_exact_det_positive"],
        "all_lb_vol_passed": live["all_lb_vol_passed"],
        "all_lb_opt_passed": live["all_lb_opt_passed"],
        "full_table_sha256": live["full_table_sha256"],
        "rank1_ratio_cm_vs_noncm": live["rank_comparisons"]["rank_1"]["ratio_cm_over_noncm_median"],
        "rank2_ratio_cm_vs_noncm": live["rank_comparisons"]["rank_2"]["ratio_cm_over_noncm_median"],
        "rank3_ratio_cm_vs_noncm": live["rank_comparisons"]["rank_3"]["ratio_cm_over_noncm_median"],
        "seconds": live["seconds"],
        "under_60s": live["seconds"] < 60.0,
    }
    print(json.dumps(summary))


if __name__ == "__main__":
    main()
