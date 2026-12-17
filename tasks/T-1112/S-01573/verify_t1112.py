#!/usr/bin/env python3
"""Reproducible pure-stdlib verifier for T-1112 (R20.2):
Explicit bielliptic genus-2 cover pullback and Mumford smoothness census over F_p.

Covers:
  1. Exact Tate isogeny conservation |Jac(C_c)(F_p)| == |E_1(F_p)| * |E_2(F_p)|
     via BOTH direct exhaustive Jacobian enumeration and Frobenius characteristic
     polynomial L_{C_c}(T) = (1 - t_1 T + p T^2)(1 - t_2 T + p T^2) on 8 small primes.
  2. 14 unconditionally certified curves spanning 12 to 20 bits:
     - 7 cofactor-2 curves (#E_1 = 2r, rational 2-torsion -> birational degree-5
       monic imaginary Cantor model S^2 = H(T), also cross-checked against deg-6).
     - 7 prime-order curves (#E_1 = r, no rational 2-torsion -> degree-6 real
       balanced Mumford Jacobian arithmetic on y^2 = F(x) = f(x^2 + c)).
     Verifies 100% pullback homomorphism phi*([n]P) == [n]phi*(P) on 140 random
     ECDLP instances, exact divisor order [r]D_P == id, and Tate annihilation
     [#E_1 * #E_2]D_rand == id.
  3. Exact degree-2 Mumford smoothness census in BOTH <D_P> and full Jac(C_c)(F_p)
     across B in {floor(p^(1/2)), floor(p^(2/3)), floor(p^(3/4))} against B^2/(2*p^2),
     documenting the bielliptic involution symmetry obstruction in raw degree-6 <D_P>,
     fitting OLS relation-collection cost exponents vs p, and comparing against
     Pollard rho sqrt(pi*r/2). Zero o(sqrt(r)) claim.
"""

import json
import math
import os
import random
import statistics
import sys
import time

MASTER_SEED = 20261112

# 14 certified curves spanning 12..20 bits (7 cofactor-2 deg-5 + 7 prime-order deg-6)
COF2_CURVES = [
    {"id": "cof2_12b", "bits": 12, "p": 4357, "a": 5, "b": 4351, "u0": 1, "alpha": 2, "c": 4354, "r": 2153, "N1": 4306, "N2": 4290, "P": (3179, 2011)},
    {"id": "cof2_13b", "bits": 13, "p": 8461, "a": 5, "b": 8455, "u0": 1, "alpha": 2, "c": 8458, "r": 4211, "N1": 8422, "N2": 8574, "P": (1941, 4711)},
    {"id": "cof2_14b", "bits": 14, "p": 16901, "a": 91, "b": 16809, "u0": 1, "alpha": 2, "c": 16898, "r": 8537, "N1": 17074, "N2": 16952, "P": (8705, 15745)},
    {"id": "cof2_15b", "bits": 15, "p": 33287, "a": 7, "b": 33279, "u0": 1, "alpha": 2, "c": 33284, "r": 16661, "N1": 33322, "N2": 33488, "P": (1972, 8061)},
    {"id": "cof2_16b", "bits": 16, "p": 66569, "a": 4, "b": 66564, "u0": 1, "alpha": 2, "c": 66566, "r": 33091, "N1": 66182, "N2": 66908, "P": (52690, 38749)},
    {"id": "cof2_18b", "bits": 18, "p": 264211, "a": 65, "b": 264145, "u0": 1, "alpha": 2, "c": 264208, "r": 132157, "N1": 264314, "N2": 263836, "P": (50440, 27599)},
    {"id": "cof2_20b", "bits": 20, "p": 1052693, "a": 17, "b": 1052675, "u0": 1, "alpha": 2, "c": 1052690, "r": 526619, "N1": 1053238, "N2": 1051790, "P": (997870, 157909)},
]

PRIME_CURVES = [
    {"id": "prm_12b", "bits": 12, "p": 2309, "a": 2306, "b": 6, "c": 1, "r": 2293, "N1": 2293, "N2": 2253, "P": (1, 2307)},
    {"id": "prm_13b", "bits": 13, "p": 4357, "a": 4354, "b": 38, "c": 1, "r": 4421, "N1": 4421, "N2": 4361, "P": (1, 6)},
    {"id": "prm_14b", "bits": 14, "p": 8707, "a": 8704, "b": 8, "c": 1, "r": 8677, "N1": 8677, "N2": 8595, "P": (1, 1519)},
    {"id": "prm_15b", "bits": 15, "p": 16901, "a": 16898, "b": 48, "c": 1, "r": 16729, "N1": 16729, "N2": 17101, "P": (1, 9265)},
    {"id": "prm_16b", "bits": 16, "p": 33797, "a": 33794, "b": 3, "c": 1, "r": 33911, "N1": 33911, "N2": 33639, "P": (1, 1)},
    {"id": "prm_18b", "bits": 18, "p": 133121, "a": 133118, "b": 40, "c": 1, "r": 133157, "N1": 133157, "N2": 133497, "P": (1, 63333)},
    {"id": "prm_20b", "bits": 20, "p": 528391, "a": 528388, "b": 79, "c": 1, "r": 529271, "N1": 529271, "N2": 527977, "P": (1, 296268)},
]

SMALL_TATE_PRIMES = (11, 13, 17, 19, 23, 29, 31, 37)
B_EXPS = (("p^(1/2)", 0.5), ("p^(2/3)", 2.0 / 3.0), ("p^(3/4)", 0.75))


# ---------------------------------------------------------------------------
# 1. Basic number theory & polynomial arithmetic over F_p
# ---------------------------------------------------------------------------
def is_prime_exact(n):
    if n < 2:
        return False
    if n in (2, 3):
        return True
    if n % 2 == 0 or n % 3 == 0:
        return False
    lim = math.isqrt(n)
    d = 5
    while d <= lim:
        if n % d == 0 or n % (d + 2) == 0:
            return False
        d += 6
    return True


def tonelli(n, p):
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
    m, c, t, r = s, pow(z, q, p), pow(n, q, p), pow(n, (q + 1) // 2, p)
    while t != 1:
        i, tmp = 1, (t * t) % p
        while tmp != 1:
            tmp = (tmp * tmp) % p
            i += 1
        b = pow(c, 1 << (m - i - 1), p)
        m, c, t, r = i, (b * b) % p, (t * b * b) % p, (r * b) % p
    return r


def make_fast_sqrt(p):
    """Precompute Tonelli-Shanks constants for prime p for fast repeated root extraction."""
    half_pm1 = (p - 1) // 2
    if p % 4 == 3:
        exp = (p + 1) // 4

        def fsqrt(n):
            n %= p
            if n == 0:
                return 0
            if pow(n, half_pm1, p) != 1:
                return None
            return pow(n, exp, p)

        return fsqrt
    q, s = p - 1, 0
    while q % 2 == 0:
        q //= 2
        s += 1
    z = 2
    while pow(z, half_pm1, p) != p - 1:
        z += 1
    c0 = pow(z, q, p)
    q1h = (q + 1) // 2

    def fsqrt(n):
        n %= p
        if n == 0:
            return 0
        if pow(n, half_pm1, p) != 1:
            return None
        m, c, t, r = s, c0, pow(n, q, p), pow(n, q1h, p)
        while t != 1:
            i, tmp = 1, (t * t) % p
            while tmp != 1:
                tmp = (tmp * tmp) % p
                i += 1
            b = pow(c, 1 << (m - i - 1), p)
            m, c, t, r = i, (b * b) % p, (t * b * b) % p, (r * b) % p
        return r

    return fsqrt


def p_strip(A):
    while A and A[-1] == 0:
        A.pop()
    return A


def p_add(A, B, p):
    n = max(len(A), len(B))
    return p_strip([((A[i] if i < len(A) else 0) + (B[i] if i < len(B) else 0)) % p for i in range(n)])


def p_sub(A, B, p):
    n = max(len(A), len(B))
    return p_strip([((A[i] if i < len(A) else 0) - (B[i] if i < len(B) else 0)) % p for i in range(n)])


def p_neg(A, p):
    return p_strip([(-c) % p for c in A])


def p_mul(A, B, p):
    if not A or not B:
        return []
    R = [0] * (len(A) + len(B) - 1)
    for i, a in enumerate(A):
        if a:
            for j, b in enumerate(B):
                R[i + j] = (R[i + j] + a * b) % p
    return p_strip(R)


def p_divmod(A, B, p):
    A = p_strip(list(A))
    db = len(B) - 1
    inv_lb = pow(B[-1], -1, p)
    if len(A) - 1 < db:
        return [], A
    Q = [0] * (len(A) - db)
    while len(A) - 1 >= db:
        c = A[-1] * inv_lb % p
        sh = len(A) - 1 - db
        Q[sh] = c
        for i in range(db + 1):
            A[sh + i] = (A[sh + i] - c * B[i]) % p
        p_strip(A)
    return p_strip(Q), A


def p_mod(A, B, p):
    return p_divmod(A, B, p)[1]


def p_monic(A, p):
    A = p_strip(list(A))
    if not A:
        return []
    inv = pow(A[-1], -1, p)
    return [(c * inv) % p for c in A]


def p_xgcd(A, B, p):
    r0, r1 = p_strip(list(A)), p_strip(list(B))
    s0, s1, t0, t1 = [1], [], [], [1]
    while r1:
        q, r2 = p_divmod(r0, r1, p)
        r0, r1 = r1, r2
        s0, s1 = s1, p_sub(s0, p_mul(q, s1, p), p)
        t0, t1 = t1, p_sub(t0, p_mul(q, t1, p), p)
    if not r0:
        return [], [], []
    inv = pow(r0[-1], -1, p)
    return [(c * inv) % p for c in r0], [(c * inv) % p for c in s0], [(c * inv) % p for c in t0]


def p_deriv(A, p):
    return p_strip([(i * A[i]) % p for i in range(1, len(A))])


def p_eval(A, x, p):
    v = 0
    for c in reversed(A):
        v = (v * x + c) % p
    return v


def is_squarefree(F, p):
    g, _, _ = p_xgcd(F, p_deriv(F, p), p)
    return len(g) == 1


# ---------------------------------------------------------------------------
# 2. Elliptic curve arithmetic (short & general cubic y^2 = x^3 + a2 x^2 + a4 x + a6)
# ---------------------------------------------------------------------------
def ec_add(P1, P2, a, p):
    if P1 is None:
        return P2
    if P2 is None:
        return P1
    x1, y1 = P1
    x2, y2 = P2
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        lam = (3 * x1 * x1 + a) * pow(2 * y1, -1, p) % p
    else:
        lam = (y2 - y1) * pow(x2 - x1, -1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def ec_mul(k, Pt, a, p):
    R = None
    Q = Pt
    while k > 0:
        if k & 1:
            R = ec_add(R, Q, a, p)
        Q = ec_add(Q, Q, a, p)
        k >>= 1
    return R


def ec_add_gen(P1, P2, a2, a4, p):
    if P1 is None:
        return P2
    if P2 is None:
        return P1
    x1, y1 = P1
    x2, y2 = P2
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        lam = (3 * x1 * x1 + 2 * a2 * x1 + a4) * pow(2 * y1, -1, p) % p
    else:
        lam = (y2 - y1) * pow(x2 - x1, -1, p) % p
    x3 = (lam * lam - a2 - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def ec_mul_gen(k, Pt, a2, a4, p):
    R = None
    Q = Pt
    while k > 0:
        if k & 1:
            R = ec_add_gen(R, Q, a2, a4, p)
        Q = ec_add_gen(Q, Q, a2, a4, p)
        k >>= 1
    return R


# ---------------------------------------------------------------------------
# 3. Genus-2 Jacobian Models:
#    (A) ImaginaryGenus2Jac: monic degree-5 Cantor model S^2 = H(T)
#    (B) RealGenus2Jac:      monic degree-6 balanced Mumford model y^2 = F(x)
#    Both include a generic slow path + O(1)-inversion degree-2 fast path!
# ---------------------------------------------------------------------------
class ImaginaryGenus2Jac:
    """Exact Cantor Jacobian arithmetic on monic degree-5 hyperelliptic curve S^2 = H(T)."""

    def __init__(self, H, p):
        self.H = p_strip(list(H))
        self.p = p
        assert len(self.H) == 6 and self.H[5] == 1
        assert is_squarefree(self.H, p)
        self.h0, self.h1, self.h2, self.h3, self.h4 = self.H[0], self.H[1], self.H[2], self.H[3], self.H[4]
        self.id = ((1,), ())

    def neg(self, D):
        u, v = D
        return (u, tuple(p_neg(v, self.p)))

    def add_slow(self, D1, D2):
        p = self.p
        u1, v1 = list(D1[0]), list(D1[1])
        u2, v2 = list(D2[0]), list(D2[1])
        d1, e1, e2 = p_xgcd(u1, u2, p)
        d, c1, c2 = p_xgcd(d1, p_add(v1, v2, p), p)
        s1 = p_mul(c1, e1, p)
        s2 = p_mul(c1, e2, p)
        s3 = c2
        u1d = p_divmod(u1, d, p)[0]
        u2d = p_divmod(u2, d, p)[0]
        u = p_mul(u1d, u2d, p)
        num = p_add(p_mul(p_mul(s1, u1, p), v2, p), p_mul(p_mul(s2, u2, p), v1, p), p)
        num = p_add(num, p_mul(s3, p_add(p_mul(v1, v2, p), self.H, p), p), p)
        v, rem = p_divmod(num, d, p)
        assert not rem
        v = p_mod(v, u, p)
        while len(u) - 1 > 2:
            diff = p_sub(self.H, p_mul(v, v, p), p)
            u_new, rem = p_divmod(diff, u, p)
            assert not rem
            u = p_monic(u_new, p)
            v = p_mod(p_neg(v, p), u, p)
        return (tuple(p_monic(u, p)), tuple(v))

    def add(self, D1, D2):
        """Fast path for generic deg(u1)=deg(u2)=2, gcd(u1, u2)=1; exact fallback otherwise."""
        u1, v1 = D1
        u2, v2 = D2
        if len(u1) == 3 and len(u2) == 3:
            p = self.p
            p0, p1 = u1[0], u1[1]
            q0, q1 = u2[0], u2[1]
            d1 = (p1 - q1) % p
            d0 = (p0 - q0) % p
            res = (d0 * d0 - d1 * d0 * q1 + d1 * d1 * q0) % p
            if res != 0:
                inv_r = pow(res, -1, p)
                # u1^{-1} mod u2 = s1*x + s0
                s1 = (-d1 * inv_r) % p
                s0 = ((d0 - d1 * q1) * inv_r) % p
                v10 = v1[0] if len(v1) > 0 else 0
                v11 = v1[1] if len(v1) > 1 else 0
                v20 = v2[0] if len(v2) > 0 else 0
                v21 = v2[1] if len(v2) > 1 else 0
                dv0 = (v20 - v10) % p
                dv1 = (v21 - v11) % p
                # k = (dv1*x + dv0)*(s1*x + s0) mod (x^2 + q1*x + q0)
                t2 = (dv1 * s1) % p
                k1 = (dv1 * s0 + dv0 * s1 - t2 * q1) % p
                k0 = (dv0 * s0 - t2 * q0) % p
                if k1 != 0:
                    # v = v1 + (k1*x + k0)*(x^2 + p1*x + p0) = k1*x^3 + w2*x^2 + w1*x + w0
                    w3 = k1
                    w2 = (k0 + k1 * p1) % p
                    w1 = (v11 + k0 * p1 + k1 * p0) % p
                    w0 = (v10 + k0 * p0) % p
                    # u_comp = u1*u2 = x^4 + c3*x^3 + c2*x^2 + c1*x + c0
                    c3 = (p1 + q1) % p
                    c2 = (p0 + q0 + p1 * q1) % p
                    # H - v^2 = -w3^2 * x^6 + (1 - 2*w3*w2)*x^5 + (h4 - w2^2 - 2*w3*w1)*x^4 + ...
                    # Exact quotient by monic u_comp has degree 2: L*(x^2 + r1*x + r0)
                    # Top 3 coeffs of (v^2 - H): A6 = w3^2, A5 = 2*w3*w2 - 1, A4 = w2^2 + 2*w3*w1 - h4
                    inv_l = pow(w3 * w3 % p, -1, p)
                    a5 = (2 * w3 * w2 - 1) * inv_l % p
                    a4 = (w2 * w2 + 2 * w3 * w1 - self.h4) * inv_l % p
                    r1 = (a5 - c3) % p
                    r0 = (a4 - c2 - c3 * r1) % p
                    # v_new = -v mod (x^2 + r1*x + r0)
                    # x^3 = -r1*x^2 - r0*x = (r1^2 - r0)*x + r1*r0 mod u_new
                    # x^2 = -r1*x - r0 mod u_new
                    m1 = (w3 * (r1 * r1 - r0) - w2 * r1 + w1) % p
                    m0 = (w3 * r1 * r0 - w2 * r0 + w0) % p
                    nv1 = (-m1) % p
                    nv0 = (-m0) % p
                    if nv1:
                        return ((r0, r1, 1), (nv0, nv1))
                    elif nv0:
                        return ((r0, r1, 1), (nv0,))
                    else:
                        return ((r0, r1, 1), ())
        return self.add_slow(D1, D2)

    def mul(self, k, D):
        if k < 0:
            return self.mul(-k, self.neg(D))
        R = self.id
        Q = D
        while k > 0:
            if k & 1:
                R = self.add(R, Q)
            Q = self.add(Q, Q)
            k >>= 1
        return R


class RealGenus2Jac:
    """Exact Galbraith-Harrison-Mireles balanced Mumford Jacobian on monic deg-6 y^2 = F(x)."""

    def __init__(self, F, p):
        self.F = p_strip(list(F))
        self.p = p
        assert len(self.F) == 7 and self.F[6] == 1
        assert is_squarefree(self.F, p)
        self.f0, self.f1, self.f2, self.f3, self.f4, self.f5 = self.F[:6]
        inv2 = (p + 1) // 2
        g2 = (self.f5 * inv2) % p
        g1 = ((self.f4 - g2 * g2) * inv2) % p
        g0 = ((self.f3 - 2 * g2 * g1) * inv2) % p
        self.Gp = [g0, g1, g2, 1]
        self.Gm = p_neg(self.Gp, p)
        assert len(p_sub(self.F, p_mul(self.Gp, self.Gp, p), p)) - 1 <= 2
        self.id = ((1,), (), 1)

    def _flip(self, u, v, n, V):
        p = self.p
        diff = p_sub(self.F, p_mul(V, V, p), p)
        q, rem = p_divmod(diff, u, p)
        assert not rem
        u_new = p_monic(q, p)
        v_new = p_mod(p_neg(V, p), u_new, p)
        deg_u = len(u) - 1
        deg_un = len(u_new) - 1
        l3 = V[3] if len(V) == 4 else 0
        n_new = (n + deg_u - 3) if l3 == 1 else (n + 3 - deg_un)
        return u_new, v_new, n_new

    def reduce(self, u, v, n):
        p = self.p
        u = p_monic(u, p)
        v = p_mod(v, u, p)
        while True:
            du = len(u) - 1
            if du > 2:
                if du >= 4:
                    V = v
                else:
                    if n >= 0:
                        V = p_sub(self.Gp, p_mod(p_sub(self.Gp, v, p), u, p), p)
                    else:
                        V = p_sub(self.Gm, p_mod(p_sub(self.Gm, v, p), u, p), p)
                u, v, n = self._flip(u, v, n, V)
            elif n < 0:
                V = p_sub(self.Gm, p_mod(p_sub(self.Gm, v, p), u, p), p)
                u, v, n = self._flip(u, v, n, V)
            elif n > 2 - du:
                V = p_sub(self.Gp, p_mod(p_sub(self.Gp, v, p), u, p), p)
                u, v, n = self._flip(u, v, n, V)
            else:
                return (tuple(u), tuple(v), n)

    def neg(self, D):
        u, v, n = D
        return (u, tuple(p_neg(v, self.p)), 2 - (len(u) - 1) - n)

    def add_slow(self, D1, D2):
        p = self.p
        u1, v1, n1 = list(D1[0]), list(D1[1]), D1[2]
        u2, v2, n2 = list(D2[0]), list(D2[1]), D2[2]
        d1, e1, e2 = p_xgcd(u1, u2, p)
        d, c1, c2 = p_xgcd(d1, p_add(v1, v2, p), p)
        d0 = len(d) - 1
        s1 = p_mul(c1, e1, p)
        s2 = p_mul(c1, e2, p)
        s3 = c2
        u1d = p_divmod(u1, d, p)[0]
        u2d = p_divmod(u2, d, p)[0]
        u = p_mul(u1d, u2d, p)
        num = p_add(p_mul(p_mul(s1, u1, p), v2, p), p_mul(p_mul(s2, u2, p), v1, p), p)
        num = p_add(num, p_mul(s3, p_add(p_mul(v1, v2, p), self.F, p), p), p)
        v, rem = p_divmod(num, d, p)
        assert not rem
        v = p_mod(v, u, p)
        n = n1 + n2 + d0 - 1
        return self.reduce(u, v, n)

    def add(self, D1, D2):
        """Fast path for generic deg(u1)=deg(u2)=2, n1=n2=0, gcd(u1,u2)=1, k1 not in {1, -1}."""
        u1, v1, n1 = D1
        u2, v2, n2 = D2
        if len(u1) == 3 and len(u2) == 3 and n1 == 0 and n2 == 0:
            p = self.p
            p0, p1 = u1[0], u1[1]
            q0, q1 = u2[0], u2[1]
            d1 = (p1 - q1) % p
            d0 = (p0 - q0) % p
            res = (d0 * d0 - d1 * d0 * q1 + d1 * d1 * q0) % p
            if res != 0:
                inv_r = pow(res, -1, p)
                s1 = (-d1 * inv_r) % p
                s0 = ((d0 - d1 * q1) * inv_r) % p
                v10 = v1[0] if len(v1) > 0 else 0
                v11 = v1[1] if len(v1) > 1 else 0
                v20 = v2[0] if len(v2) > 0 else 0
                v21 = v2[1] if len(v2) > 1 else 0
                dv0 = (v20 - v10) % p
                dv1 = (v21 - v11) % p
                t2 = (dv1 * s1) % p
                k1 = (dv1 * s0 + dv0 * s1 - t2 * q1) % p
                k0 = (dv0 * s0 - t2 * q0) % p
                lead = (1 - k1 * k1) % p
                if lead != 0:
                    # F - V^2 = lead*x^6 + (f5 - 2*w3*w2)*x^5 + (f4 - w2^2 - 2*w3*w1)*x^4 + ...
                    # Divided by monic u_comp = x^4 + c3*x^3 + c2*x^2 + ... gives deg-2 u_new with n_new = -1 + 3 - 2 = 0!
                    w3 = k1
                    w2 = (k0 + k1 * p1) % p
                    w1 = (v11 + k0 * p1 + k1 * p0) % p
                    w0 = (v10 + k0 * p0) % p
                    c3 = (p1 + q1) % p
                    c2 = (p0 + q0 + p1 * q1) % p
                    inv_l = pow(lead, -1, p)
                    a5 = (self.f5 - 2 * w3 * w2) * inv_l % p
                    a4 = (self.f4 - w2 * w2 - 2 * w3 * w1) * inv_l % p
                    r1 = (a5 - c3) % p
                    r0 = (a4 - c2 - c3 * r1) % p
                    m1 = (w3 * (r1 * r1 - r0) - w2 * r1 + w1) % p
                    m0 = (w3 * r1 * r0 - w2 * r0 + w0) % p
                    nv1 = (-m1) % p
                    nv0 = (-m0) % p
                    if nv1:
                        return ((r0, r1, 1), (nv0, nv1), 0)
                    elif nv0:
                        return ((r0, r1, 1), (nv0,), 0)
                    else:
                        return ((r0, r1, 1), (), 0)
        return self.add_slow(D1, D2)

    def mul(self, k, D):
        if k < 0:
            return self.mul(-k, self.neg(D))
        R = self.id
        Q = D
        while k > 0:
            if k & 1:
                R = self.add(R, Q)
            Q = self.add(Q, Q)
            k >>= 1
        return R

    def enumerate_all(self):
        """Exact exhaustive enumeration of every canonical element of Jac(C)(F_p) (for small p)."""
        p = self.p
        F = self.F
        elems = set()
        for n in (0, 1, 2):
            elems.add(((1,), (), n))
        for x0 in range(p):
            rhs = p_eval(F, x0, p)
            if rhs == 0:
                u = ((-x0) % p, 1)
                for n in (0, 1):
                    elems.add((u, (), n))
            elif pow(rhs, (p - 1) // 2, p) == 1:
                y0 = tonelli(rhs, p)
                u = ((-x0) % p, 1)
                for y in (y0, (-y0) % p):
                    for n in (0, 1):
                        elems.add((u, (y,), n))
        inv2 = (p + 1) // 2
        F_prime = p_deriv(F, p)
        for u1 in range(p):
            for u0 in range(p):
                u = [u0, u1, 1]
                disc = (u1 * u1 - 4 * u0) % p
                if disc == 0:
                    rt = (-u1 * inv2) % p
                    fr = p_eval(F, rt, p)
                    if fr != 0 and pow(fr, (p - 1) // 2, p) == 1:
                        y0 = tonelli(fr, p)
                        fp_r = p_eval(F_prime, rt, p)
                        for y in (y0, (-y0) % p):
                            v1 = (fp_r * pow(2 * y, -1, p)) % p
                            v0 = (y - v1 * rt) % p
                            elems.add((tuple(u), tuple(p_strip([v0, v1])), 0))
                elif pow(disc, (p - 1) // 2, p) == 1:
                    sd = tonelli(disc, p)
                    r1 = ((-u1 + sd) * inv2) % p
                    r2 = ((-u1 - sd) * inv2) % p
                    f1, f2 = p_eval(F, r1, p), p_eval(F, r2, p)
                    ys1 = [0] if f1 == 0 else ([tonelli(f1, p), (-tonelli(f1, p)) % p] if pow(f1, (p - 1) // 2, p) == 1 else [])
                    ys2 = [0] if f2 == 0 else ([tonelli(f2, p), (-tonelli(f2, p)) % p] if pow(f2, (p - 1) // 2, p) == 1 else [])
                    inv_dr = pow(r1 - r2, -1, p)
                    for y1 in ys1:
                        for y2 in ys2:
                            v1 = ((y1 - y2) * inv_dr) % p
                            v0 = (y1 - v1 * r1) % p
                            elems.add((tuple(u), tuple(p_strip([v0, v1])), 0))
                else:
                    rem = p_mod(F, u, p)
                    a0 = rem[0] if len(rem) > 0 else 0
                    a1 = rem[1] if len(rem) > 1 else 0
                    if a0 == 0 and a1 == 0:
                        elems.add((tuple(u), (), 0))
                    else:
                        norm = (a0 * a0 - u1 * a0 * a1 + u0 * a1 * a1) % p
                        if norm != 0 and pow(norm, (p - 1) // 2, p) == 1:
                            sn = tonelli(norm, p)
                            tr_a = (2 * a0 - u1 * a1) % p
                            found_v = False
                            for sgn_n in (sn, (-sn) % p):
                                w2 = (tr_a + 2 * sgn_n) % p
                                if w2 == 0 or pow(w2, (p - 1) // 2, p) == 1:
                                    w = 0 if w2 == 0 else tonelli(w2, p)
                                    if w != 0:
                                        invw = pow(w, -1, p)
                                        v1 = (a1 * invw) % p
                                        v0 = ((w + u1 * v1) * inv2) % p
                                        elems.add((tuple(u), tuple(p_strip([v0, v1])), 0))
                                        elems.add((tuple(u), tuple(p_strip([(-v0) % p, (-v1) % p])), 0))
                                        found_v = True
                                        break
                            if not found_v:
                                ratio = (a0 * pow(disc, -1, p)) % p
                                k = tonelli(ratio, p)
                                v1 = (2 * k) % p
                                v0 = (u1 * k) % p
                                elems.add((tuple(u), tuple(p_strip([v0, v1])), 0))
                                elems.add((tuple(u), tuple(p_strip([(-v0) % p, (-v1) % p])), 0))
        return elems


# ---------------------------------------------------------------------------
# 4. Bielliptic cover constructors and pullback maps
# ---------------------------------------------------------------------------
def build_bielliptic_deg6(a, b, c, p):
    """Build C_c: y^2 = F(x) = f(x^2 + c) and partner curve E_2: Y^2 = X^3 + c1*X^2 + c0*c2*X + c0^2."""
    c0 = (c * c * c + a * c + b) % p
    assert c0 != 0, "f(c) must be nonzero for smooth cover"
    c1 = (3 * c * c + a) % p
    c2 = (3 * c) % p
    F = [c0, 0, c1, 0, c2, 0, 1]
    E2 = [(c0 * c0) % p, (c0 * c2) % p, c1, 1]
    return F, E2


def build_birational_deg5(a, b, u0, x0, c, p):
    """Birational monic degree-5 Cantor model S^2 = H(T) for C_c with rational Weierstrass point (x0, 0),
    where x0^2 + c == u0 and f(u0) == 0.
    Map: T = gamma / (x - x0), S = gamma^2 * y / (x - x0)^3, gamma = F'(x0) = 2*x0*(3*u0^2 + a).
    """
    assert (x0 * x0 + c - u0) % p == 0
    assert (u0 * u0 * u0 + a * u0 + b) % p == 0
    F, E2 = build_bielliptic_deg6(a, b, c, p)
    assert p_eval(F, x0, p) == 0
    # Compute Taylor expansion F(x0 + z) = sum_{j=1}^6 d_j z^j
    # Then z^6 * F(x0 + 1/z) = sum_{j=1}^6 d_j z^{6 - j} = d_1 z^5 + d_2 z^4 + ... + d_6
    # Wait: t = 1/(x - x0) => x = x0 + 1/t => t^6 F(x0 + 1/t) = d_1 t^5 + d_2 t^4 + d_3 t^3 + d_4 t^2 + d_5 t + d_6
    # Let's compute d_j by expanding F(x0 + z) directly:
    poly = [0]
    xp = [1]  # (x0 + z)^k
    z_shift = [x0, 1]
    for coeff in F:
        if coeff:
            poly = p_add(poly, [(coeff * v) % p for v in xp], p)
        xp = p_mul(xp, z_shift, p)
    assert poly[0] == 0
    d1, d2, d3, d4, d5, d6 = [poly[j] if j < len(poly) else 0 for j in range(1, 7)]
    gamma = d1
    assert gamma != 0 and gamma == (2 * x0 * (3 * u0 * u0 + a)) % p
    # Multiply by gamma^4 and substitute T = gamma*t => H(T) = T^5 + d2*T^4 + d3*gamma*T^3 + d4*gamma^2*T^2 + d5*gamma^3*T + d6*gamma^4
    g2 = (gamma * gamma) % p
    g3 = (g2 * gamma) % p
    g4 = (g3 * gamma) % p
    H = [(d6 * g4) % p, (d5 * g3) % p, (d4 * g2) % p, (d3 * gamma) % p, d2 % p, 1]
    return H, gamma, F, E2


def pullback_deg5(Pt, u0, x0, gamma, p, J5):
    """Exact pullback phi_1*(P - O_{E_1}) into monic deg-5 Cantor Jacobian Jac(H)(F_p)."""
    if Pt is None:
        return J5.id
    uP, yP = Pt
    dP = (u0 - uP) % p
    if dP == 0:
        # Pt == (u0, 0): fiber is (x0, 0) + (-x0, 0); (x0, 0) maps to inf_H, (-x0, 0) maps to T = -gamma/(2*x0)
        t_pt = (-gamma * pow(2 * x0, -1, p)) % p
        return (((-t_pt) % p, 1), ())
    inv_dP = pow(dP, -1, p)
    # U(T) = T^2 + (2*gamma*x0/dP)*T + (gamma^2/dP)
    u1 = (2 * gamma * x0 * inv_dP) % p
    u0_c = (gamma * gamma * inv_dP) % p
    # V(T) = (yP / gamma) * T^3 mod (T^2 + u1*T + u0_c)
    # T^3 = (u1^2 - u0_c)*T + u1*u0_c mod U(T)
    scale = (yP * pow(gamma, -1, p)) % p
    v1 = (scale * (u1 * u1 - u0_c)) % p
    v0 = (scale * u1 * u0_c) % p
    if v1:
        return ((u0_c, u1, 1), (v0, v1))
    elif v0:
        return ((u0_c, u1, 1), (v0,))
    else:
        return ((u0_c, u1, 1), ())


def pullback_deg6(Pt, c, p, J6):
    """Exact pullback phi_1*(P - O_{E_1}) into deg-6 balanced Jacobian Jac(C_c)(F_p)."""
    if Pt is None:
        return J6.id
    uP, yP = Pt
    return J6.reduce([(c - uP) % p, 0, 1], [yP] if yP else [], 0)


# ---------------------------------------------------------------------------
# 5. Part 1: Exact Tate isogeny conservation on 8 small primes
# ---------------------------------------------------------------------------
def count_cubic_fp(coeffs, p):
    cnt = 1
    for x in range(p):
        v = p_eval(coeffs, x, p)
        if v == 0:
            cnt += 1
        elif pow(v, (p - 1) // 2, p) == 1:
            cnt += 2
    return cnt


def count_curve_fp_fp2_deg6(F, p):
    """Exact point counts N1 = #C(F_p) and N2 = #C(F_{p^2}) for monic deg-6 y^2 = F(x)."""
    # Over F_p: 2 points at infinity (inf+, inf-) since leading coeff = 1 is a square
    N1 = 2
    for x in range(p):
        v = p_eval(F, x, p)
        if v == 0:
            N1 += 1
        elif pow(v, (p - 1) // 2, p) == 1:
            N1 += 2
    # Over F_{p^2} = F_p[w]/(w^2 - nqr): 2 points at infinity
    nqr = 2
    while pow(nqr, (p - 1) // 2, p) != p - 1:
        nqr += 1
    N2 = 2
    half_pm1 = (p - 1) // 2
    for a0 in range(p):
        for a1 in range(p):
            # Evaluate F(a0 + a1*w) in F_{p^2}
            r0, r1 = 0, 0
            for coeff in reversed(F):
                # (r0 + r1*w)*(a0 + a1*w) + coeff
                nr0 = (r0 * a0 + r1 * a1 * nqr + coeff) % p
                nr1 = (r0 * a1 + r1 * a0) % p
                r0, r1 = nr0, nr1
            if r0 == 0 and r1 == 0:
                N2 += 1
            else:
                # Element in F_{p^2} is a square iff its norm r0^2 - nqr*r1^2 is a square in F_p!
                norm = (r0 * r0 - nqr * r1 * r1) % p
                if pow(norm, half_pm1, p) == 1:
                    N2 += 2
    return N1, N2


def verify_tate_small_primes():
    rows = []
    rng = random.Random(MASTER_SEED + 1)
    for p in SMALL_TATE_PRIMES:
        a, b = 1, 2
        if (4 * a**3 + 27 * b**2) % p == 0:
            b = 3
        f = [b, a, 0, 1]
        c = 1
        while p_eval(f, c, p) == 0:
            c += 1
        F, E2 = build_bielliptic_deg6(a, b, c, p)
        nE1 = count_cubic_fp(f, p)
        nE2 = count_cubic_fp(E2, p)
        t1 = p + 1 - nE1
        t2 = p + 1 - nE2

        # Method A: Frobenius characteristic polynomial from N1, N2
        N1, N2 = count_curve_fp_fp2_deg6(F, p)
        a1 = p + 1 - N1
        a2 = (a1 * a1 + N2 - (p * p + 1)) // 2
        assert a1 == t1 + t2, f"p={p}: a1={a1} != t1+t2={t1+t2}"
        assert a2 == t1 * t2 + 2 * p, f"p={p}: a2={a2} != t1*t2+2p"
        L1 = 1 - a1 + a2 - p * a1 + p * p
        assert L1 == nE1 * nE2

        # Method B: Exhaustive Jacobian divisor enumeration + group axioms + fast-path check + pullback
        J6 = RealGenus2Jac(F, p)
        all_J = J6.enumerate_all()
        assert len(all_J) == nE1 * nE2, f"p={p}: |Jac|={len(all_J)} != {nE1*nE2}"
        elems = list(all_J)
        for _ in range(80):
            A, B, C = rng.choice(elems), rng.choice(elems), rng.choice(elems)
            ab = J6.add(A, B)
            assert ab == J6.add_slow(A, B)
            assert ab in all_J
            assert ab == J6.add(B, A)
            assert J6.add(ab, C) == J6.add(A, J6.add(B, C))
            assert J6.add(A, J6.neg(A)) == J6.id

        # Pullback check for ALL k = 0..nE1 on a non-2-torsion point P in E1(F_p)
        P = None
        for x in range(p):
            v = p_eval(f, x, p)
            if v != 0 and pow(v, (p - 1) // 2, p) == 1:
                P = (x, tonelli(v, p))
                break
        DP = pullback_deg6(P, c, p, J6)
        for k in range(nE1 + 1):
            assert pullback_deg6(ec_mul(k, P, a, p), c, p, J6) == J6.mul(k, DP)

        rows.append(
            {
                "p": p,
                "a": a,
                "b": b,
                "c": c,
                "E1_order": nE1,
                "E2_order": nE2,
                "t1": t1,
                "t2": t2,
                "C_Fp_points": N1,
                "C_Fp2_points": N2,
                "frob_a1": a1,
                "frob_a2": a2,
                "L_at_1": L1,
                "enumerated_jac_order": len(all_J),
                "tate_exact_match": True,
            }
        )
    return rows


# ---------------------------------------------------------------------------
# 6. Part 2 & Part 3: 14 Certified Curves (12-20 bits) + Pullback + Smoothness Census
# ---------------------------------------------------------------------------
def count_factor_base_x(poly, B, p):
    """Exact count of x in [0, B) for which poly(x) is a quadratic residue (incl. 0) in F_p.
    This is the number of +-identified degree-1 factor-base points on y^2 = poly(x) with x < B.
    """
    half_pm1 = (p - 1) // 2
    cnt = 0
    for x in range(B):
        v = 0
        for coeff in reversed(poly):
            v = (v * x + coeff) % p
        if v == 0 or pow(v, half_pm1, p) == 1:
            cnt += 1
    return cnt


def find_random_jac_point(poly, p, is_deg5, fsqrt, rng):
    """Construct a genuine divisor D in Jac(C)(F_p) not in phi_1*(E_1) by adding two random affine points."""
    pts = []
    while len(pts) < 2:
        x = rng.randrange(1, p)
        y = fsqrt(p_eval(poly, x, p))
        if y is not None and y != 0:
            if not pts or (x != pts[0][0] and (x + pts[0][0]) % p != 0):
                pts.append((x, y))
    (x1, y1), (x2, y2) = pts
    u1 = (-(x1 + x2)) % p
    u0 = (x1 * x2) % p
    inv_dx = pow(x1 - x2, -1, p)
    v1 = ((y1 - y2) * inv_dx) % p
    v0 = (y1 - v1 * x1) % p
    v = (v0, v1) if v1 else ((v0,) if v0 else ())
    if is_deg5:
        return ((u0, u1, 1), v)
    return ((u0, u1, 1), v, 0)


def check_deg2_smooth_roots(u0, u1, p, inv2, fsqrt):
    """If x^2 + u1*x + u0 splits over F_p, return max(r1, r2); else return None."""
    disc = (u1 * u1 - 4 * u0) % p
    if disc == 0:
        r0 = (-u1 * inv2) % p
        return r0
    sd = fsqrt(disc)
    if sd is None:
        return None
    r1 = ((-u1 + sd) * inv2) % p
    r2 = ((-u1 - sd) * inv2) % p
    return r1 if r1 >= r2 else r2


def ols_slope(xs, ys):
    n = len(xs)
    mx = sum(xs) / n
    my = sum(ys) / n
    num = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    den = sum((x - mx) ** 2 for x in xs)
    slope = num / den
    intercept = my - slope * mx
    return round(slope, 4), round(intercept, 4)


def run_all(verbose=True):
    t_start = time.perf_counter()

    # Part 1: Exact Tate isogeny verification on 8 small primes
    tate_small = verify_tate_small_primes()
    if verbose:
        print(f"[Part 1] Tate isogeny verified on {len(tate_small)} small primes in {time.perf_counter()-t_start:.2f}s", file=sys.stderr, flush=True)

    # Part 2 & 3: 14 certified curves spanning 12..20 bits
    curve_results = []
    total_pullback_dl_checks = 0
    total_fast_slow_checks = 0
    deg6_raw_dp_obstruction_verified = 0

    all_cfgs = [("cof2_deg5", cfg) for cfg in COF2_CURVES] + [("prime_deg6", cfg) for cfg in PRIME_CURVES]

    for model_tag, cfg in all_cfgs:
        tc0 = time.perf_counter()
        cid = cfg["id"]
        bits = cfg["bits"]
        p = cfg["p"]
        a = cfg["a"]
        b = cfg["b"]
        c = cfg["c"]
        r = cfg["r"]
        N1 = cfg["N1"]
        N2 = cfg["N2"]
        P = cfg["P"]
        is_deg5 = model_tag == "cof2_deg5"
        rng = random.Random(MASTER_SEED + p + bits * 1009 + (1 if is_deg5 else 2))
        fsqrt = make_fast_sqrt(p)
        inv2 = (p + 1) // 2

        # --- Unconditional Curve & Subgroup Certification ---
        assert is_prime_exact(p) and is_prime_exact(r)
        assert r.bit_length() == bits
        assert N1 != p
        assert (4 * pow(a, 3, p) + 27 * b * b) % p != 0
        t1 = p + 1 - N1
        t2 = p + 1 - N2
        assert t1 * t1 <= 4 * p and t2 * t2 <= 4 * p
        px, py = P
        assert (py * py - (px * px * px + a * px + b)) % p == 0
        assert P is not None and ec_mul(r, P, a, p) is None
        if is_deg5:
            u0 = cfg["u0"]
            x0 = cfg["alpha"]
            assert N1 == 2 * r
            assert (u0**3 + a * u0 + b) % p == 0
            # Verify uniqueness of 2*r in Hasse interval (so #E1 == 2*r unconditionally!)
            # Note: since (u0, 0) has order 2 and P has order r (odd prime), 2*r | #E1;
            # and 2*(2*r) = 4*r > p + 1 + 2*sqrt(p) => #E1 == 2*r!
            assert 4 * r > p + 1 + 2 * math.isqrt(p) + 1
            H, gamma, F, E2 = build_birational_deg5(a, b, u0, x0, c, p)
            J = ImaginaryGenus2Jac(H, p)
            J6 = RealGenus2Jac(F, p)
            DP = pullback_deg5(P, u0, x0, gamma, p, J)
            DP6 = pullback_deg6(P, c, p, J6)
            curve_poly = H
        else:
            assert N1 == r
            assert 2 * r > p + 1 + 2 * math.isqrt(p) + 1
            F, E2 = build_bielliptic_deg6(a, b, c, p)
            J = RealGenus2Jac(F, p)
            J6 = J
            DP = pullback_deg6(P, c, p, J)
            DP6 = DP
            curve_poly = F

        # Certify E2 has a point annihilated by N2 (confirming E2 order)
        e2_a2, e2_a4, e2_a6 = E2[2], E2[1], E2[0]
        E2_pt = None
        for ex in range(1, 500):
            ey = fsqrt((ex * ex * ex + e2_a2 * ex * ex + e2_a4 * ex + e2_a6) % p)
            if ey is not None and ey != 0:
                E2_pt = (ex, ey)
                break
        assert E2_pt is not None and ec_mul_gen(N2, E2_pt, e2_a2, e2_a4, p) is None

        # --- Exact Pullback Homomorphism & Divisor Order Verification (10 random targets) ---
        assert DP != J.id
        assert J.mul(r, DP) == J.id, f"{cid}: [r]D_P != id"
        if is_deg5:
            assert DP6 != J6.id and J6.mul(r, DP6) == J6.id
        for _ in range(10):
            n_sec = rng.randrange(2, r - 1)
            Q = ec_mul(n_sec, P, a, p)
            if is_deg5:
                DQ = pullback_deg5(Q, u0, x0, gamma, p, J)
                assert J.mul(n_sec, DP) == DQ, f"{cid}: deg-5 pullback failed for n={n_sec}"
                # Cross-check on deg-6 model too!
                DQ6 = pullback_deg6(Q, c, p, J6)
                assert J6.mul(n_sec, DP6) == DQ6, f"{cid}: deg-6 cross-check failed for n={n_sec}"
            else:
                DQ = pullback_deg6(Q, c, p, J)
                assert J.mul(n_sec, DP) == DQ, f"{cid}: deg-6 pullback failed for n={n_sec}"
            total_pullback_dl_checks += 1

        # --- Tate Order Annihilation on Random Non-E1 Divisor + Fast-vs-Slow Cross-Check ---
        D_rand = find_random_jac_point(curve_poly, p, is_deg5, fsqrt, rng)
        assert J.mul(N1 * N2, D_rand) == J.id, f"{cid}: Tate order annihilation failed!"

        # Build 16 random walk steps in full Jac(C_c)(F_p) = <D_P, D_rand, D_rand2>
        D_rand2 = find_random_jac_point(curve_poly, p, is_deg5, fsqrt, rng)
        assert J.mul(N1 * N2, D_rand2) == J.id
        steps = []
        for _ in range(16):
            k1 = rng.randrange(1, r)
            k2 = rng.randrange(1, N2)
            k3 = rng.randrange(1, N2)
            S = J.add(J.add(J.mul(k1, DP), J.mul(k2, D_rand)), J.mul(k3, D_rand2))
            steps.append(S)

        # Cross-check fast add vs slow add on 50 random pairs
        for _ in range(50):
            A = rng.choice(steps)
            B_pt = rng.choice(steps)
            assert J.add(A, B_pt) == J.add_slow(A, B_pt), f"{cid}: fast/slow mismatch!"
            total_fast_slow_checks += 1

        # --- Factor Base Bounds & Exact Factor Base Sizes ---
        B_list = []
        for b_label, exp_val in B_EXPS:
            B_val = int(math.floor(p ** exp_val))
            fb_sz = count_factor_base_x(curve_poly, B_val, p)
            B_list.append((b_label, exp_val, B_val, fb_sz))
        B0, B1, B2 = B_list[0][2], B_list[1][2], B_list[2][2]

        # --- Smoothness Census 1: Full Jac(C_c)(F_p) via random-adding walk ---
        N_full = 80000 if bits <= 16 else (120000 if bits == 18 else 200000)
        D_cur = J.add(J.mul(rng.randrange(1, r), DP), J.mul(rng.randrange(1, N2), D_rand))
        full_deg2 = 0
        full_split = 0
        full_smooth = [0, 0, 0]
        # Fast deterministic step selection via LCG (avoiding cycle stalls)
        st_lcg = rng.randrange(1, 1 << 31)
        for _ in range(N_full):
            st_lcg = (st_lcg * 1103515245 + 12345) & 0x7FFFFFFF
            D_cur = J.add(D_cur, steps[(st_lcg >> 16) & 15])
            u_cur = D_cur[0]
            if len(u_cur) == 3:
                full_deg2 += 1
                mx_r = check_deg2_smooth_roots(u_cur[0], u_cur[1], p, inv2, fsqrt)
                if mx_r is not None:
                    full_split += 1
                    if mx_r < B2:
                        full_smooth[2] += 1
                        if mx_r < B1:
                            full_smooth[1] += 1
                            if mx_r < B0:
                                full_smooth[0] += 1

        # --- Smoothness Census 2: Subgroup <D_P> ---
        # For r <= 40000 (12..16 bits): EXACT 100% population census of all r-1 nonzero multiples [k]D_P!
        # For 18b & 20b: large random sample (N_dp = 60000 / 80000) by stepping along <P> on E_1!
        exact_dp_census = r <= 40000
        dp_split = 0
        dp_smooth = [0, 0, 0]
        dp_raw_deg6_smooth = [0, 0, 0]
        if exact_dp_census:
            N_dp = r - 1
            step_pt = P
            R_ec = None
        else:
            N_dp = N_full
            step_k = rng.randrange(2, r - 1)
            step_pt = ec_mul(step_k, P, a, p)
            R_ec = ec_mul(rng.randrange(1, r), P, a, p)

        # For prime_deg6, also define explicit PGL_2 Mobius coordinate t = 1/(x - s0) (s0 = 3)
        # to measure <D_P> smoothness once the raw x1 + x2 = 0 bielliptic involution symmetry is broken!
        s0_mob = 3
        for _ in range(N_dp):
            R_ec = ec_add(R_ec, step_pt, a, p)
            if R_ec is None:
                R_ec = ec_add(R_ec, step_pt, a, p)
            uR = R_ec[0]
            d_val = (uR - c) % p
            xR = fsqrt(d_val)
            if xR is not None:
                dp_split += 1
                if is_deg5:
                    # Birational degree-5 Cantor model roots: T1 = gamma/(xR - x0), T2 = gamma/(-xR - x0)
                    if xR != x0 and (-xR) % p != x0:
                        T1 = (gamma * pow(xR - x0, -1, p)) % p
                        T2 = (gamma * pow(-xR - x0, -1, p)) % p
                        mx_r = T1 if T1 >= T2 else T2
                        if mx_r < B2:
                            dp_smooth[2] += 1
                            if mx_r < B1:
                                dp_smooth[1] += 1
                                if mx_r < B0:
                                    dp_smooth[0] += 1
                else:
                    # Raw deg-6 roots are xR and (-xR) % p: check bielliptic symmetry obstruction!
                    nxR = (-xR) % p
                    mx_raw = xR if xR >= nxR else nxR
                    if mx_raw < B2:
                        assert xR == 0, "Only x=0 (u_R == c) can have both +-x < B < p/2!"
                        dp_raw_deg6_smooth[2] += 1
                        if mx_raw < B1:
                            dp_raw_deg6_smooth[1] += 1
                            if mx_raw < B0:
                                dp_raw_deg6_smooth[0] += 1
                    # Mobius-projected <D_P> roots: t1 = 1/(xR - s0), t2 = 1/(-xR - s0)
                    if xR != s0_mob and nxR != s0_mob:
                        T1 = pow(xR - s0_mob, -1, p)
                        T2 = pow(nxR - s0_mob, -1, p)
                        mx_r = T1 if T1 >= T2 else T2
                        if mx_r < B2:
                            dp_smooth[2] += 1
                            if mx_r < B1:
                                dp_smooth[1] += 1
                                if mx_r < B0:
                                    dp_smooth[0] += 1

        if not is_deg5:
            # Since B2 = floor(p^(3/4)) < p/2 for all p >= 2309, xR and p - xR cannot BOTH be < B2
            # unless xR == 0 (u_R == c), which occurs for at most the two points (c, +-sqrt(f(c)))!
            assert B2 < p // 2
            assert dp_raw_deg6_smooth[2] <= 2, f"{cid}: unexpected raw deg-6 <D_P> smooth count {dp_raw_deg6_smooth}"
            deg6_raw_dp_obstruction_verified += 1

        rho_baseline = math.sqrt(math.pi * r / 2.0)

        b_metrics = {}
        for idx_b, (b_label, exp_val, B_val, fb_sz) in enumerate(B_list):
            theo_density = (B_val * B_val) / (2.0 * p * p)
            full_yield = full_smooth[idx_b] / N_full
            dp_yield = dp_smooth[idx_b] / N_dp
            theo_rel_cost = fb_sz / theo_density
            meas_rel_cost_full = (fb_sz / full_yield) if full_smooth[idx_b] > 0 else None
            meas_rel_cost_dp = (fb_sz / dp_yield) if dp_smooth[idx_b] > 0 else None
            b_metrics[b_label] = {
                "B": B_val,
                "factor_base_size": fb_sz,
                "theo_density_B2_over_2p2": round(theo_density, 8),
                "full_jac_smooth_count": full_smooth[idx_b],
                "full_jac_yield": round(full_yield, 8),
                "full_jac_yield_over_theo": round(full_yield / theo_density, 4),
                "dp_smooth_count": dp_smooth[idx_b],
                "dp_yield": round(dp_yield, 8),
                "dp_yield_over_theo": round(dp_yield / theo_density, 4),
                "dp_raw_deg6_smooth_count": None if is_deg5 else dp_raw_deg6_smooth[idx_b],
                "theo_rel_cost": round(theo_rel_cost, 2),
                "meas_rel_cost_full": round(meas_rel_cost_full, 2) if meas_rel_cost_full is not None else None,
                "meas_rel_cost_dp": round(meas_rel_cost_dp, 2) if meas_rel_cost_dp is not None else None,
                "meas_full_over_rho": round(meas_rel_cost_full / rho_baseline, 2) if meas_rel_cost_full is not None else None,
                "theo_over_rho": round(theo_rel_cost / rho_baseline, 2),
            }

        curve_results.append(
            {
                "id": cid,
                "model": model_tag,
                "bits": bits,
                "p": p,
                "a": a,
                "b": b,
                "c": c,
                "r": r,
                "N1": N1,
                "N2": N2,
                "P": list(P),
                "rho_baseline_sqrt_pi_r_2": round(rho_baseline, 2),
                "N_full_samples": N_full,
                "N_dp_samples": N_dp,
                "exact_dp_census": exact_dp_census,
                "full_jac_split_frac": round(full_split / N_full, 4),
                "dp_split_frac": round(dp_split / N_dp, 4),
                "pullback_dl_checks": 10,
                "tate_annihilation_ok": True,
                "B_metrics": b_metrics,
            }
        )

        if verbose:
            bm2 = b_metrics["p^(2/3)"]
            bm3 = b_metrics["p^(3/4)"]
            print(
                f"[{cid:8s}] p={p:7d} r={r:6d} rho={rho_baseline:7.1f} | "
                f"p^2/3: full={bm2['full_jac_smooth_count']:3d} ({bm2['full_jac_yield_over_theo']:.2f}x th, cost/rho={bm2['meas_full_over_rho']}) | "
                f"p^3/4: full={bm3['full_jac_smooth_count']:3d} ({bm3['full_jac_yield_over_theo']:.2f}x th, cost/rho={bm3['meas_full_over_rho']}) "
                f"({time.perf_counter()-tc0:.2f}s)",
                file=sys.stderr,
                flush=True,
            )

    # --- OLS Scaling Fits of log(relation_collection_cost) vs log(p) across all 14 curves ---
    scaling_fits = {}
    for b_label, exp_val in B_EXPS:
        theo_exp = round(2.0 - exp_val, 4)
        xs_full, ys_full = [], []
        xs_dp, ys_dp = [], []
        xs_th, ys_th = [], []
        yield_ratios_full = []
        yield_ratios_dp = []
        for cr in curve_results:
            bm = cr["B_metrics"][b_label]
            lp = math.log(cr["p"])
            xs_th.append(lp)
            ys_th.append(math.log(bm["theo_rel_cost"]))
            if bm["meas_rel_cost_full"] is not None:
                xs_full.append(lp)
                ys_full.append(math.log(bm["meas_rel_cost_full"]))
                yield_ratios_full.append(bm["full_jac_yield_over_theo"])
            if bm["meas_rel_cost_dp"] is not None:
                xs_dp.append(lp)
                ys_dp.append(math.log(bm["meas_rel_cost_dp"]))
                yield_ratios_dp.append(bm["dp_yield_over_theo"])
        slope_full, int_full = ols_slope(xs_full, ys_full)
        slope_dp, int_dp = ols_slope(xs_dp, ys_dp)
        slope_th, int_th = ols_slope(xs_th, ys_th)
        scaling_fits[b_label] = {
            "theoretical_cost_exponent_2_minus_alpha": theo_exp,
            "n_curves_nonzero_full": len(xs_full),
            "n_curves_nonzero_dp": len(xs_dp),
            "ols_slope_meas_full_vs_logp": slope_full,
            "ols_slope_meas_dp_vs_logp": slope_dp,
            "ols_slope_theo_vs_logp": slope_th,
            "mean_yield_over_theo_full": round(statistics.mean(yield_ratios_full), 4),
            "mean_yield_over_theo_dp": round(statistics.mean(yield_ratios_dp), 4),
        }

    # Check Pollard rho OLS slope vs log(p) across all 14 curves (~0.500)
    rho_slope, _ = ols_slope(
        [math.log(cr["p"]) for cr in curve_results],
        [math.log(cr["rho_baseline_sqrt_pi_r_2"]) for cr in curve_results],
    )

    # Minimum measured full_jac cost / rho across ALL 14 curves & ALL 3 B choices (confirming >> 1 everywhere)
    min_cost_over_rho = min(
        cr["B_metrics"][b_label]["meas_full_over_rho"]
        for cr in curve_results
        for b_label, _ in B_EXPS
        if cr["B_metrics"][b_label]["meas_full_over_rho"] is not None
    )
    max_cost_over_rho_p23 = max(
        cr["B_metrics"]["p^(2/3)"]["meas_full_over_rho"]
        for cr in curve_results
        if cr["B_metrics"]["p^(2/3)"]["meas_full_over_rho"] is not None
    )

    elapsed = round(time.perf_counter() - t_start, 2)

    full_results = {
        "task": "T-1112",
        "master_seed": MASTER_SEED,
        "tate_small_primes": tate_small,
        "curves": curve_results,
        "scaling_fits": scaling_fits,
        "pollard_rho_ols_slope_vs_logp": rho_slope,
        "summary_checks": {
            "tate_small_primes_verified": len(tate_small),
            "certified_curves_count": len(curve_results),
            "cof2_deg5_curves": len(COF2_CURVES),
            "prime_deg6_curves": len(PRIME_CURVES),
            "total_pullback_dl_checks_passed": total_pullback_dl_checks,
            "total_fast_slow_jac_checks_passed": total_fast_slow_checks,
            "deg6_raw_dp_obstruction_curves_verified": deg6_raw_dp_obstruction_verified,
            "min_measured_rel_cost_over_rho": min_cost_over_rho,
            "max_measured_rel_cost_over_rho_p23": max_cost_over_rho_p23,
        },
        "elapsed_seconds": elapsed,
    }

    compact = {
        "task": "T-1112",
        "tate_small_primes_verified": len(tate_small),
        "certified_curves_count": len(curve_results),
        "cof2_deg5_curves": len(COF2_CURVES),
        "prime_deg6_curves": len(PRIME_CURVES),
        "bits_range": [min(c["bits"] for c in curve_results), max(c["bits"] for c in curve_results)],
        "total_pullback_dl_checks_passed": total_pullback_dl_checks,
        "total_fast_slow_jac_checks_passed": total_fast_slow_checks,
        "deg6_raw_dp_obstruction_curves_verified": deg6_raw_dp_obstruction_verified,
        "ols_slope_full_p23": scaling_fits["p^(2/3)"]["ols_slope_meas_full_vs_logp"],
        "ols_slope_full_p34": scaling_fits["p^(3/4)"]["ols_slope_meas_full_vs_logp"],
        "ols_slope_dp_p23": scaling_fits["p^(2/3)"]["ols_slope_meas_dp_vs_logp"],
        "ols_slope_dp_p34": scaling_fits["p^(3/4)"]["ols_slope_meas_dp_vs_logp"],
        "pollard_rho_ols_slope": rho_slope,
        "min_measured_rel_cost_over_rho": min_cost_over_rho,
        "max_measured_rel_cost_over_rho_p23": max_cost_over_rho_p23,
    }
    return full_results, compact


def main():
    write_flag = "--write" in sys.argv
    quiet_flag = "--quiet" in sys.argv
    full_results, compact = run_all(verbose=not quiet_flag)

    here = os.path.dirname(os.path.abspath(__file__))
    out_path = os.path.join(here, "t1112_results.json")
    if write_flag:
        with open(out_path, "w") as f:
            json.dump(full_results, f, separators=(",", ":"))
        if not quiet_flag:
            print(f"Wrote {out_path} ({os.path.getsize(out_path)} bytes)", file=sys.stderr, flush=True)
    elif os.path.exists(out_path):
        with open(out_path) as f:
            saved = json.load(f)
        a_cmp = {k: v for k, v in full_results.items() if k != "elapsed_seconds"}
        b_cmp = {k: v for k, v in saved.items() if k != "elapsed_seconds"}
        assert a_cmp == b_cmp, "Saved t1112_results.json does not match recomputed results!"
        if not quiet_flag:
            print("Verified verbatim match with saved t1112_results.json!", file=sys.stderr, flush=True)

    print(json.dumps(compact, sort_keys=True))


if __name__ == "__main__":
    main()
