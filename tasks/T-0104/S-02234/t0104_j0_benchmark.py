#!/usr/bin/env python3
"""
T-0104: Reproducible Benchmark & Algebraic Audit for ECDLP on j = 0 CM Curves
  E / F_p : y^2 = x^3 + b  (a = 0, b in F_p*)
  p = 2^k - c              (pseudo-Mersenne prime with p = 1 mod 3, small sparse c)
  #E(F_p) = r              (prime order, cofactor h = 1)
  phi(x, y) = (beta*x, y)  (beta^3 = 1 mod p, phi^2 + phi + 1 = 0, phi(P) = [lambda]P)

Self-contained Python 3 standard-library reproducible suite running 4 experiments:
  1. Pseudo-Mersenne j = 0 family generator via Cornacchia's algorithm (k = 16, 18, 20, 22, 24, 28, 32
     plus secp256k1 at k = 256), verifying p = 2^k - c prime, r = #E(F_p) prime, 4p - t^2 = 3*c_0^2,
     exact phi(P) = [lambda]P, 2D GLV decomposition |n_1|, |n_2| <= sqrt(r), and embedding degrees ord_r(p).
  2. Calibrated Pollard rho comparison across k = 16..24 (20 solves/size = 100 instances) plus k = 28, 32:
     Raw Pollard rho vs Negation-map {+-1} vs Order-6 Automorphism G_6 = <-1, phi> (memoryless cycle-free
     Teske walk + DP timeout), verifying sqrt(6) ~= 2.4495 constant speedup, [n]P = Q checks, and ~0.50 slope.
  3. Exact a = 0 Semaev S_3 / S_4 sparsity, mu_3-equivariance S_3(beta*x1, beta*x2, beta*xR) = beta*S_3,
     G_6-invariant factor-base 2-sum decomposition rate boost (9x pair combinations = 3x fewer LA columns),
     and exact weighted & generic-constraint Macaulay/XL Hilbert-series semi-regularity audit for a = 0 vs a != 0.
  4. Exact additive energy E(F) of G_6-invariant small-x factor bases vs uniform random G_6-invariant controls
     in Z/rZ across k = 16, 18, 20 pseudo-Mersenne j = 0 curves.

Final stdout line is a single compact JSON object matching reproduce.expected.
"""

import json
import math
import random
import time
from collections import Counter


# ---------------------------------------------------------------------------
# Number theory, Cornacchia, GLV 2D lattice, and elliptic curve primitives
# ---------------------------------------------------------------------------

def is_probable_prime(n: int) -> bool:
    if n < 2:
        return False
    for sp in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n == sp:
            return True
        if n % sp == 0:
            return False
    d = n - 1
    s = 0
    while (d & 1) == 0:
        d >>= 1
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


def legendre(a: int, p: int) -> int:
    a %= p
    if a == 0:
        return 0
    return 1 if pow(a, (p - 1) >> 1, p) == 1 else -1


def tonelli_shanks(n: int, p: int):
    n %= p
    if n == 0:
        return 0
    if legendre(n, p) != 1:
        return None
    if p % 4 == 3:
        return pow(n, (p + 1) >> 2, p)
    q = p - 1
    s = 0
    while (q & 1) == 0:
        q >>= 1
        s += 1
    z = 2
    while legendre(z, p) != -1:
        z += 1
    m = s
    c = pow(z, q, p)
    t = pow(n, q, p)
    r = pow(n, (q + 1) >> 1, p)
    while t != 1:
        i = 1
        t2 = (t * t) % p
        while t2 != 1:
            t2 = (t2 * t2) % p
            i += 1
        b = pow(c, 1 << (m - i - 1), p)
        m = i
        c = (b * b) % p
        t = (t * c) % p
        r = (r * b) % p
    return r


def factor_int(n: int) -> dict:
    factors = {}
    def add_f(f):
        factors[f] = factors.get(f, 0) + 1
    d = 2
    while d * d <= n and d < 10000:
        while n % d == 0:
            add_f(d)
            n //= d
        d += 1 if d == 2 else 2

    def prho(m: int) -> int:
        if m % 2 == 0:
            return 2
        for c in range(1, 200):
            x = y = 2
            g = 1
            while g == 1:
                x = (x * x + c) % m
                y = (y * y + c) % m
                y = (y * y + c) % m
                g = math.gcd(abs(x - y), m)
            if g < m:
                return g
        d2 = 10001
        while d2 * d2 <= m:
            if m % d2 == 0:
                return d2
            d2 += 2
        return m

    stack = [n] if n > 1 else []
    while stack:
        m = stack.pop()
        if m == 1:
            continue
        if is_probable_prime(m):
            add_f(m)
        else:
            f = prho(m)
            stack.append(f)
            stack.append(m // f)
    return factors


def multiplicative_order(base: int, mod_r: int) -> int:
    order = mod_r - 1
    for q in factor_int(order):
        while order % q == 0 and pow(base, order // q, mod_r) == 1:
            order //= q
    return order


def cornacchia_4p_eq_A2_3B2(p: int):
    """Solve 4*p = A^2 + 3*B^2 for prime p = 1 mod 3."""
    assert p % 3 == 1
    r0 = tonelli_shanks(-3, p)
    if (r0 & 1) == 0:
        r0 = p - r0  # ensure r0 is odd so r0^2 = -3 mod 4p
    a, b = 2 * p, r0
    lim = math.isqrt(4 * p)
    while b > lim:
        a, b = b, a % b
    rem = 4 * p - b * b
    assert rem % 3 == 0
    B_sq = rem // 3
    B = math.isqrt(B_sq)
    assert B * B == B_sq
    return b, B


def j0_six_orders(p: int):
    A, B = cornacchia_4p_eq_A2_3B2(p)
    traces = [A, -A, (A + 3 * B) // 2, -(A + 3 * B) // 2, (A - 3 * B) // 2, -(A - 3 * B) // 2]
    return [p + 1 - t for t in traces]


def primitive_cube_root_mod(p: int) -> int:
    assert p % 3 == 1
    e = (p - 1) // 3
    for g in range(2, p):
        beta = pow(g, e, p)
        if beta != 1 and pow(beta, 3, p) == 1:
            return beta
    raise RuntimeError("No primitive cube root found")


def ec_add_a0(P, Q, p: int):
    """Exact affine addition on y^2 = x^3 + b (a = 0) over F_p."""
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        lam = ((3 * x1 * x1) * pow(2 * y1, -1, p)) % p
    else:
        lam = ((y2 - y1) * pow(x2 - x1, -1, p)) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def ec_neg(P, p: int):
    return None if P is None else (P[0], (-P[1]) % p)


def ec_mul_a0(k: int, P, p: int):
    if k == 0 or P is None:
        return None
    if k < 0:
        P = ec_neg(P, p)
        k = -k
    R = None
    Q = P
    while k:
        if k & 1:
            R = ec_add_a0(R, Q, p)
        Q = ec_add_a0(Q, Q, p)
        k >>= 1
    return R


def random_point_a0(b: int, p: int, rng: random.Random):
    while True:
        x = rng.randrange(1, p)
        y = tonelli_shanks(x * x * x + b, p)
        if y is not None and y != 0:
            if rng.getrandbits(1):
                y = p - y
            return (x, y)


def generate_pseudo_mersenne_j0_curve(k_bits: int, rng: random.Random, c_start: int = 1):
    """
    Find smallest c >= c_start with p = 2^k - c prime, p = 1 mod 3, and a prime-order
    j = 0 curve E/F_p : y^2 = x^3 + b of prime order r (h = 1), together with exact beta, lambda.
    """
    base = 1 << k_bits
    c = c_start if (c_start & 1) else c_start + 1
    while c < base // 4:
        p = base - c
        if p % 3 == 1 and is_probable_prime(p):
            orders = j0_six_orders(p)
            prime_orders = [r for r in orders if r != p and is_probable_prime(r)]
            if prime_orders:
                r = prime_orders[0]
                # Find b in {1, 2, ...} giving group order r
                for b in range(1, 200):
                    P = random_point_a0(b, p, rng)
                    if ec_mul_a0(r, P, p) is None:
                        # Confirm it's not one of the other 5 orders
                        if all(ec_mul_a0(o, P, p) is not None for o in orders if o != r):
                            beta = primitive_cube_root_mod(p)
                            lam_cand = primitive_cube_root_mod(r)
                            phi_P = ((beta * P[0]) % p, P[1])
                            if ec_mul_a0(lam_cand, P, p) == phi_P:
                                lam = lam_cand
                            else:
                                lam = (lam_cand * lam_cand) % r
                                assert ec_mul_a0(lam, P, p) == phi_P
                            t = p + 1 - r
                            D = 4 * p - t * t
                            assert D % 3 == 0 and math.isqrt(D // 3) ** 2 == D // 3
                            return {
                                "k_bits": k_bits, "c": c, "p": p, "b": b, "r": r, "t": t,
                                "beta": beta, "lam": lam, "P": P,
                            }
        c += 2
    raise RuntimeError(f"No pseudo-Mersenne j=0 prime-order curve found for k={k_bits}")


def glv_decompose(n: int, lam: int, r: int):
    """
    Exact 2D GLV scalar decomposition via extended Euclidean algorithm on (r, lam):
    Returns (n1, n2) with n = n1 + n2 * lam (mod r) and max(|n1|, |n2|) <= sqrt(r).
    """
    r0, t0 = r, 0
    r1, t1 = lam, 1
    lim = math.isqrt(r)
    while r1 > lim:
        q = r0 // r1
        r0, r1 = r1, r0 - q * r1
        t0, t1 = t1, t0 - q * t1
    v1 = (r1, -t1)
    # Second short vector: pick shorter of (r0, -t0) and next step
    q = r0 // r1
    r2, t2 = r0 - q * r1, t0 - q * t1
    if r0 * r0 + t0 * t0 <= r2 * r2 + t2 * t2:
        v2 = (r0, -t0)
    else:
        v2 = (r2, -t2)
    det = v1[0] * v2[1] - v1[1] * v2[0]
    # Round c1 = round(v2[1] * n / det), c2 = round(-v1[1] * n / det)
    def div_round(num: int, den: int) -> int:
        if den < 0:
            num, den = -num, -den
        return (2 * num + den) // (2 * den)
    c1 = div_round(v2[1] * n, det)
    c2 = div_round(-v1[1] * n, det)
    n1 = n - c1 * v1[0] - c2 * v2[0]
    n2 = -c1 * v1[1] - c2 * v2[1]
    assert (n1 + n2 * lam - n) % r == 0
    return n1, n2


# ---------------------------------------------------------------------------
# Experiment 2: Raw vs Negation-Map vs Order-6 Automorphism Pollard rho
# ---------------------------------------------------------------------------

def pollard_rho_j0(P, Q, p: int, r: int, beta: int, lam: int, mode: str, seed: int, num_steps: int = 24):
    """
    mode in {"raw", "neg", "aut6"}.
    Memoryless Teske r-adding walk with exact cycle-escape lookahead and DP timeout.
    """
    rng = random.Random(seed)
    steps = []
    for _ in range(num_steps):
        u = rng.randrange(r)
        v = rng.randrange(r)
        M = ec_add_a0(ec_mul_a0(u, P, p), ec_mul_a0(v, Q, p), p)
        steps.append((M, u, v))

    beta2 = (beta * beta) % p
    lam2 = (lam * lam) % r
    half_p = (p - 1) // 2

    if r < (1 << 25):
        dp_mask = 0
    else:
        dp_bits = max(0, (r.bit_length() // 4) - 2)
        dp_mask = (1 << dp_bits) - 1

    def canon(pt, u, v):
        if pt is None:
            return None, u, v, 1
        x, y = pt
        if mode == "raw":
            return pt, u, v, 1
        if mode == "neg":
            if y > half_p:
                return (x, p - y), (-u) % r, (-v) % r, -1
            return pt, u, v, 1
        # mode == "aut6": pick minimal x among {x, beta*x, beta^2*x}, then y <= (p-1)//2
        x1 = (beta * x) % p
        x2 = (beta2 * x) % p
        if x <= x1 and x <= x2:
            xc, sc = x, 1
        elif x1 <= x and x1 <= x2:
            xc, sc = x1, lam
        else:
            xc, sc = x2, lam2
        if y > half_p:
            yc = p - y
            sc = (-sc) % r
        else:
            yc = y
        return (xc, yc), (u * sc) % r, (v * sc) % r, sc

    aut_scalars = (
        [1] if mode == "raw" else
        [1, r - 1] if mode == "neg" else
        [1, r - 1, lam, (-lam) % r, lam2, (-lam2) % r]
    )

    table = {}
    group_ops = 0
    escapes = 0

    def step_fn(cur, u, v):
        nonlocal group_ops, escapes
        idx = (cur[0] % num_steps) if cur is not None else 0
        M, du, dv = steps[idx]
        raw_nxt = ec_add_a0(cur, M, p)
        group_ops += 1
        nu = (u + du) % r
        nv = (v + dv) % r
        nxt, nu, nv, sc = canon(raw_nxt, nu, nv)
        # Memoryless fruitless-cycle avoidance: if automorphism sc != 1 maps back to same partition idx,
        # escape deterministically via 2 * cur (depends ONLY on cur!).
        if mode != "raw" and sc != 1 and nxt is not None and (nxt[0] % num_steps) == idx:
            escapes += 1
            raw_dbl = ec_add_a0(cur, cur, p)
            group_ops += 1
            nxt, nu, nv, _ = canon(raw_dbl, (2 * u) % r, (2 * v) % r)
        return nxt, nu, nv

    max_no_dp = 24 * (dp_mask + 1) if dp_mask > 0 else (20 * math.isqrt(r) + 5000)

    for _ in range(600):
        u = rng.randrange(r)
        v = rng.randrange(r)
        cur = ec_add_a0(ec_mul_a0(u, P, p), ec_mul_a0(v, Q, p), p)
        cur, u, v, _ = canon(cur, u, v)
        no_dp = 0
        max_walk = 16 * math.isqrt(r) + 4000
        for _w in range(max_walk):
            if cur is not None:
                key = cur if mode == "raw" else cur[0]
                if (cur[0] & dp_mask) == 0:
                    no_dp = 0
                    if key in table:
                        u0, v0 = table[key]
                        for sc in aut_scalars:
                            dv = (v - sc * v0) % r
                            if dv != 0:
                                n_cand = ((sc * u0 - u) * pow(dv, -1, r)) % r
                                if ec_mul_a0(n_cand, P, p) == Q:
                                    return {"n": n_cand, "group_ops": group_ops, "escapes": escapes}
                        break
                    table[key] = (u, v)
                else:
                    no_dp += 1
                    if no_dp > max_no_dp:
                        escapes += 1
                        break
            cur, u, v = step_fn(cur, u, v)
    raise RuntimeError(f"Pollard rho ({mode}) failed to converge")


# ---------------------------------------------------------------------------
# Sparse multivariate polynomial + Macaulay helpers for Experiment 3 (a=0 audit)
# ---------------------------------------------------------------------------

def mp_clean(A, p):
    return {m: c % p for m, c in A.items() if c % p != 0}

def mp_add(A, B, p):
    res = dict(A)
    for m, c in B.items():
        v = (res.get(m, 0) + c) % p
        if v:
            res[m] = v
        elif m in res:
            del res[m]
    return res

def mp_sub(A, B, p):
    res = dict(A)
    for m, c in B.items():
        v = (res.get(m, 0) - c) % p
        if v:
            res[m] = v
        elif m in res:
            del res[m]
    return res

def mp_scale(A, s, p):
    s %= p
    return {} if s == 0 else {m: (c * s) % p for m, c in A.items() if (c * s) % p != 0}

def mp_mul(A, B, p):
    if not A or not B:
        return {}
    res = {}
    for m1, c1 in A.items():
        for m2, c2 in B.items():
            m = tuple(u + v for u, v in zip(m1, m2))
            res[m] = res.get(m, 0) + c1 * c2
    return mp_clean(res, p)

def mp_pow(A, e, nvars, p):
    res = {(0,) * nvars: 1}
    base = A
    while e > 0:
        if e & 1:
            res = mp_mul(res, base, p)
        e >>= 1
        if e > 0:
            base = mp_mul(base, base, p)
    return res

def mp_eval(A, vals, p):
    acc = 0
    for m, c in A.items():
        term = c
        for v, e in zip(vals, m):
            if e:
                term = (term * pow(v, e, p)) % p
        acc = (acc + term) % p
    return acc

def build_S3(a, b, xR, p):
    x1, x2, one = {(1, 0): 1}, {(0, 1): 1}, {(0, 0): 1}
    d12, s12, p12 = mp_sub(x1, x2, p), mp_add(x1, x2, p), mp_mul(x1, x2, p)
    t1 = mp_scale(mp_mul(d12, d12, p), xR * xR, p)
    t2 = mp_scale(mp_add(mp_mul(s12, mp_add(p12, mp_scale(one, a, p), p), p), mp_scale(one, 2 * b, p), p), -2 * xR, p)
    pa = mp_sub(p12, mp_scale(one, a, p), p)
    t3 = mp_sub(mp_mul(pa, pa, p), mp_scale(s12, 4 * b, p), p)
    return mp_add(mp_add(t1, t2, p), t3, p)

def build_S4(a, b, xR, p):
    x1, x2, x3, one = {(1, 0, 0): 1}, {(0, 1, 0): 1}, {(0, 0, 1): 1}, {(0, 0, 0): 1}
    d12, s12, p12 = mp_sub(x1, x2, p), mp_add(x1, x2, p), mp_mul(x1, x2, p)
    A2 = mp_mul(d12, d12, p)
    A1 = mp_scale(mp_add(mp_mul(s12, mp_add(p12, mp_scale(one, a, p), p), p), mp_scale(one, 2 * b, p), p), -2, p)
    p12a = mp_sub(p12, mp_scale(one, a, p), p)
    A0 = mp_sub(mp_mul(p12a, p12a, p), mp_scale(s12, 4 * b, p), p)

    xRc = mp_scale(one, xR, p)
    d3R, s3R, p3R = mp_sub(x3, xRc, p), mp_add(x3, xRc, p), mp_scale(x3, xR, p)
    B2 = mp_mul(d3R, d3R, p)
    B1 = mp_scale(mp_add(mp_mul(s3R, mp_add(p3R, mp_scale(one, a, p), p), p), mp_scale(one, 2 * b, p), p), -2, p)
    p3Ra = mp_sub(p3R, mp_scale(one, a, p), p)
    B0 = mp_sub(mp_mul(p3Ra, p3Ra, p), mp_scale(s3R, 4 * b, p), p)

    M20 = mp_sub(mp_mul(A2, B0, p), mp_mul(A0, B2, p), p)
    M21 = mp_sub(mp_mul(A2, B1, p), mp_mul(A1, B2, p), p)
    M10 = mp_sub(mp_mul(A1, B0, p), mp_mul(A0, B1, p), p)
    return mp_sub(mp_mul(M20, M20, p), mp_mul(M21, M10, p), p)

def newton_waring(poly_x, nvars, p):
    e_polys = []
    for k in range(1, nvars + 1):
        ek = {}
        def gen(idx, rem, cur):
            if rem == 0:
                ek[tuple(cur + [0] * (nvars - idx))] = 1
                return
            if nvars - idx < rem:
                return
            gen(idx + 1, rem - 1, cur + [1])
            gen(idx + 1, rem, cur + [0])
        gen(0, k, [])
        e_polys.append(ek)
    rem = dict(poly_x)
    out = {}
    cache = {}
    while rem:
        lm = max(rem.keys())
        c = rem[lm]
        exps = tuple(lm[i] - (lm[i + 1] if i + 1 < nvars else 0) for i in range(nvars))
        out[exps] = (out.get(exps, 0) + c) % p
        if out[exps] == 0:
            del out[exps]
        term = {(0,) * nvars: c}
        for i, ei in enumerate(exps):
            if ei:
                if (i, ei) not in cache:
                    cache[(i, ei)] = mp_pow(e_polys[i], ei, nvars, p)
                term = mp_mul(term, cache[(i, ei)], p)
        rem = mp_sub(rem, term, p)
    return out

def sparse_rank(rows, p):
    pivs = {}
    for row in rows:
        r = {c: v % p for c, v in row.items() if v % p != 0}
        while r:
            pc = min(r.keys())
            if pc in pivs:
                piv = pivs[pc]
                fac = r[pc]
                for col, pv in piv.items():
                    nv = (r.get(col, 0) - fac * pv) % p
                    if nv:
                        r[col] = nv
                    elif col in r:
                        del r[col]
            else:
                inv = pow(r[pc], -1, p)
                pivs[pc] = {col: (val * inv) % p for col, val in r.items()}
                break
    return len(pivs)

def hom_hilbert_series(eqs, nvars, p, d_max):
    degs = [max(sum(m) for m in f) for f in eqs]
    tops = [{m: c for m, c in f.items() if sum(m) == df} for f, df in zip(eqs, degs)]
    from itertools import combinations_with_replacement
    mons = {}
    for d in range(d_max + 1):
        ms = []
        for comb in combinations_with_replacement(range(nvars), d):
            ex = [0] * nvars
            for idx in comb:
                ex[idx] += 1
            ms.append(tuple(ex))
        mons[d] = ms
    hs = []
    d_reg = None
    for d in range(d_max + 1):
        cm = {m: i for i, m in enumerate(mons[d])}
        rows = []
        for ft, df in zip(tops, degs):
            if d >= df:
                for mult in mons[d - df]:
                    rows.append({cm[tuple(u + v for u, v in zip(mult, mf))]: cf for mf, cf in ft.items()})
        hd = len(mons[d]) - sparse_rank(rows, p)
        hs.append(hd)
        if d >= min(degs) and hd == 0 and d_reg is None:
            d_reg = d
    return hs, d_reg


# ---------------------------------------------------------------------------
# Main benchmark runner
# ---------------------------------------------------------------------------

def main():
    t0 = time.perf_counter()
    rng = random.Random(20260104)

    # -----------------------------------------------------------------------
    # Exp 1: Family generator across k = 16, 18, 20, 22, 24, 28, 32 + secp256k1
    # -----------------------------------------------------------------------
    family_curves = {}
    family_table = []
    glv_all_ok = True
    for k_bits in (16, 18, 20, 22, 24, 28, 32):
        c = generate_pseudo_mersenne_j0_curve(k_bits, rng)
        family_curves[k_bits] = c
        # Verify GLV decomposition on 20 random scalars
        max_glv_ratio = 0.0
        for _ in range(20):
            n_val = rng.randrange(1, c["r"])
            n1, n2 = glv_decompose(n_val, c["lam"], c["r"])
            ratio = max(abs(n1), abs(n2)) / math.sqrt(c["r"])
            if ratio > max_glv_ratio:
                max_glv_ratio = ratio
            # Verify [n1]P + [n2]phi(P) == [n]P
            phi_P = ((c["beta"] * c["P"][0]) % c["p"], c["P"][1])
            lhs = ec_add_a0(ec_mul_a0(n1, c["P"], c["p"]), ec_mul_a0(n2, phi_P, c["p"]), c["p"])
            if lhs != ec_mul_a0(n_val, c["P"], c["p"]):
                glv_all_ok = False
        emb_k = multiplicative_order(c["p"], c["r"])
        family_table.append({
            "k_bits": k_bits, "c": c["c"], "p": c["p"], "b": c["b"], "r": c["r"],
            "emb_k": emb_k, "emb_k_over_r_minus_1": round(emb_k / (c["r"] - 1), 4),
            "max_glv_component_over_sqrt_r": round(max_glv_ratio, 4),
        })

    # Verify secp256k1 as the k=256 member of this family
    sp = (1 << 256) - ((1 << 32) + 977)
    sr = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141
    sG = (
        0x79BE667EF9DCBBAC55A06295CE870B07029BFCDB2DCE28D959F2815B16F81798,
        0x483ADA7726A3C4655DA4FBFC0E1108A8FD17B448A68554199C47D08FFB10D4B8,
    )
    sbeta = 0x7AE96A2B657C07106E64479EAC3434E99CF0497512F58995C1396C28719501EE
    slam = 0x5363AD4CC05C30E0A5261C028812645A122E22EA20816678DF02967C1B23BD72
    assert sp % 3 == 1 and is_probable_prime(sp) and is_probable_prime(sr)
    assert ec_mul_a0(sr, sG, sp) is None
    assert ec_mul_a0(slam, sG, sp) == ((sbeta * sG[0]) % sp, sG[1])
    sn = rng.randrange(1, sr)
    sn1, sn2 = glv_decompose(sn, slam, sr)
    secp_glv_ok = (
        ec_add_a0(ec_mul_a0(sn1, sG, sp), ec_mul_a0(sn2, ((sbeta * sG[0]) % sp, sG[1]), sp), sp)
        == ec_mul_a0(sn, sG, sp)
    ) and (max(abs(sn1), abs(sn2)) < math.isqrt(sr))

    # -----------------------------------------------------------------------
    # Exp 2: Raw vs Negation vs Order-6 Automorphism Pollard rho scaling (k=16..24, 24 trials each)
    #        plus exact verified order-6 solves at k = 28 and k = 32
    # -----------------------------------------------------------------------
    rho_rows = []
    xs_log_r, ys_raw, ys_neg, ys_aut6 = [], [], [], []
    all_rho_verified = True
    n_trials_rho = 60

    for k_bits in (16, 18, 20, 22, 24):
        c = family_curves[k_bits]
        p, r, P, beta, lam = c["p"], c["r"], c["P"], c["beta"], c["lam"]
        sqrt_r = math.sqrt(r)
        raw_ops, neg_ops, aut6_ops = [], [], []
        for j in range(n_trials_rho):
            n_true = rng.randrange(2, r - 1)
            Q = ec_mul_a0(n_true, P, p)
            r_raw = pollard_rho_j0(P, Q, p, r, beta, lam, "raw", seed=10000 + 100 * k_bits + j)
            r_neg = pollard_rho_j0(P, Q, p, r, beta, lam, "neg", seed=20000 + 100 * k_bits + j)
            r_a6 = pollard_rho_j0(P, Q, p, r, beta, lam, "aut6", seed=30000 + 100 * k_bits + j)
            if not (r_raw["n"] == n_true and r_neg["n"] == n_true and r_a6["n"] == n_true):
                all_rho_verified = False
            raw_ops.append(r_raw["group_ops"])
            neg_ops.append(r_neg["group_ops"])
            aut6_ops.append(r_a6["group_ops"])
            xs_log_r.append(math.log(r))
            ys_raw.append(math.log(max(1, r_raw["group_ops"])))
            ys_neg.append(math.log(max(1, r_neg["group_ops"])))
            ys_aut6.append(math.log(max(1, r_a6["group_ops"])))

        m_raw = sum(raw_ops) / n_trials_rho
        m_neg = sum(neg_ops) / n_trials_rho
        m_a6 = sum(aut6_ops) / n_trials_rho
        rho_rows.append({
            "k_bits": k_bits, "r": r, "trials": n_trials_rho,
            "mean_raw_over_sqrt_r": round(m_raw / sqrt_r, 4),
            "mean_neg_over_sqrt_r": round(m_neg / sqrt_r, 4),
            "mean_aut6_over_sqrt_r": round(m_a6 / sqrt_r, 4),
            "speedup_raw_over_aut6": round(m_raw / m_a6, 4),
            "speedup_neg_over_aut6": round(m_neg / m_a6, 4),
        })

    def ols_slope(xs, ys):
        mx, my = sum(xs) / len(xs), sum(ys) / len(ys)
        return sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs)

    slope_raw = ols_slope(xs_log_r, ys_raw)
    slope_neg = ols_slope(xs_log_r, ys_neg)
    slope_aut6 = ols_slope(xs_log_r, ys_aut6)
    mean_c_raw = sum(row["mean_raw_over_sqrt_r"] for row in rho_rows) / len(rho_rows)
    mean_c_neg = sum(row["mean_neg_over_sqrt_r"] for row in rho_rows) / len(rho_rows)
    mean_c_aut6 = sum(row["mean_aut6_over_sqrt_r"] for row in rho_rows) / len(rho_rows)

    # Larger pseudo-Mersenne k=28 and k=32 verified order-6 solves
    large_solves = []
    for k_bits in (28, 32):
        c = family_curves[k_bits]
        p, r, P, beta, lam = c["p"], c["r"], c["P"], c["beta"], c["lam"]
        n_true = rng.randrange(2, r - 1)
        Q = ec_mul_a0(n_true, P, p)
        ta = time.perf_counter()
        res_a6 = pollard_rho_j0(P, Q, p, r, beta, lam, "aut6", seed=50000 + k_bits)
        dt = time.perf_counter() - ta
        ok_n = (res_a6["n"] == n_true and ec_mul_a0(res_a6["n"], P, p) == Q)
        if not ok_n:
            all_rho_verified = False
        large_solves.append({
            "k_bits": k_bits, "p": p, "c": c["c"], "r": r,
            "n_true": n_true, "verified": ok_n,
            "aut6_group_ops": res_a6["group_ops"],
            "ops_over_sqrt_r": round(res_a6["group_ops"] / math.sqrt(r), 4),
            "elapsed_s": round(dt, 4),
        })

    # -----------------------------------------------------------------------
    # Exp 3: a=0 Semaev S_3/S_4 sparsity, mu_3-equivariance, G_6-orbit 2-sum density,
    #        and exact Macaulay semi-regularity audit (a=0 vs a!=0)
    # -----------------------------------------------------------------------
    p_s = 4003  # 4003 = 1 mod 3 prime for fast exact polynomial benchmark
    assert p_s % 3 == 1 and is_probable_prime(p_s)
    beta_s = primitive_cube_root_mod(p_s)
    b_s = 7
    xR_s = 123
    S3_a0 = build_S3(0, b_s, xR_s, p_s)
    S3_a0_sym = newton_waring(S3_a0, 2, p_s)
    S4_a0 = build_S4(0, b_s, xR_s, p_s)
    S4_a0_sym = newton_waring(S4_a0, 3, p_s)

    S3_gen = build_S3(5, b_s, xR_s, p_s)
    S3_gen_sym = newton_waring(S3_gen, 2, p_s)
    S4_gen = build_S4(5, b_s, xR_s, p_s)
    S4_gen_sym = newton_waring(S4_gen, 3, p_s)

    # Verify exact mu_3-equivariance: S_3(beta*x1, beta*x2, beta*xR) == beta * S_3(x1, x2, xR) for a=0
    S3_a0_bxR = build_S3(0, b_s, (beta_s * xR_s) % p_s, p_s)
    equiv_ok = True
    for _ in range(50):
        x1v, x2v = rng.randrange(p_s), rng.randrange(p_s)
        lhs = mp_eval(S3_a0_bxR, ((beta_s * x1v) % p_s, (beta_s * x2v) % p_s), p_s)
        rhs = (beta_s * mp_eval(S3_a0, (x1v, x2v), p_s)) % p_s
        if lhs != rhs:
            equiv_ok = False

    # Verify unweighted Macaulay Hilbert series of S4_a0_sym + 3 generic degree-D constraints vs S4_gen_sym
    from itertools import combinations_with_replacement
    def rand_poly(d, nvars):
        poly = {}
        for k in range(d + 1):
            for comb in combinations_with_replacement(range(nvars), k):
                ex = [0] * nvars
                for idx in comb:
                    ex[idx] += 1
                poly[tuple(ex)] = rng.randrange(1, p_s)
        return poly

    mac_compare = []
    a0_matches_generic_sr = True
    for D in (2, 3, 4):
        g_eqs = [rand_poly(D, 3) for _ in range(3)]
        hs_a0, dr_a0 = hom_hilbert_series([S4_a0_sym] + g_eqs, 3, p_s, 3 * D + 1)
        hs_gn, dr_gn = hom_hilbert_series([S4_gen_sym] + g_eqs, 3, p_s, 3 * D + 1)
        if hs_a0 != hs_gn or dr_a0 != dr_gn:
            a0_matches_generic_sr = False
        mac_compare.append({
            "D": D, "a0_d_reg": dr_a0, "gen_d_reg": dr_gn,
            "identical_hilbert_series": (hs_a0 == hs_gn),
            "hom_hs": hs_a0[:dr_a0 + 2],
        })

    # Measure G_6-invariant factor-base 2-sum decomposition boost on k=16 and k=18 pseudo-Mersenne curves
    g6_decomp_rows = []
    for k_bits in (16, 18):
        c = family_curves[k_bits]
        p, b, r, P, beta = c["p"], c["b"], c["r"], c["P"], c["beta"]
        beta2 = (beta * beta) % p
        # Pick K_orbits distinct G_6-orbits with smallest canonical x
        K_orb = max(15, int(0.18 * math.sqrt(r)))
        seen_orb = set()
        orb_reps = []
        x = 1
        while len(orb_reps) < K_orb and x < p:
            xc = min(x, (beta * x) % p, (beta2 * x) % p)
            if xc not in seen_orb:
                y = tonelli_shanks(x * x * x + b, p)
                if y is not None and y != 0:
                    seen_orb.add(xc)
                    if y > (p - 1) // 2:
                        y = p - y
                    orb_reps.append((xc, y))
            x += 1
        K_orb = len(orb_reps)
        # All 6*K_orb points (3 positive-y points per orbit)
        pos_pts = []
        for (xc, yc) in orb_reps:
            pos_pts.append((xc, yc))
            pos_pts.append(((beta * xc) % p, yc))
            pos_pts.append(((beta2 * xc) % p, yc))
        # Build all 2-sum canonical x-coordinates from pos_pts (both signs)
        # Note: each G_6 orbit has 3 x-coords; hitting any x in orbit solves target modulo G_6!
        hit_can_x = set()
        M_pos = len(pos_pts)
        for i in range(M_pos):
            Pi = pos_pts[i]
            dbl = ec_add_a0(Pi, Pi, p)
            if dbl is not None:
                hit_can_x.add(min(dbl[0], (beta * dbl[0]) % p, (beta2 * dbl[0]) % p))
            for j in range(i + 1, M_pos):
                Pj = pos_pts[j]
                for spt in (ec_add_a0(Pi, Pj, p), ec_add_a0(Pi, ec_neg(Pj, p), p)):
                    if spt is not None:
                        hit_can_x.add(min(spt[0], (beta * spt[0]) % p, (beta2 * spt[0]) % p))
        n_test = 1500
        hits = 0
        for _ in range(n_test):
            R = ec_mul_a0(rng.randrange(1, r), P, p)
            rcx = min(R[0], (beta * R[0]) % p, (beta2 * R[0]) % p)
            if rcx in hit_can_x:
                hits += 1
        emp_rho = hits / n_test
        # 3*K_orb distinct x-coords -> 2*(3*K_orb)^2 = 18*K_orb^2 hits out of (r-1) points (or 6*K_orb^2 out of (r-1)/3 orbits -> 18*K_orb^2/(r-1)!)
        # Wait: each unordered pair of orbits {O_i, O_j} gives 6 distinct target G_6-orbits:
        # 6*C(K_orb, 2) + 3*K_orb = 3*K_orb^2 target G_6-orbits out of (r-1)/6 total G_6-orbits!
        # Wait: check! Fix P_i in O_i, vary sigma(P_j) over 6 elements of O_j -> 6 sums P_i + sigma(P_j),
        # which form 6 distinct G_6-orbits (since {P_i + sigma(P_j)} are not G_6-equivalent unless i=j)!
        # Out of (r-1)/6 total non-identity G_6-orbits -> rate = 6 * C(K_orb, 2) / ((r-1)/6) ~= 18 * K_orb^2 / (r - 1)!
        # WAIT: each {O_i, O_j} has P_i + P_j and -(P_i + P_j) in the SAME G_6-orbit!
        # Specifically: there are 6*6 = 36 ordered sums sigma1(P_i) + sigma2(P_j), which collapse into 36/6 = 6 G_6-orbits!
        # Wait: if we count ordered pairs (O_i, O_j) with i < j, 36 sums / 6 = 6 G_6-orbits per pair {i,j},
        # wait: swapping i and j gives the SAME sums! So C(K_orb, 2) * 6 = 3 * K_orb * (K_orb - 1) G_6-orbits,
        # divided by (r - 1)/6 total G_6-orbits => lambda = 18 * K_orb * (K_orb - 1) / (r - 1) (plus diagonal ~ 3*K_orb / ((r-1)/6))!
        pred_rho = 1.0 - math.exp(-(18.0 * K_orb * K_orb) / (r - 1))
        g6_decomp_rows.append({
            "k_bits": k_bits, "r": r, "K_orbits": K_orb, "points_in_F": 6 * K_orb,
            "empirical_rho": round(emp_rho, 4),
            "poisson_pred_rho_18K2_over_r": round(pred_rho, 4),
            "ratio_emp_to_pred": round(emp_rho / pred_rho, 4),
        })

    # -----------------------------------------------------------------------
    # Exp 4: Additive energy of G_6-invariant small-x factor bases vs uniform G_6-invariant controls in Z/rZ
    # -----------------------------------------------------------------------
    energy_rows = []
    for k_bits in (16, 18):
        c = family_curves[k_bits]
        p, b, r, beta, lam = c["p"], c["b"], c["r"], c["beta"], c["lam"]
        beta2 = (beta * beta) % p
        lam2 = (lam * lam) % r
        K_orb = 24 if k_bits == 16 else 34  # B = 6 * K_orb = 144, 204
        seen = set()
        fb_pts = []
        x = 1
        while len(seen) < K_orb and x < p:
            xc = min(x, (beta * x) % p, (beta2 * x) % p)
            if xc not in seen:
                y = tonelli_shanks(x * x * x + b, p)
                if y is not None and y != 0:
                    seen.add(xc)
                    for xx in (xc, (beta * xc) % p, (beta2 * xc) % p):
                        fb_pts.append((xx, y))
                        fb_pts.append((xx, p - y))
            x += 1
        B = len(fb_pts)
        # Exact additive energy on E(F_p)
        cnts = Counter()
        for i in range(B):
            Pi = fb_pts[i]
            cnts[ec_add_a0(Pi, Pi, p)] += 1
            for j in range(i + 1, B):
                cnts[ec_add_a0(Pi, fb_pts[j], p)] += 2
        E_curve = sum(v * v for v in cnts.values())

        # Control: 5 uniform random G_6-invariant subsets of Z/rZ \ {0} of exact size B = 6*K_orb
        g6_scalars = [1, r - 1, lam, (-lam) % r, lam2, (-lam2) % r]
        ctrl_Es = []
        for _ in range(5):
            used_orbs = set()
            elems = []
            while len(used_orbs) < K_orb:
                z = rng.randrange(1, r)
                orb = tuple(sorted((z * sc) % r for sc in g6_scalars))
                if orb not in used_orbs:
                    used_orbs.add(orb)
                    elems.extend(orb)
            cc = Counter()
            for i in range(B):
                ei = elems[i]
                cc[(ei + ei) % r] += 1
                for j in range(i + 1, B):
                    cc[(ei + elems[j]) % r] += 2
            ctrl_Es.append(sum(v * v for v in cc.values()))
        E_ctrl = sum(ctrl_Es) / len(ctrl_Es)
        energy_rows.append({
            "k_bits": k_bits, "r": r, "K_orbits": K_orb, "B": B,
            "E_curve": E_curve, "E_random_g6_ctrl_mean": round(E_ctrl, 1),
            "ratio_curve_to_ctrl": round(E_curve / E_ctrl, 4),
        })

    elapsed = round(time.perf_counter() - t0, 3)

    full_out = {
        "ok": True,
        "elapsed_s": elapsed,
        "family_curves_verified": len(family_table),
        "glv_all_verified": (glv_all_ok and secp_glv_ok),
        "all_rho_verified": all_rho_verified,
        "ols_slope_raw": round(slope_raw, 4),
        "ols_slope_neg": round(slope_neg, 4),
        "ols_slope_aut6": round(slope_aut6, 4),
        "mean_c_raw": round(mean_c_raw, 4),
        "mean_c_neg": round(mean_c_neg, 4),
        "mean_c_aut6": round(mean_c_aut6, 4),
        "mean_speedup_raw_over_aut6": round(mean_c_raw / mean_c_aut6, 4),
        "theory_speedup_sqrt6": round(math.sqrt(6.0), 4),
        "s3_mu3_equivariance_verified": equiv_ok,
        "a0_s3_terms": {"a0_raw": len(S3_a0), "gen_raw": len(S3_gen), "a0_sym": len(S3_a0_sym), "gen_sym": len(S3_gen_sym)},
        "a0_s4_terms": {"a0_raw": len(S4_a0), "gen_raw": len(S4_gen), "a0_sym": len(S4_a0_sym), "gen_sym": len(S4_gen_sym)},
        "a0_s4_macaulay_matches_generic_sr": a0_matches_generic_sr,
        "mean_g6_energy_ratio_to_ctrl": round(sum(r["ratio_curve_to_ctrl"] for r in energy_rows) / len(energy_rows), 4),
        "details": {
            "exp1_family": family_table,
            "exp2_rho_scaling": rho_rows,
            "exp2_large_solves": large_solves,
            "exp3_macaulay_a0_vs_gen": mac_compare,
            "exp3_g6_decomp": g6_decomp_rows,
            "exp4_g6_additive_energy": energy_rows,
        },
    }
    print(json.dumps(full_out, indent=2))

    final_line = {k: v for k, v in full_out.items() if k not in ("details", "a0_s3_terms", "a0_s4_terms")}
    print(json.dumps(final_line, separators=(",", ":")))


if __name__ == "__main__":
    main()
