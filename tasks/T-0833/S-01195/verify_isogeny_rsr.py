#!/usr/bin/env python3
"""Self-contained verifier for T-0833.

For ten ordinary prime-field isogeny classes, the script builds the
F_p-rational {2,3,5}-isogeny graph with exact Velu maps, independently
point-counts every vertex, transports ECDLP instances (E,P,Q) through
fresh walks of every length 1..30, and measures total-variation mixing
of the regular isogeny walk against the uniform law on the class.

The report and this script explicitly claim no o(sqrt(r)) algorithm.
"""
from __future__ import annotations

import json
import math
import random
import time
from typing import List, Optional, Tuple


# ---------------------------------------------------------------------------
# Basic number theory
# ---------------------------------------------------------------------------

def is_prime(n: int) -> bool:
    if n < 2:
        return False
    small = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
    for p in small:
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in small:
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


def sqrt_mod(n: int, p: int) -> Optional[int]:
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
    m, c, t, rv = s, pow(z, q, p), pow(n, q, p), pow(n, (q + 1) // 2, p)
    while t != 1:
        i, tmp = 1, (t * t) % p
        while tmp != 1:
            tmp = (tmp * tmp) % p
            i += 1
        bv = pow(c, 1 << (m - i - 1), p)
        m, c, t, rv = i, (bv * bv) % p, (t * bv * bv) % p, (rv * bv) % p
    return rv


# ---------------------------------------------------------------------------
# Elliptic curve arithmetic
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


def ec_neg(P, p: int):
    return None if P is None else (P[0], (-P[1]) % p)


def ec_mul(k: int, P, a: int, p: int):
    if k < 0:
        k = -k
        P = ec_neg(P, p)
    R = None
    A = P
    while k:
        if k & 1:
            R = ec_add(R, A, a, p)
        A = ec_add(A, A, a, p)
        k >>= 1
    return R


def j_invariant(a: int, b: int, p: int) -> int:
    a3 = pow(a, 3, p)
    num = (1728 * 4 * a3) % p
    den = (4 * a3 + 27 * pow(b, 2, p)) % p
    return (num * pow(den, -1, p)) % p


def random_point(a: int, b: int, p: int, rng: random.Random):
    for _ in range(200):
        x = rng.randrange(p)
        rhs = (pow(x, 3, p) + a * x + b) % p
        y = sqrt_mod(rhs, p)
        if y:
            return (x, y)
    raise RuntimeError("no random point found")


# ---------------------------------------------------------------------------
# F_p[x] arithmetic (ascending coefficient order, trimmed)
# ---------------------------------------------------------------------------

def ptrim(f: List[int]) -> List[int]:
    while f and f[-1] == 0:
        f.pop()
    return f


def padd(f: List[int], g: List[int], p: int) -> List[int]:
    n = max(len(f), len(g))
    out = [0] * n
    for i, c in enumerate(f):
        out[i] = (out[i] + c) % p
    for i, c in enumerate(g):
        out[i] = (out[i] + c) % p
    return ptrim(out)


def psub(f: List[int], g: List[int], p: int) -> List[int]:
    n = max(len(f), len(g))
    out = [0] * n
    for i, c in enumerate(f):
        out[i] = (out[i] + c) % p
    for i, c in enumerate(g):
        out[i] = (out[i] - c) % p
    return ptrim(out)


def pmul(f: List[int], g: List[int], p: int) -> List[int]:
    if not f or not g:
        return []
    out = [0] * (len(f) + len(g) - 1)
    for i, c in enumerate(f):
        if c:
            for j, d in enumerate(g):
                if d:
                    out[i + j] = (out[i + j] + c * d) % p
    return ptrim(out)


def pdivmod(f: List[int], g: List[int], p: int):
    f = ptrim(list(f))
    if not g:
        raise ZeroDivisionError
    if len(f) < len(g):
        return [], f
    inv_lc = pow(g[-1], -1, p)
    q = [0] * (len(f) - len(g) + 1)
    while len(f) >= len(g) and f:
        coef = (f[-1] * inv_lc) % p
        sh = len(f) - len(g)
        q[sh] = coef
        for i, c in enumerate(g):
            f[sh + i] = (f[sh + i] - coef * c) % p
        ptrim(f)
    return ptrim(q), f


def pmod(f: List[int], g: List[int], p: int) -> List[int]:
    return pdivmod(f, g, p)[1]


def pgcd(f: List[int], g: List[int], p: int) -> List[int]:
    f, g = ptrim(list(f)), ptrim(list(g))
    while g:
        f, g = g, pmod(f, g, p)
    if f:
        inv = pow(f[-1], -1, p)
        f = [(c * inv) % p for c in f]
    return f


def ppowmod(base: List[int], exp: int, mod: List[int], p: int) -> List[int]:
    res = [1]
    b = pmod(base, mod, p)
    while exp:
        if exp & 1:
            res = pmod(pmul(res, b, p), mod, p)
        b = pmod(pmul(b, b, p), mod, p)
        exp >>= 1
    return res


def pderiv(f: List[int], p: int) -> List[int]:
    return [(i * f[i]) % p for i in range(1, len(f))]


def peval(f: List[int], x: int, p: int) -> int:
    v = 0
    for c in reversed(f):
        v = (v * x + c) % p
    return v


def monic(f: List[int], p: int) -> List[int]:
    f = ptrim(list(f))
    if not f:
        return []
    inv = pow(f[-1], -1, p)
    return [(c * inv) % p for c in f]


def pinv_mod(f: List[int], mod: List[int], p: int) -> Optional[List[int]]:
    """Inverse of f modulo mod in F_p[x], or None if not invertible."""
    r0, r1 = monic(mod, p), ptrim(list(f))
    s0, s1 = [], [1]
    while r1:
        q, r = pdivmod(r0, r1, p)
        r0, r1 = r1, r
        s0, s1 = s1, psub(s0, pmul(q, s1, p), p)
    if len(r0) != 1:
        return None
    inv = pow(r0[0], -1, p)
    return [(c * inv) % p for c in s0]


def linear_roots(f: List[int], p: int) -> List[int]:
    """All distinct roots in F_p of f, using Cantor-Zassenhaus splitting."""
    f = monic(f, p)
    if len(f) <= 1:
        return []
    xp = ppowmod([0, 1], p, f, p)
    g = pgcd(f, psub(xp, [0, 1], p), p)
    if len(g) <= 1:
        return []
    roots: List[int] = []
    stack = [g]
    rng = random.Random(0xEC0D1)
    while stack:
        cur = stack.pop()
        deg = len(cur) - 1
        if deg == 1:
            roots.append((-cur[0] * pow(cur[1], -1, p)) % p)
            continue
        # split with a random shift of x
        for _ in range(100):
            c = rng.randrange(p)
            h = ppowmod([c, 1], (p - 1) // 2, cur, p)
            d = pgcd(cur, psub(h, [1], p), p)
            if 0 < len(d) - 1 < deg:
                q, _ = pdivmod(cur, d, p)
                stack.append(d)
                stack.append(q)
                break
        else:
            # Deterministic fallback; should not occur for squarefree f.
            raise RuntimeError("root splitting failed")
    return sorted(roots)


def irreducible_quadratics(f: List[int], p: int) -> List[List[int]]:
    """Monic irreducible quadratic factors of squarefree f over F_p."""
    f = monic(f, p)
    if len(f) <= 1:
        return []
    x = [0, 1]
    xp = ppowmod(x, p, f, p)
    xpp = ppowmod(xp, p, f, p)
    # Product of all factors of degree 1 or 2.
    g2 = pgcd(f, psub(xpp, x, p), p)
    if len(g2) <= 1:
        return []
    # Remove all linear factors.
    g1 = pgcd(g2, psub(xp, x, p), p)
    if len(g1) > 1:
        g2, _ = pdivmod(g2, g1, p)
        g2 = monic(g2, p)
    if len(g2) <= 1:
        return []

    out: List[List[int]] = []
    rng = random.Random(0x5EED)
    exponent = (p * p - 1) // 2
    stack = [g2]
    while stack:
        cur = stack.pop()
        deg = len(cur) - 1
        if deg == 0:
            continue
        if deg == 2:
            out.append(cur)
            continue
        for _ in range(100):
            cpoly = [rng.randrange(p) for _ in range(deg)]
            ptrim(cpoly)
            if not cpoly:
                continue
            h = ppowmod(cpoly, exponent, cur, p)
            d = pgcd(cur, psub(h, [1], p), p)
            if 0 < len(d) - 1 < deg:
                q, _ = pdivmod(cur, d, p)
                stack.append(monic(d, p))
                stack.append(monic(q, p))
                break
        else:
            raise RuntimeError("quadratic splitting failed")
    return out


# ---------------------------------------------------------------------------
# Division polynomials and isogenies
# ---------------------------------------------------------------------------

def division_poly_odd(l: int, a: int, b: int, p: int) -> List[int]:
    """psi_l for odd l in {3,5}, ascending coefficients."""
    f3 = [(-a * a) % p, (12 * b) % p, (6 * a) % p, 0, 3 % p]
    if l == 3:
        return f3
    if l != 5:
        raise ValueError("only l=3,5 supported here")
    # psi_4 = 4 y P4; psi_5 = 32 S^2 P4 - psi_3^3 with S=x^3+a x+b.
    S = [b % p, a % p, 0, 1]
    S2 = pmul(S, S, p)
    P4 = [
        (-8 * b * b - a * a * a) % p,
        (-4 * a * b) % p,
        (-5 * a * a) % p,
        (20 * b) % p,
        (5 * a) % p,
        0,
        1,
    ]
    term1 = pmul([32], pmul(S2, P4, p), p)
    term2 = pmul(f3, pmul(f3, f3, p), p)
    return psub(term1, term2, p)


def rational_kernels(a: int, b: int, p: int, l: int) -> List[List[int]]:
    """Monic kernel polynomials for F_p-rational cyclic l-isogenies."""
    if l == 2:
        f = [b % p, a % p, 0, 1]
        return [[(-r) % p, 1] for r in linear_roots(f, p)]
    if l == 3:
        psi = division_poly_odd(3, a, b, p)
        return [[(-r) % p, 1] for r in linear_roots(psi, p)]
    if l == 5:
        psi = division_poly_odd(5, a, b, p)
        roots = linear_roots(psi, p)
        kernels = []
        seen = set()
        # Frobenius acts as +/-1 on the subgroup: both x-values are rational.
        for r in roots:
            fr = (pow(r, 3, p) + a * r + b) % p
            if fr == 0:
                continue
            r2 = (((3 * r * r + a) ** 2 % p) * pow(4 * fr, -1, p) - 2 * r) % p
            if r2 == r:
                continue
            if peval(psi, r2, p) != 0:
                raise RuntimeError("x(2Q) is not a root of psi_5")
            key = tuple(sorted((r, r2)))
            if key in seen:
                continue
            seen.add(key)
            h = [(r * r2) % p, (-(r + r2)) % p, 1]
            kernels.append(h)
        # Frobenius may act as +/-2 on a rational 5-isogeny kernel. Then the
        # kernel polynomial is irreducible quadratic.  A generic irreducible
        # quadratic factor of psi_5 can instead mix roots from distinct
        # subgroups, so test that the two roots are x(P) and x(2P).
        for h in irreducible_quadratics(psi, p):
            # In F_p[x]/(h), check phi(r) = x(2P) equals the other root s.
            # Monic h = x^2 + B x + C has roots r+s = -B, rs = C.
            B, C = h[1], h[0]
            # r^2 = -B r - C mod h
            r2_poly = [(-C) % p, (-B) % p]
            three_r2_plus_a = padd([(3 * c) % p for c in r2_poly], [a % p], p)
            num = pmod(pmul(three_r2_plus_a, three_r2_plus_a, p), h, p)
            # f(r) = r^3 + a r + b mod h
            r3_poly = pmod(pmul(r2_poly, [0, 1], p), h, p)
            f_r = padd(padd(r3_poly, [(a * c) % p for c in [0, 1]], p), [b % p], p)
            den = pmod([(4 * c) % p for c in f_r], h, p)
            if not den:
                continue
            inv_den = pinv_mod(den, h, p)
            if inv_den is None:
                continue
            phi = pmod(pmul(num, inv_den, p), h, p)
            phi = psub(phi, [2 * c for c in [0, 1]], p)
            # Other root s = -B - r.
            s_poly = [(-B) % p, (-1) % p]
            if psub(phi, s_poly, p) == []:
                kernels.append(h)
        # Deduplicate identical monic quadratics.
        uniq = []
        seen2 = set()
        for h in kernels:
            key = tuple(h)
            if key not in seen2:
                seen2.add(key)
                uniq.append(h)
        return uniq
    raise ValueError("l must be 2, 3, or 5")


def odd_isogeny_data(a: int, b: int, p: int, l: int, h: List[int]):
    """Kohel-Velu data for an odd-degree isogeny with monic kernel h."""
    d = len(h) - 1
    if 2 * d + 1 != l:
        raise ValueError("kernel polynomial degree does not match l")
    e1 = (-h[d - 1]) % p
    e2 = h[d - 2] % p if d >= 2 else 0
    e3 = (-h[d - 3]) % p if d >= 3 else 0
    p1 = e1
    p2 = (e1 * e1 - 2 * e2) % p
    p3 = (e1 * p2 - e2 * p1 + 3 * e3) % p
    v = (6 * p2 + 2 * d * a) % p
    w = (10 * p3 + 6 * a * p1 + 4 * d * b) % p
    ap = (a - 5 * v) % p
    bp = (b - 7 * w) % p
    hp = pderiv(h, p)
    hpp = pderiv(hp, p)
    hppp = pderiv(hpp, p)
    return {
        "l": l,
        "a": a,
        "b": b,
        "p": p,
        "h": h,
        "hp": hp,
        "hpp": hpp,
        "hppp": hppp,
        "p1": p1,
        "ap": ap,
        "bp": bp,
        "kernel": h,
    }


def odd_isogeny_eval(data, P):
    if P is None:
        return None
    p = data["p"]
    l = data["l"]
    a, b = data["a"], data["b"]
    h, hp, hpp, hppp = data["h"], data["hp"], data["hpp"], data["hppp"]
    p1 = data["p1"]
    x, y = P
    hv = peval(h, x, p)
    if hv == 0:
        return None
    hpv = peval(hp, x, p)
    hppv = peval(hpp, x, p)
    hpppv = peval(hppp, x, p) if hppp else 0
    invh = pow(hv, -1, p)
    invh2 = (invh * invh) % p
    invh3 = (invh2 * invh) % p
    fx = (pow(x, 3, p) + a * x + b) % p
    fpx = (3 * x * x + a) % p
    num2 = (hpv * hpv - hppv * hv) % p
    xim = (l * x - 2 * p1 - 2 * fpx * hpv * invh + 4 * fx * num2 * invh2) % p
    num3 = (-hpppv * hv * hv + 3 * hppv * hpv * hv - 2 * hpv * hpv * hpv) % p
    dxim = (l - 12 * x * hpv * invh + 6 * fpx * num2 * invh2 + 4 * fx * num3 * invh3) % p
    return (xim, (y * dxim) % p)


def two_isogeny_data(a: int, b: int, p: int, r: int):
    """Degree-2 Velu isogeny with kernel point (r, 0)."""
    t = (3 * r * r + a) % p
    w = (5 * pow(r, 3, p) + 3 * a * r + 2 * b) % p
    ap = (a - 5 * t) % p
    bp = (b - 7 * w) % p
    return {
        "l": 2,
        "a": a,
        "b": b,
        "p": p,
        "r": r,
        "t": t,
        "ap": ap,
        "bp": bp,
        "kernel": [(-r) % p, 1],
    }


def two_isogeny_eval(data, P):
    if P is None:
        return None
    p = data["p"]
    x, y = P
    r = data["r"]
    t = data["t"]
    den = (x - r) % p
    if den == 0:
        return None
    inv = pow(den, -1, p)
    xim = (x + t * inv) % p
    dxim = (1 - t * inv * inv) % p
    return (xim, (y * dxim) % p)


def isogeny_list(a: int, b: int, p: int, l: int):
    out = []
    for h in rational_kernels(a, b, p, l):
        if l == 2:
            data = two_isogeny_data(a, b, p, (-h[0]) % p)
        else:
            data = odd_isogeny_data(a, b, p, l, h)
        if (4 * pow(data["ap"], 3, p) + 27 * pow(data["bp"], 2, p)) % p == 0:
            raise RuntimeError("singular isogenous curve")
        out.append(data)
    return out


# ---------------------------------------------------------------------------
# Point counting, traces, class numbers, and isogeny graph construction
# ---------------------------------------------------------------------------

def factorize(n: int):
    out = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            out[d] = out.get(d, 0) + 1
            n //= d
        d += 1 if d == 2 else 2
    if n > 1:
        out[n] = out.get(n, 0) + 1
    return out


def verify_group_order(N: int, a: int, b: int, p: int, rng: random.Random, samples: int = 4) -> bool:
    if N <= 0:
        return False
    if abs(N - (p + 1)) > 2 * math.isqrt(p) + 2:
        return False
    for _ in range(samples):
        R = random_point(a, b, p, rng)
        if ec_mul(N, R, a, p) is not None:
            return False
    return True


def curve_trace(a: int, b: int, p: int, rng: random.Random) -> int:
    """Find the Frobenius trace by solving [p+1]P = [t]P in Hasse's interval."""
    B = 2 * math.isqrt(p) + 2
    for _ in range(40):
        P = random_point(a, b, p, rng)
        Q = ec_mul(p + 1, P, a, p)
        S = ec_add(Q, ec_mul(B, P, a, p), a, p)
        for k in range(2 * B + 1):
            if S is None:
                t = k - B
                if abs(t) <= 2 * math.isqrt(p) + 1:
                    N = p + 1 - t
                    if verify_group_order(N, a, b, p, rng):
                        return t
            S = ec_add(S, ec_neg(P, p), a, p)
    raise RuntimeError("could not determine trace")


def is_squarefree(n: int) -> bool:
    n = abs(n)
    d = 2
    while d * d <= n:
        if n % (d * d) == 0:
            return False
        d += 1
    return True


def is_fundamental_discriminant(D: int) -> bool:
    if D >= 0:
        return False
    if D % 4 == 1:
        return is_squarefree(D)
    if D % 4 == 0:
        m = D // 4
        return m % 4 in (2, 3) and is_squarefree(m)
    return False


def fundamental_part(D: int):
    """Return (fundamental_discriminant, conductor) with D = D_K f^2."""
    A = abs(D)
    for f in range(1, math.isqrt(A) + 1):
        if A % (f * f) == 0:
            dk = D // (f * f)
            if is_fundamental_discriminant(dk):
                return dk, f
    raise ValueError("no fundamental part")


def class_number(D: int) -> int:
    """Class number of an imaginary quadratic order of discriminant D."""
    # For our use D is fundamental, but the reduced-form count also works for
    # non-fundamental primitive forms.  Restrict to fundamental for safety.
    if not is_fundamental_discriminant(D):
        raise ValueError("class_number expects a fundamental discriminant")
    A = math.isqrt(abs(D) // 3)
    count = 0
    for a in range(1, A + 1):
        for b in range(-a, a + 1):
            if (b * b - D) % (4 * a):
                continue
            c = (b * b - D) // (4 * a)
            if c < a:
                continue
            if (abs(b) == a or a == c) and b < 0:
                continue
            count += 1
    return count


def build_component(a0: int, b0: int, p: int, max_vertices: int = 400):
    """Build the F_p-rational {2,3,5}-isogeny component of j(E)."""
    models = {}
    queue = []
    edges = {}
    j0 = j_invariant(a0, b0, p)
    models[j0] = (a0, b0)
    queue.append(j0)
    head = 0
    while head < len(queue):
        j = queue[head]
        head += 1
        a, b = models[j]
        out = []
        for l in (2, 3, 5):
            for data in isogeny_list(a, b, p, l):
                ap, bp = data["ap"], data["bp"]
                j2 = j_invariant(ap, bp, p)
                out.append((j2, l))
                if j2 not in models:
                    if len(models) >= max_vertices:
                        return None, None, None
                    models[j2] = (ap, bp)
                    queue.append(j2)
        edges[j] = out
    return models, edges, j0


def adjacency_and_degs(edges):
    adj = {}
    for j, out in edges.items():
        counts = {}
        for j2, _l in out:
            counts[j2] = counts.get(j2, 0) + 1
        adj[j] = counts
    deg = {j: sum(counts.values()) for j, counts in adj.items()}
    return adj, deg


def verify_symmetry(adj, deg, n_vertices):
    for j, counts in adj.items():
        for j2, m in counts.items():
            if j2 == j:
                continue
            m2 = adj.get(j2, {}).get(j, 0)
            if m != m2:
                raise RuntimeError(f"non-symmetric isogeny multiplicity {j} {j2}: {m} {m2}")
    return True


def verify_vertex_orders(models, p: int, expected_N: int, seed: int = 123):
    """Independently compute #E for every vertex and compare it with expected_N."""
    checked = 0
    for j, (a, b) in models.items():
        rng = random.Random(seed + (j % 1000003))
        t = curve_trace(a, b, p, rng)
        N = p + 1 - t
        if N != expected_N:
            raise RuntimeError(f"order mismatch at j={j}: got {N}, expected {expected_N}")
        checked += 1
    return checked


def small_cofactor_order(N: int, max_cofactor: int = 12):
    fac = factorize(N)
    if not fac:
        return None
    r = max(fac)
    if not is_prime(r):
        return None
    h = N // r
    if h > max_cofactor:
        return None
    return h, r


# ---------------------------------------------------------------------------
# Mixing distributions
# ---------------------------------------------------------------------------

def metropolis_transition(adj, deg):
    """Transition matrix of the uniform-stationary Metropolis isogeny walk."""
    n = len(adj)
    vertices = sorted(adj)
    idx = {j: i for i, j in enumerate(vertices)}
    P = [[0.0] * n for _ in range(n)]
    for x in vertices:
        ix = idx[x]
        dx = deg[x]
        row = P[ix]
        for y, m in adj[x].items():
            iy = idx[y]
            if y == x:
                row[ix] += m / dx
                continue
            row[iy] += m * min(1.0 / dx, 1.0 / deg[y])
        row[ix] = 1.0 - sum(row[k] for k in range(n) if k != ix)
    return vertices, P


def tv_to_uniform(dist):
    n = len(dist)
    return 0.5 * sum(abs(v - 1.0 / n) for v in dist)


def exact_tv_by_step(P, start_index, lengths):
    n = len(P)
    p0 = [0.0] * n
    p0[start_index] = 1.0
    ans = {}
    cur = p0
    for t in range(1, max(lengths) + 1):
        nxt = [0.0] * n
        for i, pi in enumerate(cur):
            if pi:
                row = P[i]
                for j, v in enumerate(row):
                    if v:
                        nxt[j] += pi * v
        cur = nxt
        if t in lengths:
            ans[t] = tv_to_uniform(cur)
    return ans


def empirical_tv_by_step(adj, deg, start, lengths, trials, seed):
    vertices = sorted(adj)
    idx = {j: i for i, j in enumerate(vertices)}
    n = len(vertices)
    start_i = idx[start]
    max_len = max(lengths)
    counts = {l: [0] * n for l in lengths}
    rng = random.Random(seed)
    # Precompute proposal/accept behavior directly from adjacency.
    for _ in range(trials):
        x = vertices[start_i]
        for t in range(1, max_len + 1):
            # proposal: choose one outgoing isogeny uniformly from all l=2,3,5
            out = []
            for y, m in adj[x].items():
                out.extend([y] * m)
            y = out[rng.randrange(len(out))]
            if y != x:
                if rng.random() * deg[y] < deg[x]:
                    x = y
            # if y == x, the proposal is accepted; state remains x
            if t in counts:
                counts[t][idx[x]] += 1
    return {l: 0.5 * sum(abs(counts[l][i] / trials - 1.0 / n) for i in range(n)) for l in lengths}


SEEDS = [
    {"p": 11057, "a": 2138, "b": 8802, "t": 192, "D": -7364, "hD": 40, "h": 6, "r": 1811, "N": 10866, "deg": 5, "l2": 1, "j": 7965},
    {"p": 23741, "a": 18299, "b": 19519, "t": 300, "D": -4964, "hD": 32, "h": 6, "r": 3907, "N": 23442, "deg": 5, "l2": 1, "j": 17269},
    {"p": 8747, "a": 5881, "b": 6898, "t": 177, "D": -3659, "hD": 29, "h": 3, "r": 2857, "N": 8571, "deg": 4, "l2": 0, "j": 8464},
    {"p": 12203, "a": 3566, "b": 4667, "t": -174, "D": -18536, "hD": 72, "h": 6, "r": 2063, "N": 12378, "deg": 5, "l2": 1, "j": 6990},
    {"p": 13721, "a": 4459, "b": 11564, "t": -195, "D": -16859, "hD": 58, "h": 3, "r": 4639, "N": 13917, "deg": 4, "l2": 0, "j": 2937},
    {"p": 19763, "a": 16123, "b": 14901, "t": 201, "D": -38651, "hD": 59, "h": 3, "r": 6521, "N": 19563, "deg": 4, "l2": 0, "j": 16357},
    {"p": 12227, "a": 3915, "b": 4770, "t": 162, "D": -22664, "hD": 80, "h": 6, "r": 2011, "N": 12066, "deg": 5, "l2": 1, "j": 10686},
    {"p": 11813, "a": 11426, "b": 52, "t": 21, "D": -46811, "hD": 73, "h": 3, "r": 3931, "N": 11793, "deg": 4, "l2": 0, "j": 19},
    {"p": 11987, "a": 4515, "b": 4161, "t": 147, "D": -26339, "hD": 63, "h": 3, "r": 3947, "N": 11841, "deg": 4, "l2": 0, "j": 9475},
    {"p": 56393, "a": 40989, "b": 42146, "t": -459, "D": -14891, "hD": 51, "h": 9, "r": 6317, "N": 56853, "deg": 4, "l2": 0, "j": 8278},
]


def natural_transition(adj, deg):
    vertices = sorted(adj)
    idx = {j: i for i, j in enumerate(vertices)}
    n = len(vertices)
    P = [[0.0] * n for _ in range(n)]
    for x in vertices:
        ix = idx[x]
        dx = deg[x]
        for y, m in adj[x].items():
            P[ix][idx[y]] += m / dx
    return vertices, P


def empirical_tv_regular(adj, deg, start, lengths, trials, seed):
    vertices = sorted(adj)
    idx = {j: i for i, j in enumerate(vertices)}
    n = len(vertices)
    out = []
    for j in vertices:
        lst = []
        for y, m in adj[j].items():
            lst.extend([idx[y]] * m)
        out.append(lst)
    d = deg[start]
    assert all(len(row) == d for row in out)
    rng = random.Random(seed)
    counts = {l: [0] * n for l in lengths}
    start_i = idx[start]
    max_len = max(lengths)
    for _ in range(trials):
        x = start_i
        for t in range(1, max_len + 1):
            x = out[x][rng.randrange(d)]
            if t in counts:
                counts[t][x] += 1
    return {l: 0.5 * sum(abs(counts[l][i] / trials - 1.0 / n) for i in range(n)) for l in lengths}


def run_transport(s, models, deg, order_by_j, rng):
    p, a, b = s["p"], s["a"], s["b"]
    N, h, r = s["N"], s["h"], s["r"]
    # Verify the starting group order and find a point of order r.
    for _ in range(100):
        R = random_point(a, b, p, rng)
        P = ec_mul(h, R, a, p)
        if P is not None and ec_mul(r, P, a, p) is None:
            break
    else:
        raise RuntimeError("could not find an order-r point")
    n = rng.randrange(1, r)
    Q = ec_mul(n, P, a, p)
    assert Q is not None

    # The per-l degree of every vertex in these classes is constant.
    l_choices = []
    if s["l2"]:
        l_choices.append(2)
    l_choices.extend([3, 3, 5, 5])
    assert len(l_choices) == s["deg"]

    total_steps = 0
    total_walks = 0
    for length in range(1, 31):
        a_cur, b_cur = a, b
        P_cur, Q_cur = P, Q
        total_walks += 1
        for _step in range(length):
            l = l_choices[rng.randrange(len(l_choices))]
            isos = isogeny_list(a_cur, b_cur, p, l)
            data = isos[rng.randrange(len(isos))]
            P_next = odd_isogeny_eval(data, P_cur) if l != 2 else two_isogeny_eval(data, P_cur)
            Q_next = odd_isogeny_eval(data, Q_cur) if l != 2 else two_isogeny_eval(data, Q_cur)
            if P_next is None or Q_next is None:
                raise RuntimeError("point fell into the kernel")
            a_cur, b_cur = data["ap"], data["bp"]
            P_cur, Q_cur = P_next, Q_next
            total_steps += 1
            if ec_mul(n, P_cur, a_cur, p) != Q_cur:
                raise RuntimeError("transported discrete log failed")
            if ec_mul(r, P_cur, a_cur, p) is not None:
                raise RuntimeError("transported subgroup order changed")
            j_cur = j_invariant(a_cur, b_cur, p)
            if j_cur not in order_by_j or order_by_j[j_cur] != N:
                raise RuntimeError("point count changed along the walk")
            # Independent group-order sanity check at the current curve.
            R_chk = random_point(a_cur, b_cur, p, rng)
            if ec_mul(N, R_chk, a_cur, p) is not None:
                raise RuntimeError("N does not kill a random point")
    return {"walks": total_walks, "steps": total_steps, "r": r, "h": h, "n": n}


def graph_is_bipartite(adj, start):
    color = {start: 0}
    queue = [start]
    head = 0
    ok = True
    while head < len(queue):
        x = queue[head]
        head += 1
        for y in adj[x]:
            if y not in color:
                color[y] = 1 - color[x]
                queue.append(y)
            elif color[y] == color[x]:
                ok = False
    return ok, len(color)


def verify_seed_isogeny_maps(s, rng):
    """Check exact Velu homomorphism and kernel identities on all seed maps."""
    p, a, b = s["p"], s["a"], s["b"]
    checks = 0
    wanted = (2,) if s["l2"] else ()
    for l in wanted + (3, 5):
        isos = isogeny_list(a, b, p, l)
        expected = s["l2"] if l == 2 else 2
        assert len(isos) == expected
        for data in isos:
            if l == 2:
                r0 = data["r"]
                assert (pow(r0, 3, p) + a * r0 + b) % p == 0
            else:
                psi = division_poly_odd(l, a, b, p)
                assert pmod(psi, data["h"], p) == []
            for _ in range(3):
                P = random_point(a, b, p, rng)
                Q = random_point(a, b, p, rng)
                Pplus = ec_add(P, Q, a, p)
                if l == 2:
                    ip = two_isogeny_eval(data, P)
                    iq = two_isogeny_eval(data, Q)
                    ipq = two_isogeny_eval(data, Pplus)
                else:
                    ip = odd_isogeny_eval(data, P)
                    iq = odd_isogeny_eval(data, Q)
                    ipq = odd_isogeny_eval(data, Pplus)
                if ip is None or iq is None or ipq is None:
                    continue
                for R in (ip, iq, ipq):
                    assert (R[1] * R[1] - (pow(R[0], 3, p) + data["ap"] * R[0] + data["bp"])) % p == 0
                assert ec_add(ip, iq, data["ap"], p) == ipq
                checks += 1
    return checks


def main():
    t_start = time.time()
    out_classes = []
    total_vertices = 0
    total_transport_steps = 0
    total_transport_walks = 0
    total_map_checks = 0
    for ci, s in enumerate(SEEDS, 1):
        p, a, b = s["p"], s["a"], s["b"]
        t, D, hD, N = s["t"], s["D"], s["hD"], s["N"]
        assert is_prime(p)
        assert is_fundamental_discriminant(D)
        assert t * t - 4 * p == D
        assert p + 1 - t == N
        assert class_number(D) == hD
        assert j_invariant(a, b, p) == s["j"]
        h, r = small_cofactor_order(N, max_cofactor=12)
        assert (h, r) == (s["h"], s["r"]) and r > 5
        models, edges, j0 = build_component(a, b, p, max_vertices=hD + 2)
        if models is None or len(models) != hD:
            raise RuntimeError("class component is incomplete")
        adj, deg = adjacency_and_degs(edges)
        verify_symmetry(adj, deg, len(models))
        if any(d != s["deg"] for d in deg.values()):
            raise RuntimeError("selected class is not regular")
        bip, reached = graph_is_bipartite(adj, j0)
        assert reached == len(models) and not bip
        # Check each l contributes the expected constant number of edges.
        per_l = {2: set(), 3: set(), 5: set()}
        for j, out in edges.items():
            c = {2: 0, 3: 0, 5: 0}
            for j2, l in out:
                c[l] += 1
            for l in per_l:
                per_l[l].add(c[l])
        assert per_l[2] == {s["l2"]} and per_l[3] == {2} and per_l[5] == {2}
        map_checks = verify_seed_isogeny_maps(s, random.Random(5000 * ci))
        total_map_checks += map_checks
        # Independently count points on every vertex of the class.
        n_checked = verify_vertex_orders(models, p, N, seed=1000 * ci)
        order_by_j = {j: N for j in models}  # all verified equal to N
        # Mixing transition matrix and exact TV.
        vertices, P = natural_transition(adj, deg)
        # Verify the uniform stationary law (regular plus symmetric graph).
        n = len(vertices)
        for col in range(n):
            assert abs(sum(P[row][col] for row in range(n)) - 1.0) < 1e-9
        start_i = vertices.index(j0)
        lengths = set(range(1, 31))
        exact_tv = exact_tv_by_step(P, start_i, lengths)
        exact_mix = exact_tv_by_step(P, start_i, set(range(1, 201)))
        t01 = next((t for t in range(1, 201) if exact_mix[t] <= 0.1), None)
        t005 = next((t for t in range(1, 201) if exact_mix[t] <= 0.05), None)
        # Empirical TV at 1..30 from independent walkers.
        trials = 20000
        emp_tv = empirical_tv_regular(adj, deg, j0, set(lengths), trials, 9000 * ci)
        # Transport verification on fresh walks of every length 1..30.
        rng_transport = random.Random(7000 * ci)
        transport = run_transport(s, models, deg, order_by_j, rng_transport)
        total_vertices += n_checked
        total_transport_steps += transport["steps"]
        total_transport_walks += transport["walks"]
        rec = {
            "index": ci, "p": p, "a": a, "b": b, "p_bits": p.bit_length(),
            "t": t, "D": D, "N": N, "h": h, "r": r, "r_bits": r.bit_length(),
            "class_size": hD, "degree": s["deg"], "per_l": {"2": s["l2"], "3": 2, "5": 2},
            "non_bipartite": True, "seed_isogeny_map_checks": map_checks,
            "point_counted_vertices": n_checked,
            "exact_tv": {str(t): exact_tv[t] for t in range(1, 31)},
            "empirical_tv": {str(t): emp_tv[t] for t in range(1, 31)},
            "exact_t_0_1": t01, "exact_t_0_05": t005,
            "empirical_trials": trials,
            "transport_walks": transport["walks"],
            "transport_steps": transport["steps"],
        }
        out_classes.append(rec)
        print(
            f"class {ci:2d}: p={p} r={r} size={hD} deg={s['deg']} "
            f"TV_exact(30)={exact_tv[30]:.4f} TV_emp(30)={emp_tv[30]:.4f} "
            f"t0.1={t01} t0.05={t005} walks={transport['walks']} steps={transport['steps']}",
            flush=True,
        )
    summary = {
        "ok": True,
        "classes": len(out_classes),
        "total_points_counted": total_vertices,
        "total_transport_walks": total_transport_walks,
        "total_transport_steps": total_transport_steps,
        "total_seed_isogeny_map_checks": total_map_checks,
        "elapsed_s": round(time.time() - t_start, 3),
        "records": out_classes,
    }
    print("ECDLP_RESULT_JSON: " + json.dumps(summary, separators=(",", ":")))


if __name__ == "__main__":
    main()
