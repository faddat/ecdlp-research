#!/usr/bin/env python3
"""
Pure-Python 3 stdlib verifier for T-1170:
(1) Exhaustive F_p-isomorphism-class discriminant census (p in {101, 251, 503, 1009})
    and certified random prime-order curve census (12-20 bits), computing exact
    4p - t^2 = c^2 |D_K|, conductor c, and minimal non-scalar degree ceil(|D_K|/4).
(2) Explicit certified D = -7 (h = 4) and D = -8 (h = 2) degree-2 GLV curves (12-24 bits)
    with 100% verified rational endomorphism maps phi(P) = [lambda]P, exact k = ord_r(lambda),
    verified r | N(phi^k - 1), and 2D GLV scalar-multiplication speedup.
(3) Real-EC calibration comparing G_2 Pollard rho, phi-augmented GLV rho, G_2 BSGS, and
    2D GLV-BSGS across 16, 20, 24-bit D = -7, D = -8, and matched generic |D_K| = Theta(p) curves.
"""
import json
import math
import random
import statistics
import time


# ---------------------------------------------------------------------------
# Basic Number Theory Utilities
# ---------------------------------------------------------------------------

def is_prime(n):
    if n < 2:
        return False
    small = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
    for p in small:
        if n == p:
            return True
        if n % p == 0:
            return False
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17):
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


def prime_factors(n):
    facs = []
    d = 2
    while d * d <= n:
        if n % d == 0:
            e = 0
            while n % d == 0:
                n //= d
                e += 1
            facs.append((d, e))
        d += 1 if d == 2 else 2
    if n > 1:
        facs.append((n, 1))
    return facs


def fund_disc_and_conductor(n):
    """Given positive integer n = 4p - t^2 > 0, return (abs_D_K, c) such that
    -abs_D_K is a fundamental negative discriminant and n = c^2 * abs_D_K."""
    facs = prime_factors(n)
    m = 1
    s = 1
    for q, e in facs:
        s *= q ** (e // 2)
        if e % 2 == 1:
            m *= q
    # -m === 1 (mod 4) <=> m === 3 (mod 4)
    if m % 4 == 3:
        return m, s
    else:
        assert s % 2 == 0
        return 4 * m, s // 2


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
    while pow(z, (p - 1) // 2, p) != p - 1:
        z += 1
    m, c, t, r = s, pow(z, q, p), pow(a, q, p), pow(a, (q + 1) // 2, p)
    while t != 1:
        i, tmp = 1, (t * t) % p
        while tmp != 1:
            tmp = (tmp * tmp) % p
            i += 1
        b = pow(c, 1 << (m - i - 1), p)
        m = i
        c = (b * b) % p
        t = (t * c) % p
        r = (r * b) % p
    return r


def mult_order(lam, r):
    lam %= r
    if lam == 0:
        return 0
    order = r - 1
    for p, _ in prime_factors(order):
        while order % p == 0 and pow(lam, order // p, r) == 1:
            order //= p
    return order


# ---------------------------------------------------------------------------
# Elliptic Curve Arithmetic: y^2 = x^3 + a2*x^2 + a4*x + a6 over F_p
# ---------------------------------------------------------------------------

class OpCounter:
    __slots__ = ("muls", "sqrs", "invs", "phi_evals", "ec_steps")

    def __init__(self):
        self.muls = 0
        self.sqrs = 0
        self.invs = 0
        self.phi_evals = 0
        self.ec_steps = 0

    def weighted_muls(self, inv_weight=20, sqr_weight=0.8):
        return self.muls + sqr_weight * self.sqrs + inv_weight * self.invs


class EllipticCurve:
    def __init__(self, p, a2, a4, a6):
        self.p = p
        self.a2 = a2 % p
        self.a4 = a4 % p
        self.a6 = a6 % p

    def is_on_curve(self, P):
        if P is None:
            return True
        x, y = P
        p = self.p
        return (y * y - (((x + self.a2) * x + self.a4) * x + self.a6)) % p == 0

    def neg(self, P):
        if P is None:
            return None
        return (P[0], (-P[1]) % self.p)

    def add(self, P, Q, cnt=None):
        if P is None:
            return Q
        if Q is None:
            return P
        p = self.p
        x1, y1 = P
        x2, y2 = Q
        if cnt is not None:
            cnt.ec_steps += 1
        if x1 == x2:
            if (y1 + y2) % p == 0:
                return None
            # Doubling: 1I + 2S + 2M (with a2=0: 3x^2+a4, or +2*a2*x)
            inv2y = pow((2 * y1) % p, -1, p)
            x1sq = (x1 * x1) % p
            num = (3 * x1sq + 2 * self.a2 * x1 + self.a4) % p
            lam = (num * inv2y) % p
            x3 = (lam * lam - self.a2 - 2 * x1) % p
            y3 = (lam * (x1 - x3) - y1) % p
            if cnt is not None:
                cnt.invs += 1
                cnt.sqrs += 2
                cnt.muls += 2 + (1 if self.a2 != 0 else 0)
            return (x3, y3)
        else:
            invdx = pow((x2 - x1) % p, -1, p)
            lam = ((y2 - y1) * invdx) % p
            x3 = (lam * lam - self.a2 - x1 - x2) % p
            y3 = (lam * (x1 - x3) - y1) % p
            if cnt is not None:
                cnt.invs += 1
                cnt.sqrs += 1
                cnt.muls += 2
            return (x3, y3)

    def mul(self, n, P, cnt=None):
        if n == 0 or P is None:
            return None
        if n < 0:
            P = self.neg(P)
            n = -n
        R = None
        Q = P
        while n > 0:
            if n & 1:
                R = self.add(R, Q, cnt)
            n >>= 1
            if n > 0:
                Q = self.add(Q, Q, cnt)
        return R

    def random_point(self, rng):
        p = self.p
        while True:
            x = rng.randrange(0, p)
            rhs = (((x + self.a2) * x + self.a4) * x + self.a6) % p
            y = sqrt_mod(rhs, p)
            if y is not None and y != 0:
                return (x, y)

    def count_points_bsgs(self, rng):
        """Exact point counting in Hasse interval via BSGS + twist cross-check."""
        p = self.p
        bound = int(2 * math.isqrt(p)) + 2
        lo = p + 1 - bound
        hi = p + 1 + bound
        # Find non-residue for twist
        nr = 2
        while pow(nr, (p - 1) // 2, p) != p - 1:
            nr += 1
        # Short Weierstrass only (a2 == 0)
        assert self.a2 == 0
        Et = EllipticCurve(p, 0, (self.a4 * nr * nr) % p, (self.a6 * nr * nr * nr) % p)

        # Gather candidates for N = #E(F_p) using BSGS on random points of E and Et
        m = math.isqrt(2 * bound) + 2
        # Candidate intersection across points
        candidates = None
        for idx in range(12):
            use_twist = (idx % 2 == 1)
            C = Et if use_twist else self
            P = C.random_point(rng)
            # Baby steps j*P for j=0..m-1, store x -> j (use signed y to avoid sign ambiguity)
            baby = {}
            Q = None
            for j in range(m):
                if Q is None:
                    baby[None] = j
                else:
                    if Q[0] not in baby:
                        baby[Q[0]] = (j, Q[1])
                Q = C.add(Q, P)
            step = C.mul(m, P)
            base = C.mul(p + 1, P)
            # Giant steps k in [-ceil(bound/m)-1, ceil(bound/m)+1]
            kmax = (bound // m) + 2
            cur_pos = base
            cur_neg = base
            found_orders = set()
            for k in range(kmax + 1):
                for sign_k, R in ((1, cur_pos), (-1, cur_neg)):
                    if k == 0 and sign_k == -1:
                        continue
                    if R is None:
                        cand = p + 1 + sign_k * k * m
                        if lo <= cand <= hi:
                            found_orders.add(cand)
                    elif R[0] in baby:
                        j, yj = baby[R[0]]
                        if R[1] == yj:
                            cand = p + 1 + sign_k * k * m - j
                        else:
                            cand = p + 1 + sign_k * k * m + j
                        if lo <= cand <= hi:
                            found_orders.add(cand)
                cur_pos = C.add(cur_pos, step)
                cur_neg = C.add(cur_neg, C.neg(step))

            if use_twist:
                mapped = {2 * (p + 1) - c for c in found_orders if lo <= 2 * (p + 1) - c <= hi}
            else:
                mapped = found_orders
            if candidates is None:
                candidates = mapped
            else:
                candidates &= mapped
            if len(candidates) == 1:
                return next(iter(candidates))
        # Disambiguate remaining multiples by checking point orders directly
        if candidates:
            for c in sorted(candidates):
                ok = True
                for _ in range(5):
                    if self.mul(c, self.random_point(rng)) is not None:
                        ok = False
                        break
                if ok:
                    return c
        raise RuntimeError("Point counting failed to converge")


# ---------------------------------------------------------------------------
# Part 1: Exhaustive F_p-Isomorphism-Class Discriminant Census
# ---------------------------------------------------------------------------

def exhaustive_isom_class_census(primes):
    records = []
    for p in primes:
        # Precompute Legendre symbol table leg[v] in {-1, 0, 1}
        leg = [-1] * p
        leg[0] = 0
        for x in range(1, (p + 1) // 2):
            leg[(x * x) % p] = 1

        # Find a generator g of F_p^*
        facs = [q for q, _ in prime_factors(p - 1)]
        g = 2
        while any(pow(g, (p - 1) // q, p) == 1 for q in facs):
            g += 1
        nr = g  # quadratic non-residue

        def count_trace(a, b):
            s = 0
            for x in range(p):
                s += leg[(x * x * x + a * x + b) % p]
            return -s  # #E = p + 1 - t => t = -sum leg

        traces = []
        # 1. j = 0 (a = 0): gcd(6, p-1) twists
        n_j0 = math.gcd(6, p - 1)
        for k in range(n_j0):
            traces.append(count_trace(0, pow(g, k, p)))
        # 2. j = 1728 (b = 0): gcd(4, p-1) twists
        n_j1728 = math.gcd(4, p - 1)
        for k in range(n_j1728):
            traces.append(count_trace(pow(g, k, p), 0))
        # 3. Every other j in F_p \ {0, 1728}: 2 twists (t and -t)
        j0 = 0
        j1728 = 1728 % p
        for j in range(p):
            if j == j0 or j == j1728:
                continue
            # c = j / (1728 - j), y^2 = x^3 - 3c x + 2c -> wait: a = 3*j*(1728-j), b = 2*j*(1728-j)^2
            # Check j(E) = 1728 * 4 a^3 / (4 a^3 + 27 b^2):
            # a = -3*j*(j - 1728), b = 2*j*(j - 1728)^2?
            # 4 a^3 = -108 j^3 (j-1728)^3, 27 b^2 = 108 j^2 (j-1728)^4
            # 4 a^3 + 27 b^2 = 108 j^2 (j-1728)^3 * (-j + j - 1728) = -108 * 1728 * j^2 (j-1728)^3
            # => 1728 * 4 a^3 / (4 a^3 + 27 b^2) = j! Exact!
            d = (j - 1728) % p
            a = (-3 * j * d) % p
            b = (2 * j * d * d) % p
            t = count_trace(a, b)
            traces.append(t)
            traces.append(-t)

        expected_classes = 2 * (p - 2) + n_j0 + n_j1728
        assert len(traces) == expected_classes

        # Track BOTH fundamental discriminant |D_K| AND full Frobenius discriminant 4p - t^2
        # (noting that for non-maximal curves on an isogeny volcano of conductor f | c,
        # |Delta_O| = f^2 |D_K| can be much larger than |D_K|, and only h(D_K) curves have |Delta_O| = |D_K|).
        ord_DK = []
        ord_frob_D = []
        ord_c = []
        ss_count = 0
        for t in traces:
            if t == 0:
                ss_count += 1
                continue
            frob_D = 4 * p - t * t
            dk, c = fund_disc_and_conductor(frob_D)
            ord_DK.append(dk)
            ord_frob_D.append(frob_D)
            ord_c.append(c)

        n_ord = len(ord_DK)
        tail_stats = {}
        for B in (1, 2, 5, 10, 20):
            cnt_frob = sum(1 for fd in ord_frob_D if fd <= 4 * B)
            cnt_dk_c1 = sum(1 for dk, c in zip(ord_DK, ord_c) if dk <= 4 * B and c == 1)
            cnt_dk_all = sum(1 for dk in ord_DK if dk <= 4 * B)
            frac_c1 = cnt_dk_c1 / len(traces)
            frac_all = cnt_dk_all / len(traces)
            bound_scale = (B ** 1.5) * math.log(4 * B) / p
            tail_stats[str(B)] = {
                "count_c1_maximal_absDK_le_4B": cnt_dk_c1,
                "count_all_volcano_absDK_le_4B": cnt_dk_all,
                "count_frob_4p_minus_t2_le_4B": cnt_frob,
                "frac_c1_maximal": round(frac_c1, 6),
                "frac_all_volcano": round(frac_all, 6),
                "ratio_c1_to_B15_logB_over_p": round(frac_c1 / bound_scale, 4) if bound_scale > 0 else 0.0,
            }

        records.append({
            "p": p,
            "total_isom_classes": len(traces),
            "ordinary_classes": n_ord,
            "supersingular_classes": ss_count,
            "median_frobD_over_p": round(statistics.median(ord_frob_D) / p, 4),
            "median_absDK_over_p": round(statistics.median(ord_DK) / p, 4),
            "mean_absDK_over_p": round(statistics.mean(ord_DK) / p, 4),
            "median_min_nonscalar_deg_from_DK": int(statistics.median([(dk + 3) // 4 for dk in ord_DK])),
            "median_frob_deg_bound": int(statistics.median([(fd + 3) // 4 for fd in ord_frob_D])),
            "frac_conductor_1": round(sum(1 for c in ord_c if c == 1) / n_ord, 4),
            "max_conductor": max(ord_c),
            "tail_absDK_le_4B": tail_stats,
        })
    return records


# ---------------------------------------------------------------------------
# Part 2: Certified Random Prime-Order Curve Census (12-20 bits)
# ---------------------------------------------------------------------------

def random_prime_order_census(bit_lengths=(12, 14, 16, 18, 20), curves_per_size=20):
    rng = random.Random(20261170)
    records = []
    for bits in bit_lengths:
        # Pick a deterministic prime p of exact bit length `bits`
        p = (1 << (bits - 1)) + (1 << (bits - 3)) + 1
        while not is_prime(p):
            p += 2

        dks = []
        cs = []
        min_degs = []
        found = 0
        trials = 0
        while found < curves_per_size:
            trials += 1
            a = rng.randrange(1, p)
            b = rng.randrange(1, p)
            if (4 * a * a * a + 27 * b * b) % p == 0:
                continue
            E = EllipticCurve(p, 0, a, b)
            N = E.count_points_bsgs(rng)
            if is_prime(N):
                t = p + 1 - N
                if t == 0:
                    continue
                # Certify prime order N explicitly
                P = E.random_point(rng)
                assert E.mul(N, P) is None
                dk, c = fund_disc_and_conductor(4 * p - t * t)
                dks.append(dk)
                cs.append(c)
                min_degs.append((dk + 3) // 4)
                found += 1

        records.append({
            "bits": bits,
            "p": p,
            "certified_curves": found,
            "median_absDK_over_p": round(statistics.median(dks) / p, 4),
            "min_absDK_over_p": round(min(dks) / p, 4),
            "mean_absDK_over_p": round(statistics.mean(dks) / p, 4),
            "median_min_nonscalar_deg": int(statistics.median(min_degs)),
            "min_observed_nonscalar_deg": min(min_degs),
            "frac_conductor_1": round(sum(1 for c in cs if c == 1) / found, 4),
            "frac_absDK_le_40": round(sum(1 for dk in dks if dk <= 40) / found, 4),
        })
    return records


# ---------------------------------------------------------------------------
# Part 3: Explicit D = -7 (h = 4) and D = -8 (h = 2) Degree-2 GLV Curves
# ---------------------------------------------------------------------------

def build_d7_endomorphism(p):
    """Explicit degree-2 rational endomorphism phi_7 on E_{-7}: y^2 = x^3 - 35x + 98
    satisfying phi_7^2 - phi_7 + 2 = 0 (s = 1, d = 2, D = -7)."""
    s7 = sqrt_mod(-7, p)
    assert s7 is not None
    inv2 = pow(2, -1, p)
    x0 = ((7 + s7) * inv2) % p
    assert (x0 ** 3 - 35 * x0 + 98) % p == 0
    A = (3 * x0) % p
    B = (3 * x0 * x0 - 35) % p
    a4p = (-3 * x0 * x0 - 4 * B) % p
    a6p = (2 * x0 * (x0 * x0 - 4 * B)) % p
    xi_match = None
    for sign in (1, -1):
        xi = ((1 + sign * s7) * inv2) % p
        if ((-35 * pow(xi, 4, p)) % p == a4p) and ((98 * pow(xi, 6, p)) % p == a6p):
            xi_match = xi
            break
    assert xi_match is not None
    inv_xi = pow(xi_match, -1, p)
    inv_xi2 = (inv_xi * inv_xi) % p
    inv_xi3 = (inv_xi2 * inv_xi) % p
    shift = (A - 2 * x0) % p  # = x0 mod p

    def phi(P, cnt=None):
        if P is None:
            return None
        x, y = P
        u = (x - x0) % p
        if u == 0:
            return None
        inv_u = pow(u, -1, p)
        inv_u2 = (inv_u * inv_u) % p
        W = (u + shift + B * inv_u) % p
        Y = (y * (1 - B * inv_u2)) % p
        xn = (W * inv_xi2) % p
        yn = (Y * inv_xi3) % p
        if cnt is not None:
            cnt.invs += 1
            cnt.sqrs += 1
            cnt.muls += 5
            cnt.phi_evals += 1
        return (xn, yn)

    return phi, {"x0": x0, "B": B, "xi": xi_match}


def build_d8_endomorphism(p):
    """Explicit degree-2 rational endomorphism phi_8 on E_{-8}: y^2 = x^3 + 4x^2 + 2x
    satisfying phi_8^2 + 2 = 0 (s = 0, d = 2, D = -8)."""
    s_neg2 = sqrt_mod(-2, p)
    assert s_neg2 is not None
    inv_neg2 = pow(-2, -1, p)
    inv_neg2s = pow((-2 * s_neg2) % p, -1, p)

    def phi(P, cnt=None):
        if P is None:
            return None
        x, y = P
        if x == 0:
            return None
        inv_x = pow(x, -1, p)
        inv_x2 = (inv_x * inv_x) % p
        U = (x + 4 + 2 * inv_x) % p
        Y = (y * (1 - 2 * inv_x2)) % p
        xn = (U * inv_neg2) % p
        yn = (Y * inv_neg2s) % p
        if cnt is not None:
            cnt.invs += 1
            cnt.sqrs += 1
            cnt.muls += 3
            cnt.phi_evals += 1
        return (xn, yn)

    return phi, {"sqrt_neg2": s_neg2}


def find_certified_glv_curve(D, target_bits):
    """Find a certified D = -7 (h = 4) or D = -8 (h = 2) curve with prime-order subgroup
    of exact bit length `target_bits` (so r in [2^(bits-1), 2^bits))."""
    rng = random.Random(117000 + abs(D) * 100 + target_bits)
    if D == -7:
        # 4p = t^2 + 7*y^2 with t, y same parity; E_{-7}: y^2 = x^3 - 35x + 98 has h = 4
        # Target p ~ 4 * 2^(target_bits - 1) .. 4 * 2^target_bits => 4p ~ 16 * r
        lo_r = 1 << (target_bits - 1)
        hi_r = (1 << target_bits) - 1
        y_start = int(math.isqrt((16 * lo_r) // 7))
        for dy in range(0, 5000):
            y = y_start + dy
            for t in range(1, 400):
                if (t & 1) != (y & 1):
                    continue
                n4 = t * t + 7 * y * y
                if n4 % 4 != 0:
                    continue
                p = n4 // 4
                if p % 7 not in (1, 2, 4) or not is_prime(p):
                    continue
                for sign in (-1, 1):
                    N = p + 1 + sign * t
                    if N % 4 != 0:
                        continue
                    r = N // 4
                    if not (lo_r <= r <= hi_r and is_prime(r)):
                        continue
                    E = EllipticCurve(p, 0, -35 % p, 98 % p)
                    # Check if E (not its twist) has order N = 4*r
                    P0 = E.random_point(rng)
                    if E.mul(N, P0) is not None:
                        continue
                    P = E.mul(4, P0)
                    if P is None or E.mul(r, P) is not None:
                        continue
                    # Double-check with another random point
                    P1 = E.random_point(rng)
                    if E.mul(N, P1) is not None:
                        continue
                    phi, meta = build_d7_endomorphism(p)
                    # Find eigenvalue lam of phi on <P>: lam^2 - lam + 2 === 0 (mod r)
                    sq = sqrt_mod(-7, r)
                    assert sq is not None
                    inv2r = pow(2, -1, r)
                    l1 = ((1 + sq) * inv2r) % r
                    l2 = ((1 - sq) * inv2r) % r
                    pP = phi(P)
                    if E.mul(l1, P) == pP:
                        lam = l1
                    else:
                        assert E.mul(l2, P) == pP
                        lam = l2
                    return {
                        "D": -7, "s": 1, "d": 2, "h": 4,
                        "p": p, "r": r, "t": -sign * t, "c": y,
                        "E": E, "P": P, "phi": phi, "lam": lam, "meta": meta,
                    }
    elif D == -8:
        # p = a^2 + 2*b^2, p === 3 (mod 8), t = +-2a, E_{-8}: y^2 = x^3 + 4x^2 + 2x has h = 2
        lo_r = 1 << (target_bits - 1)
        hi_r = (1 << target_bits) - 1
        b_start = int(math.isqrt(lo_r))
        for db in range(0, 5000):
            b = b_start + db
            for a in range(1, 400):
                p = a * a + 2 * b * b
                if p % 8 != 3 or not is_prime(p):
                    continue
                for sign in (-1, 1):
                    N = p + 1 + sign * 2 * a
                    if N % 2 != 0:
                        continue
                    r = N // 2
                    if not (lo_r <= r <= hi_r and is_prime(r)):
                        continue
                    E = EllipticCurve(p, 4, 2, 0)
                    P0 = E.random_point(rng)
                    if E.mul(N, P0) is not None:
                        continue
                    P = E.mul(2, P0)
                    if P is None or E.mul(r, P) is not None:
                        continue
                    P1 = E.random_point(rng)
                    if E.mul(N, P1) is not None:
                        continue
                    phi, meta = build_d8_endomorphism(p)
                    sq = sqrt_mod(-2, r)
                    assert sq is not None
                    l1 = sq % r
                    l2 = (-sq) % r
                    pP = phi(P)
                    if E.mul(l1, P) == pP:
                        lam = l1
                    else:
                        assert E.mul(l2, P) == pP
                        lam = l2
                    return {
                        "D": -8, "s": 0, "d": 2, "h": 2,
                        "p": p, "r": r, "t": -sign * 2 * a, "c": b,
                        "E": E, "P": P, "phi": phi, "lam": lam, "meta": meta,
                    }
    raise RuntimeError(f"Could not find curve for D={D}, bits={target_bits}")


def find_matched_generic_curve(target_bits):
    """Find a certified prime-order generic curve with |D_K| = Theta(p) and r of exact `target_bits`."""
    rng = random.Random(117900 + target_bits)
    lo_r = 1 << (target_bits - 1)
    hi_r = (1 << target_bits) - 1
    p = lo_r + (lo_r // 3) + 1
    while not is_prime(p):
        p += 2
    while True:
        a = rng.randrange(1, p)
        b = rng.randrange(1, p)
        if (4 * a * a * a + 27 * b * b) % p == 0:
            continue
        E = EllipticCurve(p, 0, a, b)
        N = E.count_points_bsgs(rng)
        if lo_r <= N <= hi_r and is_prime(N):
            t = p + 1 - N
            if t == 0:
                continue
            dk, c = fund_disc_and_conductor(4 * p - t * t)
            if dk >= p:  # genuine large discriminant |D_K| = Theta(p)
                P = E.random_point(rng)
                assert E.mul(N, P) is None
                return {
                    "D": -dk, "c": c, "h": 1, "p": p, "r": N, "t": t,
                    "a4": a, "a6": b, "E": E, "P": P,
                }


def glv_reduced_basis(r, lam):
    """Extended-Euclidean shortest basis (v1, v2) of L = {(a,b) : a + b*lam === 0 mod r}."""
    r0, t0 = r, 0
    r1, t1 = lam % r, 1
    limit = math.isqrt(r)
    while r1 > limit:
        q = r0 // r1
        r0, r1 = r1, r0 - q * r1
        t0, t1 = t1, t0 - q * t1
    v1 = (r1, -t1)
    q = r0 // r1
    r2 = r0 - q * r1
    t2 = t0 - q * t1
    cand_a = (r0, -t0)
    cand_b = (r2, -t2)
    v2 = cand_a if (cand_a[0] ** 2 + cand_a[1] ** 2 <= cand_b[0] ** 2 + cand_b[1] ** 2) else cand_b
    # Verify lattice membership and determinant +-r
    assert (v1[0] + v1[1] * lam) % r == 0
    assert (v2[0] + v2[1] * lam) % r == 0
    det = v1[0] * v2[1] - v1[1] * v2[0]
    assert abs(det) == r
    return v1, v2


def glv_decompose(n, r, v1, v2):
    """Babai rounding decomposition n === a + b*lam (mod r) with |a|, |b| = O(sqrt r)."""
    det = v1[0] * v2[1] - v1[1] * v2[0]
    # Solve c1*v1 + c2*v2 = (n, 0): c1 = round(n * v2[1] / det), c2 = round(-n * v1[1] / det)
    c1 = round((n * v2[1]) / det)
    c2 = round((-n * v1[1]) / det)
    a = n - c1 * v1[0] - c2 * v2[0]
    b = -c1 * v1[1] - c2 * v2[1]
    return a, b


def verify_glv_curve_properties(cfg, n_test=200):
    E, P, phi, r, s, d, lam = cfg["E"], cfg["P"], cfg["phi"], cfg["r"], cfg["s"], cfg["d"], cfg["lam"]
    rng = random.Random(555 + r)
    # 1. Verify phi(Q) on curve, homomorphism, char poly, and scalar action on n_test points
    Q_prev = P
    for idx in range(n_test):
        k_sc = rng.randrange(1, r)
        Q = E.mul(k_sc, P)
        pQ = phi(Q)
        assert E.is_on_curve(pQ)
        assert pQ == E.mul((k_sc * lam) % r, P)
        # Homomorphism check
        S = E.add(Q, Q_prev)
        assert phi(S) == E.add(pQ, phi(Q_prev))
        # Characteristic equation phi^2 - s*phi + d = 0
        ppQ = phi(pQ)
        lhs = E.add(ppQ, E.mul(d, Q))
        if s == 1:
            lhs = E.add(lhs, E.neg(pQ))
        assert lhs is None
        Q_prev = Q

    # 2. Exact multiplicative order k = ord_r(lam) & divisibility r | N(phi^k - 1)
    k = mult_order(lam, r)
    # Compute phi^k mod r in Z[phi]/(phi^2 - s*phi + d)
    pk_mod = (1, 0)
    base_mod = (0, 1)
    kk = k
    while kk > 0:
        if kk & 1:
            a1, b1 = pk_mod
            a2, b2 = base_mod
            pk_mod = ((a1 * a2 - d * b1 * b2) % r, (a1 * b2 + b1 * a2 + s * b1 * b2) % r)
        a1, b1 = base_mod
        base_mod = ((a1 * a1 - d * b1 * b1) % r, (2 * a1 * b1 + s * b1 * b1) % r)
        kk >>= 1
    a0, b0 = (pk_mod[0] - 1) % r, pk_mod[1] % r
    norm_mod_r = (a0 * a0 + s * a0 * b0 + d * b0 * b0) % r
    assert norm_mod_r == 0
    lb_k = math.ceil(math.log((r - 2) / 2.0, d))
    assert k >= lb_k

    # 3. 2D GLV scalar multiplication verification & op-count comparison (20 random scalars)
    v1, v2 = glv_reduced_basis(r, lam)
    cnt_plain = OpCounter()
    cnt_glv = OpCounter()
    max_glv_norm = 0
    for _ in range(20):
        sc = rng.randrange(1, r)
        R_plain = E.mul(sc, P, cnt_plain)
        a, b = glv_decompose(sc, r, v1, v2)
        assert (a + b * lam - sc) % r == 0
        max_glv_norm = max(max_glv_norm, max(abs(a), abs(b)))
        # Shamir simultaneous multiplication [a]P + [b]phi(P)
        P_a = P if a >= 0 else E.neg(P)
        Q_b = phi(P, cnt_glv)
        if b < 0:
            Q_b = E.neg(Q_b)
        aa, bb = abs(a), abs(b)
        PQ = E.add(P_a, Q_b, cnt_glv)
        R_glv = None
        blen = max(aa.bit_length(), bb.bit_length())
        for bit in range(blen - 1, -1, -1):
            if R_glv is not None:
                R_glv = E.add(R_glv, R_glv, cnt_glv)
            ba = (aa >> bit) & 1
            bb_bit = (bb >> bit) & 1
            if ba and bb_bit:
                R_glv = E.add(R_glv, PQ, cnt_glv)
            elif ba:
                R_glv = E.add(R_glv, P_a, cnt_glv)
            elif bb_bit:
                R_glv = E.add(R_glv, Q_b, cnt_glv)
        assert R_glv == R_plain

    return {
        "D": cfg["D"],
        "h": cfg["h"],
        "bits_r": r.bit_length(),
        "p": cfg["p"],
        "r": r,
        "t": cfg["t"],
        "lam": lam,
        "tests_passed": n_test,
        "ord_r_lam": k,
        "ord_ratio_k_over_r_minus_1": round(k / (r - 1), 6),
        "min_k_lower_bound": lb_k,
        "r_divides_norm_phi_k_minus_1": True,
        "glv_v1_norm_over_sqrt_r": round(math.hypot(v1[0], v1[1]) / math.sqrt(r), 4),
        "max_glv_coord_over_sqrt_r": round(max_glv_norm / math.sqrt(r), 4),
        "scalar_mul_plain_ec_steps": cnt_plain.ec_steps / 20.0,
        "scalar_mul_glv_ec_steps": cnt_glv.ec_steps / 20.0,
        "scalar_mul_glv_step_speedup": round(cnt_plain.ec_steps / cnt_glv.ec_steps, 4),
    }


# ---------------------------------------------------------------------------
# Part 4: Four Real-EC ECDLP Solvers (G_2 Rho, phi-GLV Rho, G_2 BSGS, 2D GLV-BSGS)
# ---------------------------------------------------------------------------

def canon_g2(P, p):
    """Canonical G_2 = {+-1} representative: y <= p - y, returns (P_can, sign in {1, -1})."""
    if P is None:
        return None, 1
    x, y = P
    ny = (-y) % p
    if y <= ny:
        return P, 1
    return (x, ny), -1


def solve_g2_pollard_rho(E, P, Q, r, seed=1, use_phi=False, phi=None, lam=None):
    """G_2-negation Pollard rho (and phi-augmented GLV Pollard rho when use_phi=True)
    with deterministic BLS/DGM same-partition fruitless-cycle avoidance + Floyd cycle detection."""
    p = E.p
    cnt = OpCounter()
    escapes = 0
    restarts = 0
    M = 256
    rng = random.Random(seed)

    for attempt in range(25):
        # Build 256-branch step table; if use_phi, 64 of the 256 branches apply phi(X) + R_i
        # (mixing explicit degree-2 phi steps into the walk while remaining a pure function of X)
        table = []
        for i in range(M):
            ai = rng.randrange(1, r)
            bi = rng.randrange(1, r)
            Ri = E.add(E.mul(ai, P), E.mul(bi, Q))
            is_phi_branch = (use_phi and (i < 64))
            table.append((ai, bi, Ri, is_phi_branch))

        def step(state):
            nonlocal escapes
            X, a, b = state
            if X is None:
                s0 = 0
            else:
                s0 = ((X[0] * 0x9E3779B1 + attempt * 17) >> 3) & (M - 1)
            s = s0
            for tries in range(4):
                ai, bi, Ri, is_phi = table[s]
                if is_phi:
                    Y0 = phi(X, cnt)
                    Y = E.add(Y0, Ri, cnt)
                    na = (a * lam + ai) % r
                    nb = (b * lam + bi) % r
                else:
                    Y = E.add(X, Ri, cnt)
                    na = (a + ai) % r
                    nb = (b + bi) % r
                Yc, sgn = canon_g2(Y, p)
                if sgn == -1:
                    na = (-na) % r
                    nb = (-nb) % r
                if Yc is None:
                    return (Yc, na, nb)
                s_next = ((Yc[0] * 0x9E3779B1 + attempt * 17) >> 3) & (M - 1)
                # Avoid immediate 2-cycle (both landing in s0 or landing in the chosen step s)
                if (s_next != s0 and s_next != s) or tries == 3:
                    return (Yc, na, nb)
                escapes += 1
                s = (s + 1) & (M - 1)

        a0 = rng.randrange(1, r)
        b0 = rng.randrange(1, r)
        X0, sgn0 = canon_g2(E.add(E.mul(a0, P), E.mul(b0, Q)), p)
        if sgn0 == -1:
            a0 = (-a0) % r
            b0 = (-b0) % r
        tort = (X0, a0, b0)
        hare = step(tort)
        max_iters = int(20 * math.sqrt(r)) + 200
        for _ in range(max_iters):
            if tort[0] == hare[0]:
                da = (tort[1] - hare[1]) % r
                db = (hare[2] - tort[2]) % r
                if db == 0:
                    # On an odd-negation-parity G_2 cycle, 2L steps act as the identity on (a, b).
                    # Traverse a single cycle (L steps) from tort to recover the non-trivial relation!
                    cur = step(tort)
                    for _ in range(max_iters):
                        if cur[0] == tort[0]:
                            da = (tort[1] - cur[1]) % r
                            db = (cur[2] - tort[2]) % r
                            break
                        cur = step(cur)
                if db != 0:
                    n_rec = (da * pow(db, -1, r)) % r
                    if E.mul(n_rec, P) == Q:
                        return n_rec, cnt, escapes, restarts
                    n_alt = (-n_rec) % r
                    if E.mul(n_alt, P) == Q:
                        return n_alt, cnt, escapes, restarts
                break
            tort = step(tort)
            hare = step(step(hare))
        restarts += 1
    raise RuntimeError("Pollard rho failed to find discrete log")


def solve_g2_bsgs(E, P, Q, r):
    """G_2-symmetric Baby-Step Giant-Step using x-coordinate indexing (m = ceil(sqrt(r/2)))."""
    cnt = OpCounter()
    m = math.isqrt(r // 2) + 1
    # Baby steps: x([j]P) -> j for j = 0..m (covers [-m, m] via G_2 negation!)
    baby = {}
    R = None
    for j in range(m + 1):
        key = None if R is None else R[0]
        if key not in baby:
            baby[key] = j
        if j < m:
            R = E.add(R, P, cnt)
    # Giant steps: step = [2*m + 1]P; check Q - k * step in [-m, m]*P
    step = E.add(E.add(R, R, cnt), P, cnt)  # [2m+1]P
    neg_step = E.neg(step)
    G = Q
    max_k = (r // (2 * m + 1)) + 2
    for k in range(max_k):
        key = None if G is None else G[0]
        if key in baby:
            j = baby[key]
            for sgn in (1, -1):
                n_cand = (k * (2 * m + 1) + sgn * j) % r
                if E.mul(n_cand, P) == Q:
                    return n_cand, cnt, len(baby)
        G = E.add(G, neg_step, cnt)
    raise RuntimeError("G_2 BSGS failed")


def solve_glv_2d_bsgs(E, P, Q, r, phi, lam):
    """2D GLV-BSGS using reduced lattice basis (v1, v2) and G_2 negation symmetry:
    any scalar n has a representation n === a + b*lam (mod r) inside the fundamental
    parallelogram spanned by v1, v2 with |a| <= A, |b| <= B and (2A+1)*(2B+1) ~ O(r).
    Equivalently, split the 2D box [-L, L]^2 (L = ceil(sqrt(r/2))) into baby steps
    [a]P + [b]phi(P) for a in [0..ba], b in [-bb..bb] of size ~ sqrt(r/2), and giant steps
    along the complementary 2D lattice grid."""
    cnt = OpCounter()
    v1, v2 = glv_reduced_basis(r, lam)
    # Exact Babai bound for any n in [0, r-1]:
    # |a| <= (|v1[0]| + |v2[0]|)//2 + 1, |b| <= (|v1[1]| + |v2[1]|)//2 + 1
    A_max = (abs(v1[0]) + abs(v2[0])) // 2 + 1
    B_max = (abs(v1[1]) + abs(v2[1])) // 2 + 1
    phiP = phi(P, cnt)
    # Baby steps: cover a in [-A_max, A_max] via G_2 symmetry (x-only!) -> store a in [0, A_max]
    # Wait: (a, b) and (-a, -b) have the SAME x-coordinate!
    # So baby steps are simply j*P for j in [0..A_max] (size A_max + 1 ~ sqrt(r)/sqrt(2)!)
    # and giant steps are Q - b*phi(P) for b in [0..B_max] (and -b by testing both signs? Wait:
    # if Q - b*phi(P) = +- a*P, then Q = (+-a)*P + b*phi(P); if Q + b*phi(P) = +- a*P, then Q = (+-a)*P - b*phi(P)!
    # Notice: checking b in [0..B_max] with BOTH Q - b*phiP AND Q + b*phiP covers ALL (a, b) in [-A_max, A_max] x [-B_max, B_max],
    # OR even cleaner: with G_2 symmetry, (a, b) ~ (-a, -b), so b >= 0 with a in [-A_max, A_max] already covers EVERY pair (a, b)
    # UP TO GLOBAL SIGN!! That means baby table = [0..A_max]*P (only ~A_max steps, x-indexed, checking both y and -y via sign!)
    # and giant steps = ONLY b in [0..B_max] (Q - b*phiP)!!
    # Wait: if Q = a*P + b*phiP with b < 0, then -Q = (-a)*P + (-b)*phiP with -b > 0, so checking BOTH Q and -Q at b >= 0?
    # Even simpler: (-Q) - (-b)*phiP = -(Q - b*phiP) has the SAME x-coordinate as Q - b*phiP? NO, Q + |b|*phiP has DIFFERENT x from Q - |b|*phiP!
    # Wait: for Q = a*P + b*phiP:
    #   if b >= 0: Q - b*phiP = a*P, whose x-coord equals x(|a|*P) in baby!
    #   if b < 0: (-Q) - (-b)*phiP = (-a)*P, whose x-coord equals x(|a|*P) in baby!
    # Wait: (-Q) - |b|*phiP = -(Q + |b|*phiP), whose x-coord equals x(Q + |b|*phiP)!
    # So baby table stores x([a]P) for a in [0, A_max] (size A_max + 1),
    # and giant steps check x(Q - b*phiP) AND x(Q + b*phiP) for b = 0..B_max!
    # Wait: that costs A_max baby + 2*B_max giant ~ 3 * sqrt(r)/2. To match G_2 BSGS's exact optimal balance
    # (m baby = sqrt(r/2), giant = sqrt(r/2)), store baby = x([a]P) for a in [0..A_max] if A_max >= B_max,
    # Wait: since (a, b) ~ (-a, -b), if we store FULL baby table of (a*P) for a in [-A_max, A_max] by x-coord,
    # NO: x(a*P) = x(-a*P) ALREADY folds a and -a into one entry!
    # So baby table has size A_max + 1 (storing x -> (a, y_a)), and for each b in [0..B_max]:
    #   check G_minus = Q - b*phiP (if x in baby -> a_cand in {+a, -a}, candidate (a_cand + b*lam) mod r)
    #   check G_plus  = Q + b*phiP (if x in baby -> a_cand in {+a, -a}, candidate (a_cand - b*lam) mod r)
    baby = {}
    R = None
    for a in range(A_max + 1):
        key = None if R is None else R[0]
        if key not in baby:
            baby[key] = a
        if a < A_max:
            R = E.add(R, P, cnt)

    neg_phiP = E.neg(phiP)
    G_minus = Q
    G_plus = Q
    for b in range(B_max + 1):
        # Check G_minus = Q - b*phiP
        km = None if G_minus is None else G_minus[0]
        if km in baby:
            a = baby[km]
            for sgn in (1, -1):
                n_cand = (sgn * a + b * lam) % r
                if E.mul(n_cand, P) == Q:
                    return n_cand, cnt, len(baby)
        if b > 0:
            kp = None if G_plus is None else G_plus[0]
            if kp in baby:
                a = baby[kp]
                for sgn in (1, -1):
                    n_cand = (sgn * a - b * lam) % r
                    if E.mul(n_cand, P) == Q:
                        return n_cand, cnt, len(baby)
        if b < B_max:
            G_minus = E.add(G_minus, neg_phiP, cnt)
            G_plus = E.add(G_plus, phiP, cnt)
    raise RuntimeError("2D GLV-BSGS failed")


def fit_log_log(xs, ys):
    lx = [math.log(x) for x in xs]
    ly = [math.log(y) for y in ys]
    mx = statistics.mean(lx)
    my = statistics.mean(ly)
    num = sum((a - mx) * (b - my) for a, b in zip(lx, ly))
    den = sum((a - mx) ** 2 for a in lx)
    slope = num / den
    intercept = my - slope * mx
    return round(slope, 4), round(math.exp(intercept), 4)


def run_calibration(d7_curves, d8_curves, gen_curves):
    """Benchmark all 4 solvers on 16, 20, 24-bit D=-7, D=-8, and matched generic curves."""
    calib = []
    total_verified_solves = 0
    for family, curves in (("D=-7", d7_curves), ("D=-8", d8_curves), ("generic", gen_curves)):
        for cfg in curves:
            bits = cfg["r"].bit_length()
            if bits < 16:
                continue
            E, P, r = cfg["E"], cfg["P"], cfg["r"]
            n_trials = 30
            rng = random.Random(9000 + bits * 10 + (7 if family == "D=-7" else (8 if family == "D=-8" else 1)))
            targets = [rng.randrange(2, r - 1) for _ in range(n_trials)]

            has_phi = (family in ("D=-7", "D=-8"))
            res_g2_rho = []
            res_phi_rho = []
            res_g2_bsgs = []
            res_glv_bsgs = []
            g2_rho_esc = 0
            g2_rho_rst = 0
            phi_rho_esc = 0
            phi_rho_rst = 0

            for idx, secret in enumerate(targets):
                Q = E.mul(secret, P)
                # 1. G_2 Pollard rho
                rec, cnt, esc, rst = solve_g2_pollard_rho(E, P, Q, r, seed=100 + idx, use_phi=False)
                assert rec == secret and E.mul(rec, P) == Q
                res_g2_rho.append((cnt.ec_steps, cnt.weighted_muls(), cnt.invs, cnt.muls, cnt.sqrs))
                g2_rho_esc += esc
                g2_rho_rst += rst
                total_verified_solves += 1

                # 2. G_2 BSGS
                rec, cnt, mem = solve_g2_bsgs(E, P, Q, r)
                assert rec == secret and E.mul(rec, P) == Q
                res_g2_bsgs.append((cnt.ec_steps, cnt.weighted_muls(), mem))
                total_verified_solves += 1

                if has_phi:
                    # 3. phi-augmented GLV Pollard rho
                    rec, cnt, esc, rst = solve_g2_pollard_rho(
                        E, P, Q, r, seed=200 + idx, use_phi=True, phi=cfg["phi"], lam=cfg["lam"]
                    )
                    assert rec == secret and E.mul(rec, P) == Q
                    res_phi_rho.append((cnt.ec_steps, cnt.weighted_muls(), cnt.phi_evals, cnt.invs))
                    phi_rho_esc += esc
                    phi_rho_rst += rst
                    total_verified_solves += 1

                    # 4. 2D GLV-BSGS
                    rec, cnt, mem = solve_glv_2d_bsgs(E, P, Q, r, cfg["phi"], cfg["lam"])
                    assert rec == secret and E.mul(rec, P) == Q
                    res_glv_bsgs.append((cnt.ec_steps, cnt.weighted_muls(), mem))
                    total_verified_solves += 1

            sq_r = math.sqrt(r)
            g2_rho_steps = statistics.mean(x[0] for x in res_g2_rho)
            g2_rho_wops = statistics.mean(x[1] for x in res_g2_rho)
            g2_bsgs_steps = statistics.mean(x[0] for x in res_g2_bsgs)
            g2_bsgs_wops = statistics.mean(x[1] for x in res_g2_bsgs)
            g2_bsgs_mem = int(statistics.mean(x[2] for x in res_g2_bsgs))

            entry = {
                "family": family,
                "bits_r": bits,
                "p": cfg["p"],
                "r": r,
                "abs_D_K": abs(cfg["D"]),
                "trials": n_trials,
                "g2_rho": {
                    "mean_ec_steps": round(g2_rho_steps, 2),
                    "steps_over_sqrt_r": round(g2_rho_steps / sq_r, 4),
                    "mean_weighted_muls": round(g2_rho_wops, 1),
                    "escapes": g2_rho_esc,
                    "restarts": g2_rho_rst,
                },
                "g2_bsgs": {
                    "mean_ec_steps": round(g2_bsgs_steps, 2),
                    "steps_over_sqrt_r": round(g2_bsgs_steps / sq_r, 4),
                    "mean_weighted_muls": round(g2_bsgs_wops, 1),
                    "table_entries": g2_bsgs_mem,
                },
            }
            if has_phi:
                phi_rho_steps = statistics.mean(x[0] for x in res_phi_rho)
                phi_rho_wops = statistics.mean(x[1] for x in res_phi_rho)
                phi_evals_mean = statistics.mean(x[2] for x in res_phi_rho)
                glv_bsgs_steps = statistics.mean(x[0] for x in res_glv_bsgs)
                glv_bsgs_wops = statistics.mean(x[1] for x in res_glv_bsgs)
                glv_bsgs_mem = int(statistics.mean(x[2] for x in res_glv_bsgs))
                entry["phi_glv_rho"] = {
                    "mean_ec_steps": round(phi_rho_steps, 2),
                    "steps_over_sqrt_r": round(phi_rho_steps / sq_r, 4),
                    "mean_weighted_muls": round(phi_rho_wops, 1),
                    "mean_phi_evals": round(phi_evals_mean, 2),
                    "step_ratio_vs_g2_rho": round(phi_rho_steps / g2_rho_steps, 4),
                    "wops_ratio_vs_g2_rho": round(phi_rho_wops / g2_rho_wops, 4),
                    "escapes": phi_rho_esc,
                    "restarts": phi_rho_rst,
                }
                entry["glv_2d_bsgs"] = {
                    "mean_ec_steps": round(glv_bsgs_steps, 2),
                    "steps_over_sqrt_r": round(glv_bsgs_steps / sq_r, 4),
                    "mean_weighted_muls": round(glv_bsgs_wops, 1),
                    "table_entries": glv_bsgs_mem,
                    "step_ratio_vs_g2_bsgs": round(glv_bsgs_steps / g2_bsgs_steps, 4),
                }
            calib.append(entry)

    # Fit log-log scaling exponents across all families
    exponents = {}
    for fam in ("D=-7", "D=-8", "generic"):
        rows = [c for c in calib if c["family"] == fam]
        rs = [c["r"] for c in rows]
        exponents[fam] = {
            "g2_rho_step_exp": fit_log_log(rs, [c["g2_rho"]["mean_ec_steps"] for c in rows])[0],
            "g2_bsgs_step_exp": fit_log_log(rs, [c["g2_bsgs"]["mean_ec_steps"] for c in rows])[0],
        }
        if fam != "generic":
            exponents[fam]["phi_glv_rho_step_exp"] = fit_log_log(
                rs, [c["phi_glv_rho"]["mean_ec_steps"] for c in rows]
            )[0]
            exponents[fam]["glv_2d_bsgs_step_exp"] = fit_log_log(
                rs, [c["glv_2d_bsgs"]["mean_ec_steps"] for c in rows]
            )[0]
    return calib, exponents, total_verified_solves


def main():
    t0 = time.perf_counter()

    # Part 1: Exhaustive F_p-isomorphism-class census
    exh_census = exhaustive_isom_class_census([101, 251, 503, 1009])

    # Part 2: Certified random prime-order curve census (12-20 bits)
    rand_census = random_prime_order_census((12, 14, 16, 18, 20), curves_per_size=20)

    # Part 3: Explicit certified D = -7 (h = 4) and D = -8 (h = 2) curves (12, 16, 20, 24 bits)
    d7_curves = [find_certified_glv_curve(-7, b) for b in (12, 16, 20, 24)]
    d8_curves = [find_certified_glv_curve(-8, b) for b in (12, 16, 20, 24)]
    gen_curves = [find_matched_generic_curve(b) for b in (16, 20, 24)]

    glv_verifications = [verify_glv_curve_properties(c, n_test=200) for c in d7_curves + d8_curves]

    # Part 4: Real-EC calibration on 16, 20, 24-bit curves
    calib, exponents, total_solves = run_calibration(d7_curves, d8_curves, gen_curves)

    # Explicit degree-2 phi evaluation cost vs affine addition (measured via OpCounter on 100 evals)
    phi_cost_summary = {}
    for label, cfg in (("phi_7_D_neg7", d7_curves[1]), ("phi_8_D_neg8", d8_curves[1])):
        c_phi = OpCounter()
        c_add = OpCounter()
        P = cfg["P"]
        Q = cfg["E"].add(P, P)
        for _ in range(100):
            cfg["phi"](P, c_phi)
            cfg["E"].add(P, Q, c_add)
        phi_cost_summary[label] = {
            "phi_invs": c_phi.invs // 100,
            "phi_sqrs": c_phi.sqrs // 100,
            "phi_muls": c_phi.muls // 100,
            "phi_weighted_muls": round(c_phi.weighted_muls() / 100.0, 2),
            "ec_add_invs": c_add.invs // 100,
            "ec_add_sqrs": c_add.sqrs // 100,
            "ec_add_muls": c_add.muls // 100,
            "ec_add_weighted_muls": round(c_add.weighted_muls() / 100.0, 2),
            "phi_to_add_wops_ratio": round(c_phi.weighted_muls() / c_add.weighted_muls(), 4),
        }

    elapsed = round(time.perf_counter() - t0, 3)

    summary = {
        "ok": True,
        "exhaustive_primes": [r["p"] for r in exh_census],
        "exhaustive_p1009_median_frobD_over_p": exh_census[-1]["median_frobD_over_p"],
        "exhaustive_p1009_median_absDK_over_p": exh_census[-1]["median_absDK_over_p"],
        "random_census_curves_total": sum(r["certified_curves"] for r in rand_census),
        "random_census_20b_median_absDK_over_p": rand_census[-1]["median_absDK_over_p"],
        "glv_curves_certified": len(glv_verifications),
        "glv_point_checks_total": sum(v["tests_passed"] for v in glv_verifications),
        "all_r_div_norm_phi_k_minus_1": all(v["r_divides_norm_phi_k_minus_1"] for v in glv_verifications),
        "min_ord_ratio_k_over_r_minus_1": min(v["ord_ratio_k_over_r_minus_1"] for v in glv_verifications),
        "mean_scalar_mul_glv_step_speedup": round(
            statistics.mean(v["scalar_mul_glv_step_speedup"] for v in glv_verifications), 4
        ),
        "total_verified_ecdlp_solves": total_solves,
        "d7_g2_rho_exp": exponents["D=-7"]["g2_rho_step_exp"],
        "d7_phi_rho_exp": exponents["D=-7"]["phi_glv_rho_step_exp"],
        "d8_g2_rho_exp": exponents["D=-8"]["g2_rho_step_exp"],
        "d8_phi_rho_exp": exponents["D=-8"]["phi_glv_rho_step_exp"],
        "generic_g2_rho_exp": exponents["generic"]["g2_rho_step_exp"],
        "mean_phi_to_g2_rho_step_ratio": round(
            statistics.mean(c["phi_glv_rho"]["step_ratio_vs_g2_rho"] for c in calib if "phi_glv_rho" in c), 4
        ),
        "mean_phi_to_g2_rho_wops_ratio": round(
            statistics.mean(c["phi_glv_rho"]["wops_ratio_vs_g2_rho"] for c in calib if "phi_glv_rho" in c), 4
        ),
    }

    full_out = {
        "summary": summary,
        "exhaustive_isom_census": exh_census,
        "random_prime_order_census": rand_census,
        "glv_curve_verifications": glv_verifications,
        "phi_eval_cost_comparison": phi_cost_summary,
        "calibration_benchmarks": calib,
        "scaling_exponents": exponents,
        "elapsed_s": elapsed,
    }
    with open("t1170_results.json", "w", encoding="utf-8") as f:
        json.dump(full_out, f, indent=2)
    print(json.dumps(summary, separators=(",", ":")))


if __name__ == "__main__":
    main()
