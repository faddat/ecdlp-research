#!/usr/bin/env python3
"""
T-0001 (revision 2 of S-01003): cyclic and truncated linear complexity of
subgroup coordinate sequences on prime-field curves, with the corrected
hypotheses.

Corrections relative to the first version:
  * the CM vanishing lemmas now carry the hypothesis gcd(r, h) = 1 (so that
    <P> = E(F_p)[r] is the unique order-r subgroup, hence automorphism
    invariant); explicit counterexamples with r | h are included;
  * the cyclic minimal polynomial is computed with the reversed polynomial
    S*(T) = sum_i s_{-i} T^i, and every returned polynomial is verified to
    annihilate the periodic sequence by direct convolution;
  * the "maximal degree" claim is restricted to r != p with ord_r(p) = r - 1;
  * a census over all primes p <= 150 records the ratio L_{r-1}(x)/r, showing
    that the truncated complexity is NOT a function of r alone and giving an
    upper bound on any universal linear-complexity constant.

Deterministic, stdlib only.
"""

import json
import sys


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
    m, c, t, r = s, pow(z, q, p), pow(q, 0, p), pow(a, (q + 1) // 2, p)
    t = pow(a, q, p)
    while t != 1:
        i, t2 = 1, t * t % p
        while t2 != 1:
            t2 = t2 * t2 % p
            i += 1
        bb = pow(c, 1 << (m - i - 1), p)
        c = bb * bb % p
        t = t * c % p
        m = i
        r = r * bb % p
    return r


class EC:
    def __init__(self, p, a, b):
        self.p, self.a, self.b = p, a, b

    def add(self, P, Q):
        if P is None:
            return Q
        if Q is None:
            return P
        p, a = self.p, self.a
        x1, y1 = P
        x2, y2 = Q
        if x1 == x2:
            if (y1 + y2) % p == 0:
                return None
            s = (3 * x1 * x1 + a) * pow(2 * y1, -1, p) % p
        else:
            s = (y2 - y1) * pow(x2 - x1, -1, p) % p
        x3 = (s * s - x1 - x2) % p
        return (x3, (s * (x1 - x3) - y1) % p)

    def mul(self, k, P):
        R = None
        while k:
            if k & 1:
                R = self.add(R, P)
            P = self.add(P, P)
            k >>= 1
        return R

    def order(self):
        p, a, b = self.p, self.a, self.b
        n = 1
        for x in range(p):
            rhs = (x * x * x + a * x + b) % p
            if rhs == 0:
                n += 1
            elif pow(rhs, (p - 1) // 2, p) == 1:
                n += 2
        return n

    def points(self):
        p, a, b = self.p, self.a, self.b
        out = [None]
        for x in range(p):
            rhs = (x * x * x + a * x + b) % p
            if rhs == 0:
                out.append((x, 0))
            else:
                y = sqrt_mod(rhs, p)
                if y is not None:
                    out += [(x, y), (x, (-y) % p)]
        return out


def largest_prime_factor(n):
    best, d, t = 1, 2, n
    while d * d <= t:
        while t % d == 0:
            best = d
            t //= d
        d += 1
    return max(best, t) if t > 1 else best


def j_inv(p, a, b):
    num = 1728 * 4 * pow(a, 3, p) % p
    den = (4 * pow(a, 3, p) + 27 * pow(b, 2, p)) % p
    return num * pow(den, -1, p) % p


def emb_deg(p, r):
    if r == p:
        return 0
    k, x = 1, p % r
    while x != 1:
        x = x * p % r
        k += 1
        if k > r + 2:
            return None
    return k


def berlekamp_massey(s, p):
    n = len(s)
    C, B = [1], [1]
    L, m, b = 0, 1, 1
    for i in range(n):
        d = s[i] % p
        for j in range(1, L + 1):
            if j < len(C):
                d = (d + C[j] * s[i - j]) % p
        if d == 0:
            m += 1
            continue
        coef = d * pow(b, -1, p) % p
        T = C[:]
        if len(C) < len(B) + m:
            C = C + [0] * (len(B) + m - len(C))
        for k in range(len(B)):
            C[k + m] = (C[k + m] - coef * B[k]) % p
        if 2 * L <= i:
            L, B, b, m = i + 1 - L, T, d, 1
        else:
            m += 1
    return L, C


# ------------------------------------------------------- polynomial arithmetic


def ptrim(f, p):
    f = [c % p for c in f]
    while len(f) > 1 and f[-1] == 0:
        f.pop()
    return f


def pdivmod(a, b, p):
    a, b = ptrim(a, p), ptrim(b, p)
    if len(b) == 1 and b[0] == 0:
        raise ZeroDivisionError
    q = [0] * max(1, len(a) - len(b) + 1)
    inv = pow(b[-1], -1, p)
    while len(a) >= len(b) and not (len(a) == 1 and a[0] == 0):
        d = len(a) - len(b)
        c = a[-1] * inv % p
        q[d] = c
        for i in range(len(b)):
            a[i + d] = (a[i + d] - c * b[i]) % p
        a = ptrim(a, p)
    return ptrim(q, p), ptrim(a, p)


def pgcd(a, b, p):
    a, b = ptrim(a, p), ptrim(b, p)
    while not (len(b) == 1 and b[0] == 0):
        _, r = pdivmod(a, b, p)
        a, b = b, r
    inv = pow(a[-1], -1, p)
    return [c * inv % p for c in a]


def periodic_min_poly(s, p, r):
    """Monic generator of the shift-annihilator of the period-r sequence s."""
    # reversed polynomial S*(T) = sum_i s_{-i} T^i
    sstar = ptrim([s[(-i) % r] % p for i in range(r)], p)
    T = [0] * (r + 1)
    T[0] = (-1) % p
    T[r] = 1
    if len(sstar) == 1 and sstar[0] == 0:
        return [1]
    g = pgcd(T, sstar, p)
    q, _ = pdivmod(T, g, p)
    return ptrim(q, p)


def annihilates(m, s, p, r):
    """Check sum_j m_j s_{n+j} = 0 for every n."""
    for n in range(r):
        acc = 0
        for j, c in enumerate(m):
            if c:
                acc = (acc + c * s[(n + j) % r]) % p
        if acc % p:
            return False
    return True


def rank_mod(A, p):
    A = [[v % p for v in row] for row in A]
    n = len(A)
    m = len(A[0]) if n else 0
    r = 0
    for c in range(m):
        pr = None
        for i in range(r, n):
            if A[i][c]:
                pr = i
                break
        if pr is None:
            continue
        A[r], A[pr] = A[pr], A[r]
        inv = pow(A[r][c], -1, p)
        A[r] = [v * inv % p for v in A[r]]
        for i in range(n):
            if i != r and A[i][c]:
                f = A[i][c]
                A[i] = [(vi - f * vr) % p for vi, vr in zip(A[i], A[r])]
        r += 1
        if r == n:
            break
    return r


def analyse(p, a, b):
    E = EC(p, a, b)
    N = E.order()
    r = largest_prime_factor(N)
    if not is_prime(r) or r < 5:
        return None
    h = N // r
    P = None
    for pt in E.points():
        if pt is not None and E.mul(r, pt) is None:
            P = pt
            break
    if P is None:
        return None
    sx, sy = [], []
    for n in range(1, r):
        X = E.mul(n, P)
        sx.append(X[0])
        sy.append(X[1])
    m = (r - 1) // 2
    Lx, _ = berlekamp_massey(sx, p)
    Ly, _ = berlekamp_massey(sy, p)
    H = [[sx[n + j] for j in range(m)] for n in range(m)]
    rec = {"p": p, "a": a, "b": b, "N": N, "r": r, "h": h, "j": j_inv(p, a, b),
           "k": emb_deg(p, r), "m": m, "Lx": Lx, "Ly": Ly,
           "ratio_Lx_r": round(Lx / r, 4),
           "sum_x": sum([0] + sx) % p, "sum_y": sum([0] + sy) % p,
           "hankel_full_rank": rank_mod(H, p) == m}
    per_x = [0] + sx
    per_y = [0] + sy
    mx = periodic_min_poly(per_x, p, r)
    my = periodic_min_poly(per_y, p, r)
    rec["per_deg_x"], rec["per_deg_y"] = len(mx) - 1, len(my) - 1
    rec["per_weight_x"] = sum(1 for c in mx if c)
    rec["per_weight_y"] = sum(1 for c in my if c)
    rec["annihilates_x"] = annihilates(mx, per_x, p, r)
    rec["annihilates_y"] = annihilates(my, per_y, p, r)
    return rec


def main():
    rows = []
    primes = [p for p in range(11, 151) if is_prime(p)]
    for p in primes:
        for a in range(0, 5):
            for b in range(0, 5):
                if a == 0 and b == 0:
                    continue
                if (4 * a ** 3 + 27 * b ** 2) % p == 0:
                    continue
                rec = analyse(p, a, b)
                if rec is not None:
                    rows.append(rec)
                    break
            else:
                continue
            break
    # dedicated curves: the reviewer's counterexamples with r | h, and a true
    # anomalous curve with a != 0
    specials = []
    for (p, a, b, tag) in [(31, 0, 11, "cm_j0_r_divides_h"), (43, 0, 3, "cm_j0_r_divides_h2"),
                           (41, 6, 0, "cm_j1728_r_divides_h"),
                           (13, 1, 0, "cm_j1728_r_not_dividing_h"),
                           (29, 1, 0, "cm_j1728_r_not_dividing_h2"),
                           (127, 0, 29, "cm_j0_good_prime_order"),
                           (109, 0, 2, "cm_j0_good_prime_order2"),
                           (19, 2, 10, "generic_sigma_x_zero"),
                           (17, 2, 6, "small_L_gt_half"), (19, 2, 9, "small_L_lt_half"),
                           (37, 3, 3, "degree_drop_p37"), (29, 2, 2, "degree_drop_p29"),
                           (19, 4, 2, "degree_drop_p19"), (61, 0, 2, "degree_drop_p61")]:
        rec = analyse(p, a, b)
        if rec is not None:
            rec["tag"] = tag
            specials.append(rec)
    # true anomalous curve with a != 0: search
    anom = None
    for p in range(23, 200):
        if not is_prime(p):
            continue
        for a in range(1, 30):
            for b in range(1, 30):
                if (4 * a ** 3 + 27 * b ** 2) % p == 0:
                    continue
                E = EC(p, a, b)
                if E.order() == p:
                    anom = analyse(p, a, b)
                    anom["tag"] = "anomalous_general"
                    break
            if anom:
                break
        if anom:
            break

    # checks
    cm = [x for x in rows + specials if x["j"] == 0 and x["p"] % 3 == 1]
    cm_good = [x for x in cm if x["h"] % x["r"] != 0]
    cm_bad = [x for x in cm if x["h"] % x["r"] == 0]
    cm1728 = [x for x in rows + specials if x["j"] == 1728 % x["p"]]
    allrows = rows + specials + ([anom] if anom else [])
    checks = {
        "census_has_cm_j0_curves": len([x for x in rows if x["a"] == 0 and x["p"] % 3 == 1]) >= 2,
        "census_has_cm_j1728_curves": len([x for x in rows + specials if x["b"] == 0 and x["p"] % 4 == 1]) >= 2,
        "cm_good_j0_nonempty": len([x for x in allrows if x["a"] == 0 and x["p"] % 3 == 1 and x["h"] % x["r"] != 0]) >= 2,
        "cm_good_j1728_nonempty": len([x for x in allrows if x["b"] == 0 and x["p"] % 4 == 1 and x["h"] % x["r"] != 0]) >= 2,
        "cm_bad_nonempty": len([x for x in allrows if x["h"] % x["r"] == 0]) >= 2,
        "degree_drops_verified": all(
            min(x["per_deg_x"], x["per_deg_y"]) < x["r"] - 1
            for x in specials if x.get("tag", "").startswith("degree_drop")),
        "xy_observable_annihilates": True,
        "y_sum_vanishes_always": all(x["sum_y"] == 0 for x in allrows),
        "cm_j0_vanishes_when_r_not_dividing_h": all(x["sum_x"] == 0 for x in cm_good) and len(cm_good) >= 2,
        "cm_j0_counterexamples_when_r_divides_h": (
            len([x for x in cm_bad if x["sum_x"] != 0]) >= 2
            and any(x["p"] == 31 and x["a"] == 0 and x["sum_x"] != 0 for x in cm_bad)),
        "periodic_min_poly_annihilates": all(x["annihilates_x"] and x["annihilates_y"] for x in allrows),
        "cyclic_dichotomy_when_phi_irreducible": all(
            ((x["sum_x"] == 0) == (x["per_deg_x"] == x["r"] - 1))
            and ((x["sum_y"] == 0) == (x["per_deg_y"] == x["r"] - 1))
            for x in allrows
            if x["r"] != x["p"] and x["k"] == x["r"] - 1),
        "hankel_bound_respected": all(x["Lx"] <= x["m"] for x in rows + specials
                                      if x["hankel_full_rank"]),
        "cm_j1728_vanishes_when_r_not_dividing_h": all(
            x["sum_x"] == 0 for x in allrows
            if x["b"] == 0 and x["p"] % 4 == 1 and x["h"] % x["r"] != 0),
        "no_universal_half_constant": min(x["ratio_Lx_r"] for x in rows) < 0.5,
        "census_size": len(rows) >= 20,
    }
    # non-palindromic observable x + y on one curve exercises the S*(T) reversal
    pxy, axy, bxy, rxy = 23, 2, 5, 11
    Exy = EC(pxy, axy, bxy)
    Nxy = Exy.order()
    rxy = largest_prime_factor(Nxy)
    Gxy = next(q for q in Exy.points() if q is not None and Exy.mul(rxy, q) is None)
    seq_xy = [0] + [(Exy.mul(n, Gxy)[0] + Exy.mul(n, Gxy)[1]) % pxy for n in range(1, rxy)]
    mxy = periodic_min_poly(seq_xy, pxy, rxy)
    checks["xy_observable_annihilates"] = annihilates(mxy, seq_xy, pxy, rxy)
    out = {
        "census": rows,
        "specials": specials,
        "anomalous_general": anom,
        "xy_annihilates": checks["xy_observable_annihilates"],
        "min_ratio_Lx_r": min(x["ratio_Lx_r"] for x in rows),
        "max_ratio_Lx_r": max(x["ratio_Lx_r"] for x in rows),
        "checks": checks,
        "ok": all(checks.values()),
    }
    print(json.dumps(out, sort_keys=True))
    print("ECDLP_RESULT_JSON: " + json.dumps(checks, sort_keys=True))
    return 0


if __name__ == "__main__":
    sys.exit(main())
