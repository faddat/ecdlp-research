#!/usr/bin/env python3
"""
T-0696: census of the cyclic (shift-annihilator) minimal polynomial of ECDLP
coordinate sequences.

For primes p <= 2000, small coefficients (a,b), curves with largest prime
factor r of #E in [7,150], the script computes the monic shift-annihilator
m_x, m_y of the period-r sequences s_n = x([n]P), y([n]P) using the reversed
generating polynomial S*(T) = sum_i s_{-i} T^i (the correction of S-01019),
verifies by direct convolution that m annihilates the sequence, and classifies
m as Phi_r (degree r-1, weight r), T^r - 1 (degree r, weight 2), or a proper
factor of T^r - 1.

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
    m, c, t, r = s, pow(z, q, p), pow(a, q, p), pow(a, (q + 1) // 2, p)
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


def lpf(n):
    best, d, t = 1, 2, n
    while d * d <= t:
        while t % d == 0:
            best = d
            t //= d
        d += 1
    return max(best, t) if t > 1 else best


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


# polynomial helpers over F_p (coefficients ascending)


def ptrim(f, p):
    f = [c % p for c in f]
    while len(f) > 1 and f[-1] == 0:
        f.pop()
    return f


def pdivmod(a, b, p):
    a, b = ptrim(a, p), ptrim(b, p)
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
    sstar = ptrim([s[(-i) % r] % p for i in range(r)], p)
    T = [0] * (r + 1)
    T[0] = (-1) % p
    T[r] = 1
    if len(sstar) == 1 and sstar[0] == 0:
        return ptrim(T, p)
    g = pgcd(T, sstar, p)
    q, _ = pdivmod(T, g, p)
    return ptrim(q, p)


def annihilates(m, s, p, r):
    for n in range(r):
        acc = 0
        for j, c in enumerate(m):
            if c:
                acc = (acc + c * s[(n + j) % r]) % p
        if acc:
            return False
    return True


def classify(m, p, r):
    deg = len(m) - 1
    w = sum(1 for c in m if c)
    if deg == r:
        return "T_r_minus_1", deg, w
    if deg == r - 1 and w == r:
        return "Phi_r", deg, w
    return "proper_factor", deg, w


def analyse(p, a, b):
    E = EC(p, a, b)
    N = E.order()
    r = lpf(N)
    if not is_prime(r) or r < 7 or r > 150:
        return None
    h = N // r
    P = None
    for pt in E.points():
        if pt is not None and E.mul(r, pt) is None:
            P = pt
            break
    if P is None:
        return None
    sx = [E.mul(n, P)[0] for n in range(1, r)]
    sy = [E.mul(n, P)[1] for n in range(1, r)]
    per_x, per_y = [0] + sx, [0] + sy
    mx = periodic_min_poly(per_x, p, r)
    my = periodic_min_poly(per_y, p, r)
    cx, dx, wx = classify(mx, p, r)
    cy, dy, wy = classify(my, p, r)
    return {
        "p": p, "a": a, "b": b, "N": N, "r": r, "h": h, "k": emb_deg(p, r),
        "sum_x": sum(per_x) % p, "sum_y": sum(per_y) % p,
        "class_x": cx, "deg_x": dx, "weight_x": wx,
        "class_y": cy, "deg_y": dy, "weight_y": wy,
        "ann_x": annihilates(mx, per_x, p, r),
        "ann_y": annihilates(my, per_y, p, r),
    }


def main():
    rows = []
    for p in range(11, 2001):
        if not is_prime(p):
            continue
        got = 0
        for a in range(0, 6):
            for b in range(0, 5):
                if (4 * a ** 3 + 27 * b ** 2) % p == 0:
                    continue
                rec = analyse(p, a, b)
                if rec is not None:
                    rows.append(rec)
                    got += 1
                    break
            if got >= 2:
                break
    counts = {}
    for x in rows:
        counts[x["class_x"]] = counts.get(x["class_x"], 0) + 1
        counts[x["class_y"]] = counts.get(x["class_y"], 0) + 1
    mkup = [x for x in rows if x["k"] == x["r"] - 1 and x["r"] != x["p"]]
    other = [x for x in rows if x["k"] != x["r"] - 1 and x["r"] != x["p"]]
    anom = [x for x in rows if x["r"] == x["p"]]
    checks = {
        "at_least_300_curves": len(rows) >= 300,
        "all_annihilate": all(x["ann_x"] and x["ann_y"] for x in rows),
        "irreducible_case_dichotomy": all(
            (x["class_x"] in ("Phi_r", "T_r_minus_1")) and
            (x["class_y"] in ("Phi_r", "T_r_minus_1")) for x in mkup),
        "proper_factors_exist_when_reducible": any(
            x["class_x"] == "proper_factor" or x["class_y"] == "proper_factor"
            for x in other),
        "anomalous_reported": len(anom) >= 1,
    }
    out = {
        "count": len(rows),
        "r_range": [min(x["r"] for x in rows), max(x["r"] for x in rows)],
        "class_counts": counts,
        "min_deg_x": min(x["deg_x"] for x in rows),
        "min_deg_curve": [x for x in rows if x["deg_x"] == min(y["deg_x"] for y in rows)][:3],
        "k_equals_rm1_count": len(mkup),
        "other_count": len(other),
        "anomalous": anom[:5],
        "k_table": sorted({(x["k"], x["class_x"]) for x in rows})[:40],
        "checks": checks,
        "ok": all(checks.values()),
    }
    print(json.dumps(out, sort_keys=True))
    print("ECDLP_RESULT_JSON: " + json.dumps(checks, sort_keys=True))
    return 0


if __name__ == "__main__":
    sys.exit(main())
