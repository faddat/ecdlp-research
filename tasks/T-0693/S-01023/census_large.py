#!/usr/bin/env python3
"""
T-0693: large exact census of the truncated Berlekamp-Massey complexity
L_{r-1}(x) of ECDLP x-coordinate sequences.

For each prime p <= 2000 and small coefficients (a, b), enumerate
E : y^2 = x^3 + a x + b over F_p, count points exactly, keep curves whose
largest prime factor r of #E satisfies 7 <= r <= 400, and compute the exact
linear complexity of s_n = x([n]P), n = 1..r-1.

Reports the infimum / supremum of L_{r-1}(x)/r, checks the S-00969 bound
L >= ceil((r-3)/3) on every curve, the curves with L > (r-1)/2 and the
singular-Hankel curves, and the CM vanishing lemma (sigma_x = 0 for
F_p-rational CM j = 0 / j = 1728 curves with r not dividing h).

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


def j_inv(p, a, b):
    num = 1728 * 4 * pow(a, 3, p) % p
    den = (4 * pow(a, 3, p) + 27 * pow(b, 2, p)) % p
    return num * pow(den, -1, p) % p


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
    return L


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


def analyse(p, a, b, hankel_limit=120):
    E = EC(p, a, b)
    N = E.order()
    r = lpf(N)
    if not is_prime(r) or r < 7 or r > 400:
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
    L = berlekamp_massey(sx, p)
    m = (r - 1) // 2
    rec = {"p": p, "a": a, "b": b, "N": N, "r": r, "h": h, "j": j_inv(p, a, b),
           "L": L, "ratio": round(L / r, 4), "sum_x": sum([0] + sx) % p,
           "s00969_bound": -(-(r - 3) // 3), "exceeds_half": L > m}
    if r <= hankel_limit:
        H = [[sx[n + j] for j in range(m)] for n in range(m)]
        rec["hankel_full_rank"] = rank_mod(H, p) == m
    return rec


def main():
    rows = []
    for p in range(11, 2001):
        if not is_prime(p):
            continue
        got = 0
        for a in range(0, 6):
            for b in range(0, 6):
                if (4 * a ** 3 + 27 * b ** 2) % p == 0:
                    continue
                rec = analyse(p, a, b)
                if rec is not None:
                    rows.append(rec)
                    got += 1
                    break
            if got >= 2:
                break
    # CM vanishing analysis: the automorphism must be F_p-rational:
    # j = 0 needs a = 0 and p = 1 mod 3; j = 1728 needs b = 0 and p = 1 mod 4.
    cm = [x for x in rows if (x["a"] == 0 and x["p"] % 3 == 1)
          or (x["b"] == 0 and x["p"] % 4 == 1)]
    cm_good = [x for x in cm if x["h"] % x["r"] != 0]
    cm_bad = [x for x in cm if x["h"] % x["r"] == 0]
    ratios = sorted(x["ratio"] for x in rows)
    checks = {
        "at_least_150_curves": len(rows) >= 150,
        "s00969_bound_holds": all(x["L"] >= x["s00969_bound"] for x in rows),
        "cm_vanishing_when_r_not_dividing_h": all(x["sum_x"] == 0 for x in cm_good),
        "cm_failures_recorded_when_r_divides_h": len(cm_bad) > 0,
        "r_range_spans": max(x["r"] for x in rows) >= 300,
    }
    out = {
        "curves": rows,
        "count": len(rows),
        "r_range": [min(x["r"] for x in rows), max(x["r"] for x in rows)],
        "min_ratio": ratios[0],
        "max_ratio": ratios[-1],
        "min_ratio_curves": [x for x in rows if x["ratio"] == ratios[0]][:5],
        "max_ratio_curves": [x for x in rows if x["ratio"] == ratios[-1]][:5],
        "exceeding_half": [x for x in rows if x["exceeds_half"]],
        "singular_hankel": [x for x in rows if x.get("hankel_full_rank") is False],
        "cm_good_count": len(cm_good),
        "cm_bad_count": len(cm_bad),
        "cm_bad_nonvanishing": [x for x in cm_bad if x["sum_x"] != 0],
        "checks": checks,
        "ok": all(checks.values()),
    }
    print(json.dumps(out, sort_keys=True))
    print("ECDLP_RESULT_JSON: " + json.dumps(checks, sort_keys=True))
    return 0


if __name__ == "__main__":
    sys.exit(main())
