#!/usr/bin/env python3
"""
Exact linear-complexity profile of prime-field ECDLP coordinate sequences.

For each curve: the period-r minimal annihilating polynomial of s_n = f([n]P)
(degree and Hamming weight), the truncated Berlekamp-Massey complexity on the
segment n = 1..r-1, the Hankel invertibility certificate for L <= (r-1)/2,
and the subgroup sums used by the vanishing lemmas.

Deterministic, stdlib only.
"""

import json
import sys


def is_prime(n):
    if n < 2:
        return False
    d = 2
    while d * d <= n:
        if n % d == 0:
            return False
        d += 1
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
        b = pow(c, 1 << (m - i - 1), p)
        c = b * b % p
        t = t * c % p
        m = i
        r = r * b % p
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
        p = self.p
        n = 1
        for x in range(p):
            rhs = (x * x * x + self.a * x + self.b) % p
            if rhs == 0:
                n += 1
            elif pow(rhs, (p - 1) // 2, p) == 1:
                n += 2
        return n

    def points(self):
        p = self.p
        out = [None]
        for x in range(p):
            rhs = (x * x * x + self.a * x + self.b) % p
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


def pmul(a, b, p):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    out[i + j] = (out[i + j] + x * y) % p
    return ptrim(out, p)


def pdivmod(a, b, p):
    a = ptrim(a, p)
    b = ptrim(b, p)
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
    a = ptrim(a, p)
    b = ptrim(b, p)
    while not (len(b) == 1 and b[0] == 0):
        _, r = pdivmod(a, b, p)
        a, b = b, r
    inv = pow(a[-1], -1, p)
    return [c * inv % p for c in a]


def periodic_min_poly(s, p, r):
    """Minimal annihilating polynomial of the period-r sequence s."""
    S = ptrim([s[i] % p for i in range(r)], p)
    T = [0] * (r + 1)
    T[0] = (-1) % p
    T[r] = 1
    g = pgcd(T, S if not (len(S) == 1 and S[0] == 0) else T, p)
    q, _ = pdivmod(T, g, p)
    return ptrim(q, p)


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


CURVES = [
    ("general_h1_r_gt_p", 211, 1, 1),
    ("general_h1_r_lt_p", 197, 1, 22),
    ("general_h2", 199, 1, 1),
    ("general_h3", 101, 1, 3),
    ("anomalous_general", 61, 3, 5),
    ("anomalous_j0", 61, 0, 2),
    ("j0_cm_prime", 127, 0, 29),
    ("j0_cm_r_lt_p", 109, 0, 2),
    ("j1728_ordinary", 101, 2, 0),
    ("supersingular_k2", 131, 1, 0),
    ("mov_k1", 157, 1, 10),
    ("mov_k2_ordinary", 41, 1, 1),
]


def analyse(name, p, a, b):
    E = EC(p, a, b)
    N = E.order()
    r = largest_prime_factor(N)
    h = N // r
    k = emb_deg(p, r)
    P = None
    for pt in E.points():
        if pt is not None and E.mul(r, pt) is None:
            P = pt
            break
    assert P is not None
    pts = {n: E.mul(n, P) for n in range(r + 1)}
    sx = [pts[n][0] for n in range(1, r)]
    sy = [pts[n][1] for n in range(1, r)]
    sq = [v * v % p for v in sx]
    sm = [(pts[n][0] + pts[n][1]) % p for n in range(1, r)]
    m = (r - 1) // 2
    rec = {"name": name, "p": p, "a": a, "b": b, "N": N, "r": r, "h": h,
           "k": k, "j": j_inv(p, a, b), "m": m}

    Lx, _ = berlekamp_massey(sx, p)
    Ly, _ = berlekamp_massey(sy, p)
    Lq, _ = berlekamp_massey(sq, p)
    Lm, _ = berlekamp_massey(sm, p)
    rec.update({"L_x": Lx, "L_y": Ly, "L_x2": Lq, "L_x_plus_y": Lm,
                "half": m, "all_equal_half": Lx == Ly == Lq == Lm == m})

    # Hankel certificate: m x m matrix H[n][j] = s_{n+1+j} (n,j = 0..m-1)
    H = [[sx[n + j] for j in range(m)] for n in range(m)]
    rec["hankel_full_rank"] = rank_mod(H, p) == m

    # subgroup sums
    ssum_x = 0
    ssum_y = 0
    per_x = [0] + sx
    per_y = [0] + sy
    ssum_x = sum(per_x) % p
    ssum_y = sum(per_y) % p
    rec["sum_x"] = ssum_x
    rec["sum_y"] = ssum_y

    # Phi_r(T) = 1 + T + ... + T^{r-1}
    phi_r = [1] * r
    for tag, per in (("x", per_x), ("y", per_y)):
        mp = periodic_min_poly(per, p, r)
        rec[f"per_deg_{tag}"] = len(mp) - 1
        rec[f"per_weight_{tag}"] = sum(1 for c in mp if c % p)
        # theorem checks: sum == 0  =>  m | Phi_r ;  sum != 0  =>  (T-1) | m
        if tag == "x":
            sm_ = ssum_x
        else:
            sm_ = ssum_y
        if sm_ == 0:
            _, rem = pdivmod(phi_r, mp, p)
            rec[f"divides_phi_{tag}"] = (len(rem) == 1 and rem[0] == 0)
        else:
            _, rem = pdivmod(mp, [(-1) % p, 1], p)
            rec[f"div_by_Tm1_{tag}"] = (len(rem) == 1 and rem[0] == 0)

    # exhaustive Hankel certificate for every even prefix length (small r only)
    if r <= 61:
        singular = []
        for n in range(1, m + 1):
            Hn = [[sx[i + j] for j in range(n)] for i in range(n)]
            if rank_mod(Hn, p) != n:
                singular.append(n)
        rec["prefix_hankel_singular_n"] = singular

    # prefix complexity growth
    prof = []
    for n in (8, 16, 32, 64, 128):
        if n <= r - 1:
            ln, _ = berlekamp_massey(sx[:n], p)
            prof.append([n, ln])
    rec["prefix_profile_x"] = prof
    return rec


def main():
    out = []
    for (name, p, a, b) in CURVES:
        out.append(analyse(name, p, a, b))
    checks = {
        "truncated_x_equals_half": all(x["L_x"] == x["m"] for x in out),
        "truncated_prefix_equals_half": all(
            n == 2 * L for x in out for (n, L) in x["prefix_profile_x"]),
        "hankel_certificates_full_rank": all(x["hankel_full_rank"] for x in out),
        "y_sum_vanishes": all(x["sum_y"] == 0 for x in out),
        "cm_x_sum_vanishes": all(x["sum_x"] == 0 for x in out
                                 if x["name"].startswith(("j0", "j1728"))
                                 and x["j"] in (0, 1728 % x["p"])),
        "divides_phi_when_sum_zero": all(
            x.get("divides_phi_x", True) and x.get("divides_phi_y", True) for x in out),
        "div_by_T_minus_1_when_sum_nonzero": all(
            x.get("div_by_Tm1_x", True) and x.get("div_by_Tm1_y", True) for x in out),
        "periodic_degree_dichotomy": all(
            ((x["sum_x"] == 0) == (x["per_deg_x"] == x["r"] - 1)) or x["r"] == x["p"]
            for x in out),
    }
    result = {"curves": out, "checks": checks, "ok": all(checks.values())}
    print(json.dumps(result, sort_keys=True))
    print("ECDLP_RESULT_JSON: " + json.dumps(checks, sort_keys=True))
    return 0


if __name__ == "__main__":
    sys.exit(main())
