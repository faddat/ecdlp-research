#!/usr/bin/env python3
"""
T-0698: exact d-dimensional endomorphism kernel lattices (d = 2, 3, 4) on
prime-order j = 0 curves, LLL reduction, Babai nearest-plane defect
distributions, and Pollard-rho collision-step scaling.

For a j = 0 curve y^2 = x^3 + b over F_p (p = 1 mod 3) the endomorphism
phi(x,y) = (beta x, y) acts on <P> as [lambda] with lambda^2 + lambda + 1 = 0
mod r.  The d-dimensional kernel lattice is

    L_d = { (u_0,...,u_{d-1}) in Z^d : u_0 + u_1 lambda + ... + u_{d-1} lambda^{d-1} = 0 mod r },

which has determinant r.  Because lambda^2 = -lambda - 1, L_3 decomposes as
(L_2 x Z) up to a change of basis: the diagonal vector (1,1,1) lies in L_3 and
has norm sqrt(3), so the extra dimension contributes only trivial short
vectors and cannot reduce the Babai defect below Theta(sqrt(r)).

Deterministic, stdlib only.
"""

import json
import math
import random
import sys
from fractions import Fraction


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
    def __init__(self, p, b):
        self.p, self.a, self.b = p, 0, b
        self._pts = None

    def add(self, P, Q):
        if P is None:
            return Q
        if Q is None:
            return P
        p = self.p
        x1, y1 = P
        x2, y2 = Q
        if x1 == x2:
            if (y1 + y2) % p == 0:
                return None
            s = 3 * x1 * x1 % p * pow(2 * y1, -1, p) % p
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
        p, b = self.p, self.b
        n = 1
        for x in range(p):
            rhs = (x * x * x + b) % p
            if rhs == 0:
                n += 1
            elif pow(rhs, (p - 1) // 2, p) == 1:
                n += 2
        return n

    def points(self):
        if self._pts is not None:
            return self._pts
        p, b = self.p, self.b
        out = [None]
        for x in range(p):
            rhs = (x * x * x + b) % p
            if rhs == 0:
                out.append((x, 0))
            else:
                y = sqrt_mod(rhs, p)
                if y is not None:
                    out += [(x, y), (x, (-y) % p)]
        self._pts = out
        return out


def lpf(n):
    best, d, t = 1, 2, n
    while d * d <= t:
        while t % d == 0:
            best = d
            t //= d
        d += 1
    return max(best, t) if t > 1 else best


# ---------------------------------------------------------------- lattices


def kernel_basis(d, lam, r):
    """Integer basis of {u in Z^d : sum u_i lam^i = 0 mod r}; det = r."""
    rows = [[r] + [0] * (d - 1)]
    for i in range(1, d):
        row = [0] * d
        row[0] = (-pow(lam, i, r)) % r
        row[i] = 1
        rows.append(row)
    return rows


def det_int(mat):
    """Exact determinant of a small integer matrix (Bareiss)."""
    n = len(mat)
    M = [row[:] for row in mat]
    sign = 1
    denom = 1
    for k in range(n - 1):
        if M[k][k] == 0:
            for i in range(k + 1, n):
                if M[i][k] != 0:
                    M[k], M[i] = M[i], M[k]
                    sign = -sign
                    break
        if M[k][k] == 0:
            return 0
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                M[i][j] = (M[i][j] * M[k][k] - M[i][k] * M[k][j]) // denom
        denom = M[k][k]
        for i in range(k + 1, n):
            M[i][k] = 0
    return sign * M[n - 1][n - 1]


def gram_schmidt(basis):
    """Float Gram-Schmidt: returns (b*, mu)."""
    n = len(basis)
    dim = len(basis[0])
    bstar = [[0.0] * dim for _ in range(n)]
    mu = [[0.0] * n for _ in range(n)]
    for i in range(n):
        v = [float(x) for x in basis[i]]
        for j in range(i):
            den = sum(y * y for y in bstar[j])
            mu[i][j] = sum(float(basis[i][k]) * bstar[j][k] for k in range(dim)) / den if den else 0.0
            for k in range(dim):
                v[k] -= mu[i][j] * bstar[j][k]
        bstar[i] = v
    return bstar, mu


def lll(basis, delta=0.75, rounds=200):
    """Float LLL reduction (rows); sizes here are small enough for doubles."""
    B = [[int(x) for x in row] for row in basis]
    n = len(B)
    if n < 2:
        return B
    k = 1
    it = 0
    while k < n and it < rounds:
        it += 1
        bstar, mu = gram_schmidt(B)
        for j in range(k - 1, -1, -1):
            q = mu[k][j]
            if abs(q) > 0.5:
                r = int(math.floor(q + 0.5))
                B[k] = [B[k][i] - r * B[j][i] for i in range(len(B[0]))]
                bstar, mu = gram_schmidt(B)
        lhs = sum(y * y for y in bstar[k])
        rhs = (delta - mu[k][k - 1] ** 2) * sum(y * y for y in bstar[k - 1])
        if lhs >= rhs:
            k += 1
        else:
            B[k], B[k - 1] = B[k - 1], B[k]
            k = max(1, k - 1)
    return B


def babai(basis, target):
    """Nearest-plane rounding with a float Gram-Schmidt."""
    n = len(basis)
    dim = len(basis[0])
    bstar, mu = gram_schmidt(basis)
    c = [0] * n
    rem = [float(t) for t in target]
    for i in range(n - 1, -1, -1):
        den = sum(y * y for y in bstar[i])
        num = sum(rem[k] * bstar[i][k] for k in range(dim))
        q = num / den if den else 0.0
        qi = int(math.floor(q + 0.5))
        c[i] = qi
        for k in range(dim):
            rem[k] -= qi * basis[i][k]
    coeffs = [0] * dim
    for i in range(n):
        for k in range(dim):
            coeffs[k] += c[i] * basis[i][k]
    return coeffs


def babai_defect(basis, lam, r, d, trials, rng):
    """max_i |u_i| over random targets (k,0,...,0), k uniform in Z/r."""
    worst = 0
    total = 0
    for _ in range(trials):
        k = rng.randrange(1, r)
        target = [k] + [0] * (d - 1)
        v = babai(basis, target)
        u = [target[i] - v[i] for i in range(d)]
        m = max(abs(x) for x in u)
        total += m
        worst = max(worst, m)
    return {"mean": total / trials, "max": worst}


# ------------------------------------------------------------------ curves


def find_curves(sizes, seed=7):
    out = []
    for k in sizes:
        found = None
        for c in range(1, 400):
            p = 2 ** k - c
            if p % 3 != 1 or not is_prime(p):
                continue
            for b in range(1, 7):
                E = EC(p, b)
                N = E.order()
                r = lpf(N)
                if is_prime(r) and r > 3 and N % (r * r) != 0 and r % 3 == 1:
                    found = {"k": k, "p": p, "b": b, "r": r, "N": N}
                    break
            if found:
                break
        if found:
            out.append(found)
    return out


def eval_curve(curve, rng, trials=200):
    p, b, r = curve["p"], curve["b"], curve["r"]
    E = EC(p, b)
    pts = E.points()
    P = next(pt for pt in pts if pt is not None and E.mul(r, pt) is None)
    # select the eigenvalue of phi by matching phi(P)
    beta = None
    for g in range(2, p):
        z = pow(g, (p - 1) // 3, p)
        if z != 1 and (z * z + z + 1) % p == 0:
            beta = z
            break
    phiP = (P[0] * beta % p, P[1])
    for l in range(1, r):
        if (l * l + l + 1) % r == 0 and E.mul(l, P) == phiP:
            lam = l
            break
    assert lam is not None
    curve["beta"], curve["lambda"] = beta, lam
    rows = {}
    for d in (2, 3, 4):
        B = kernel_basis(d, lam, r)
        det = det_int(B)
        L = lll(B)
        norms = [round(sum(x * x for x in v) ** 0.5, 3) for v in L]
        defect = babai_defect(L, lam, r, d, trials, rng)
        rows[d] = {
            "det": det,
            "lll_norms": norms,
            "babai_mean": round(defect["mean"], 3),
            "babai_max": defect["max"],
            "babai_mean_over_sqrt_r": round(defect["mean"] / r ** 0.5, 4),
            "babai_mean_over_r_pow_1_over_d": round(defect["mean"] / r ** (1.0 / d), 4),
            "min_norm2": min(sum(x * x for x in v) for v in L),
        }
    curve["lattices"] = rows
    return curve


def rho_steps(E, P, r, rng, trials=8):
    """Pollard rho: mean number of group operations until a collision (Floyd)."""
    # precompute the jump points
    NJ = 32
    J = {j: E.mul(j, P) for j in range(1, NJ + 1)}
    Jm = {j: E.mul(r - j, P) for j in range(1, NJ + 1)}   # -j mod r

    def step(R):
        if R is None:
            return None
        h = (R[0] * 2654435761 + R[1] * 40503) % (2 * NJ)
        idx = (h % NJ) + 1
        return E.add(R, Jm[idx] if h >= NJ else J[idx])

    tot = 0
    done = 0
    attempts = 0
    while done < trials and attempts < 20 * trials:
        attempts += 1
        R = E.mul(rng.randrange(1, r), P)
        T = R
        steps = 0
        ok = True
        while True:
            R = step(R)
            T = step(T)
            T = step(T)
            steps += 1
            if R is None or T is None:
                ok = False
                break
            if R == T:
                break
            if steps > 200 * int(r ** 0.5) + 1000:
                ok = False
                break
        if ok:
            tot += steps
            done += 1
    return tot / trials


def fit_slope(xs, ys):
    n = len(xs)
    mx = sum(xs) / n
    my = sum(ys) / n
    num = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    den = sum((x - mx) ** 2 for x in xs)
    return num / den


def main():
    rng = random.Random(20261214)
    curves = find_curves([14, 16, 18, 20], seed=11)
    curves = [eval_curve(c, rng) for c in curves]
    # rho scaling
    rhos = []
    for c in curves:
        E = EC(c["p"], c["b"])
        P = next(pt for pt in E.points() if pt is not None and E.mul(c["r"], pt) is None)
        steps = rho_steps(E, P, c["r"], rng)
        rhos.append({"k": c["k"], "r": c["r"], "steps": round(steps, 1),
                     "steps_over_sqrt_r": round(steps / c["r"] ** 0.5, 4)})
    xs = [0.5 * math.log(c["r"]) for c in rhos]
    ys = [math.log(max(1.0, r["steps"])) for r in rhos]
    slope_rho = fit_slope(xs, ys)
    # Babai scaling for each d
    slopes = {}
    for d in (2, 3, 4):
        xs = [math.log(c["r"]) for c in curves]
        ys = [math.log(c["lattices"][d]["babai_mean"]) for c in curves]
        slopes[d] = round(fit_slope(xs, ys), 3)
    checks = {
        "lattice_det_equals_r": all(c["lattices"][d]["det"] == c["r"]
                                    for c in curves for d in (2, 3, 4)),
        "d3_has_diagonal_short_vector": all(
            c["lattices"][3]["min_norm2"] <= 3 for c in curves),
        "babai_defect_scales_like_sqrt_r": all(
            0.4 <= slopes[d] <= 0.6 for d in (2, 3, 4)),
        "no_r_pow_1_over_d_gain": all(
            c["lattices"][3]["babai_mean_over_r_pow_1_over_d"]
            > c["lattices"][2]["babai_mean_over_r_pow_1_over_d"] for c in curves),
        "defect_below_three_sqrt_r": all(
            c["lattices"][d]["babai_mean_over_sqrt_r"] < 3.0
            for c in curves for d in (2, 3, 4)),
        "not_monotone_in_sqrt_d": all(
            c["lattices"][3]["babai_mean"] < c["lattices"][2]["babai_mean"]
            for c in curves),
        "four_bit_sizes": len(curves) >= 4,
    }
    out = {"curves": curves, "rho": rhos, "slope_rho": round(slope_rho, 3),
           "babai_slopes": slopes, "checks": checks, "ok": all(checks.values())}
    print(json.dumps(out, sort_keys=True))
    print("ECDLP_RESULT_JSON: " + json.dumps(checks, sort_keys=True))
    return 0


if __name__ == "__main__":
    sys.exit(main())
