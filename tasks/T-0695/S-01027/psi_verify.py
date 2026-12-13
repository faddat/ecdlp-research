#!/usr/bin/env python3
"""
T-0695: exact verification of psi = [mu] with mu^2 = -3 mod r on prime-order
j = 0 curves y^2 = x^3 + b (a = 0, p = 1 mod 3, #E = r prime), and of the
single-path structure of the F_p-rational psi-preimage tree.

psi = phi - phi^2 = 2 phi + 1, where phi(x, y) = (beta x, y).  On
E(F_p) = <P> (r prime, h = 1), phi acts as [lambda] with lambda^2 + lambda + 1
= 0 mod r, so psi acts as [mu], mu = 2 lambda + 1, mu^2 = -3 mod r.

Checks per curve:
  (1) phi(P) = [lambda]P and psi(P) = [mu]P, where mu is derived TWICE:
      once as the discrete log of psi(P) base P, once as 2 lambda + 1;
  (2) mu^2 = -3 mod r;
  (3) psi is a bijection on E(F_p);
  (4) for every Q the F_p-rational preimage set of Q under psi^m has exactly
      one element for m = 1..5 (a path, not a 3-ary tree).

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
    def __init__(self, p, b):
        self.p, self.a, self.b = p, 0, b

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

    def neg(self, P):
        if P is None:
            return None
        return (P[0], (-P[1]) % self.p)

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
        return out


def cube_root(p):
    for g in range(2, p):
        beta = pow(g, (p - 1) // 3, p)
        if beta != 1 and (beta * beta + beta + 1) % p == 0:
            return beta
    return None


def phi(P, beta, p):
    if P is None:
        return None
    return (P[0] * beta % p, P[1])


def psi(P, beta, p, E):
    if P is None:
        return None
    a1 = phi(P, beta, p)
    a2 = phi(phi(P, beta, p), beta, p)
    return E.add(a1, E.neg(a2))


def dlog(E, P, Q, r):
    """Brute-force discrete log of Q base P over the cycle <P> (r small)."""
    if Q is None:
        return None
    cur = None
    for n in range(r):
        if cur == Q:
            return n
        cur = E.add(cur, P)
    return None


def find_curves(limit=8, pmax=400):
    """Prime-order j = 0 curves y^2 = x^3 + b with p = 1 mod 3, #E = r prime."""
    out = []
    seen_r = set()
    for p in range(13, pmax):
        if not is_prime(p) or p % 3 != 1:
            continue
        for b in range(1, 80):
            E = EC(p, b)
            N = E.order()
            if is_prime(N) and N not in seen_r:
                out.append((p, b, N))
                seen_r.add(N)
                break
        if len(out) >= limit:
            break
    return out


def analyse(p, b, r):
    E = EC(p, b)
    assert E.order() == r, "curve order mismatch"
    pts = E.points()
    assert len(pts) == r
    P = None
    for pt in pts:
        if pt is not None:
            P = pt
            break
    beta = cube_root(p)
    assert beta is not None
    # lambda: eigenvalue of phi; the two roots of x^2 + x + 1 mod r are
    # candidates, and the one matching the action of phi on <P> is selected.
    cands = [l for l in range(1, r) if (l * l + l + 1) % r == 0]
    assert cands, "no cube root of unity mod r"
    phiP0 = phi(P, beta, p)
    lam = None
    for l in cands:
        if E.mul(l, P) == phiP0:
            lam = l
            break
    assert lam is not None, "no eigenvalue of phi in <P>"
    # (1) phi(P) = [lambda]P ; psi(P) = [mu]P with mu derived twice
    phiP = phi(P, beta, p)
    lam_check = lam_check = E.mul(lam, P) == phiP
    psiP = psi(P, beta, p, E)
    mu1 = dlog(E, P, psiP, r)          # from the discrete log of psi(P)
    mu2 = (2 * lam + 1) % r            # from 2 lambda + 1
    mu_agree = (mu1 is not None) and (mu1 == mu2)
    mu_sq = (mu2 * mu2 + 3) % r == 0 if mu_agree else False
    psi_scalar = (mu1 is not None) and (E.mul(mu1, P) == psiP)
    # (2) psi is a bijection on E(F_p)
    images = [psi(pt, beta, p, E) for pt in pts]
    bijective = (len(set(images)) == r)
    # (3) preimage tree: for every Q and every depth m = 1..5, exactly one S
    inv_index = {}
    for pt in pts:
        inv_index[psi(pt, beta, p, E)] = pt
    depth_counts = {}
    path_ok = True
    for m in range(1, 6):
        counts = set()
        for Q in pts:
            S = Q
            ok = True
            for _ in range(m):
                if S not in inv_index:
                    ok = False
                    break
                S = inv_index[S]
            counts.add(1 if ok else 0)
        depth_counts[m] = sorted(counts)
        if counts != {1}:
            path_ok = False
    return {
        "p": p, "b": b, "r": r, "beta": beta, "lambda": lam, "mu": mu2,
        "mu_from_dlog": mu1,
        "phi_scalar_ok": lam_check,
        "mu_agree": mu_agree,
        "mu_squared_eq_minus_3": mu_sq,
        "psi_scalar_ok": psi_scalar,
        "bijective": bijective,
        "depth_counts": depth_counts,
        "single_path": path_ok,
    }


def main():
    curves = find_curves(limit=8)
    rows = [analyse(p, b, r) for (p, b, r) in curves]
    checks = {
        "at_least_six_curves": len(rows) >= 6,
        "distinct_r": len({x["r"] for x in rows}) == len(rows),
        "phi_scalar_identity": all(x["phi_scalar_ok"] for x in rows),
        "psi_scalar_identity": all(x["psi_scalar_ok"] for x in rows),
        "mu_derived_twice_agree": all(x["mu_agree"] for x in rows),
        "mu_squared_eq_minus_3": all(x["mu_squared_eq_minus_3"] for x in rows),
        "psi_bijective": all(x["bijective"] for x in rows),
        "single_rational_preimage_depths_1_to_5": all(x["single_path"] for x in rows),
        "zero_mismatches": all(
            x["phi_scalar_ok"] and x["psi_scalar_ok"] and x["mu_agree"]
            and x["mu_squared_eq_minus_3"] and x["bijective"] and x["single_path"]
            for x in rows),
    }
    out = {"curves": rows, "count": len(rows), "checks": checks,
           "ok": all(checks.values())}
    print(json.dumps(out, sort_keys=True))
    print("ECDLP_RESULT_JSON: " + json.dumps(checks, sort_keys=True))
    return 0


if __name__ == "__main__":
    sys.exit(main())
