#!/usr/bin/env python3
"""psi = [mu] with mu^2 = -3 mod r on prime-order j = 0 curves, and the single-path preimage tree.

Deterministic, stdlib only.  For each prime-order curve y^2 = x^3 + b over F_p (p = 1 mod 3):
  * beta = primitive cube root, phi(x,y) = (beta x, y), psi = phi - phi^2;
  * lambda from phi(P) = [lambda]P and mu from psi(P) = [mu]P (both by brute-force discrete log);
  * check mu == 2 lambda + 1 mod r and mu^2 == -3 mod r;
  * check psi is a bijection on E(F_p);
  * count the F_p-rational solutions of psi^m(S) = Q for m = 1..5 (must be exactly 1).
"""
import json
import sys

from psi_fiber_structure import points, leg, is_prime


def add(P, Q, p):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2 and (y1 + y2) % p == 0:
        return None
    if P == Q:
        if y1 % p == 0:
            return None
        lam = (3 * x1 * x1) * pow(2 * y1, -1, p) % p
    else:
        lam = (y2 - y1) * pow((x2 - x1) % p, -1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    return (x3, (lam * (x1 - x3) - y1) % p)


def phi(P, beta, p):
    return None if P is None else (beta * P[0] % p, P[1])


def psi(P, beta, p):
    A = phi(P, beta, p)
    B = phi(phi(P, beta, p), beta, p)
    return A if B is None else add(A, (B[0], (-B[1]) % p), p)


def mul(k, P, p):
    R = None
    while k:
        if k & 1:
            R = add(R, P, p)
        P = add(P, P, p)
        k >>= 1
    return R


def dlog(target, P, r, p):
    """Brute-force discrete log of target base P in a group of prime order r."""
    R = None
    for k in range(r):
        if R == target:
            return k
        R = add(R, P, p)
    return None


def main():
    curves = []
    for p in [p for p in range(7, 200) if p % 3 == 1 and is_prime(p)]:
        beta = next((c for c in range(2, p) if (c * c * c) % p == 1), None)
        if beta is None:
            continue
        for b in range(1, p):
            if leg(b, p) != -1:
                continue
            pts = points(b, p)
            r = 1 + len(pts)
            if not (is_prime(r) and r > 3):
                continue
            curves.append((p, b, beta, r, pts[0]))
            break
        if len(curves) >= 8:
            break

    out = {"curves": [], "ok": True}
    for (p, b, beta, r, P) in curves:
        lam = dlog(phi(P, beta, p), P, r, p)
        mu = dlog(psi(P, beta, p), P, r, p)
        mu_pred = (2 * lam + 1) % r
        # psi(P) = [mu]P on the whole group
        pts = points(b, p)
        E = [None] + pts
        scalar_ok = all(psi(S, beta, p) == (mul(mu, S, p) if S is not None else None) for S in E)
        bij = len({psi(S, beta, p) for S in E}) == len(E)
        # single-path preimage tree
        Q = P
        depth_counts = []
        for m in range(1, 6):
            pre = [S for S in E if (lambda S0: None)(S) is None and
                   (lambda: None)() is None]
            pre = []
            for S in E:
                T = S
                for _ in range(m):
                    if T is None:
                        break
                    T = psi(T, beta, p)
                else:
                    if T == Q:
                        pre.append(S)
            depth_counts.append(len(pre))
        rec = {"p": p, "b": b, "r": r, "beta": beta, "lambda": lam, "mu": mu,
               "mu_equals_2lambda_plus_1": mu == mu_pred,
               "mu_sq_equals_minus_3": (mu * mu + 3) % r == 0,
               "psi_is_scalar_mu": scalar_ok,
               "psi_bijective": bij,
               "preimage_counts_depth_1_to_5": depth_counts,
               "single_path": depth_counts == [1, 1, 1, 1, 1]}
        out["curves"].append(rec)
        out["ok"] = out["ok"] and rec["mu_equals_2lambda_plus_1"] and rec["mu_sq_equals_minus_3"] \
            and scalar_ok and bij and rec["single_path"]
    out["n_curves"] = len(out["curves"])
    print(json.dumps(out, sort_keys=True))
    return 0 if out["ok"] else 1


if __name__ == "__main__":
    sys.exit(main())
