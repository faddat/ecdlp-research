#!/usr/bin/env python3
"""psi = phi - phi^2 is a bijection on E(F_p) for prime-order j = 0 curves.

Deterministic, stdlib only. For each prime-order curve y^2 = x^3 + b with p = 1 mod 3:
  * build E(F_p) by exhaustive enumeration,
  * phi(x, y) = (beta x, y) with beta^3 = 1, beta != 1,
  * psi = phi - phi^2 using the group law,
  * check psi maps E(F_p) into itself, is additive on a sample, and is injective (hence bijective).
Also checks the algebraic reason: ker psi = {O, (0, +-sqrt b)} and b is a non-square, so the only
rational point of the kernel is O.
"""
import itertools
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


def on_curve(P, b, p):
    if P is None:
        return True
    x, y = P
    return (y * y - x ** 3 - b) % p == 0


def phi(P, beta, p):
    if P is None:
        return None
    x, y = P
    return (beta * x % p, y)


def psi(P, beta, p):
    A = phi(P, beta, p)
    B = phi(phi(P, beta, p), beta, p)
    if B is None:
        return A
    return add(A, (B[0], (-B[1]) % p), p)


def main():
    out = {"curves": [], "ok": True}
    for (p, b) in [(13, 2), (19, 2), (31, 3), (37, 5), (43, 3), (61, 10), (67, 2), (73, 3)]:
        if p % 3 != 1:
            continue
        beta = next((c for c in range(2, p) if (c * c * c) % p == 1), None)
        if beta is None:
            continue
        pts = points(b, p)
        N = 1 + len(pts)
        if not (is_prime(N) and N > 3):
            continue
        E = [None] + pts
        images = [psi(P, beta, p) for P in E]
        into = all(on_curve(im, b, p) for im in images)
        bij = len(set(images)) == len(E)
        lin = all(psi(add(P, Q, p), beta, p) == add(psi(P, beta, p), psi(Q, beta, p), p)
                  for P, Q in itertools.combinations(E[:9], 2))
        # kernel check: points with psi(P) = O are exactly O (b non-square)
        ker = [P for P in E if psi(P, beta, p) is None]
        rec = {"p": p, "b": b, "r": N, "beta": beta, "chi_b": leg(b, p),
               "psi_into_E": into, "psi_injective": bij, "psi_additive_sample": lin,
               "kernel_size_in_E": len(ker), "kernel_is_O_only": ker == [None]}
        out["curves"].append(rec)
        out["ok"] = out["ok"] and into and bij and lin and ker == [None]
    out["n_curves"] = len(out["curves"])
    print(json.dumps(out, sort_keys=True))
    return 0 if out["ok"] else 1


if __name__ == "__main__":
    sys.exit(main())
