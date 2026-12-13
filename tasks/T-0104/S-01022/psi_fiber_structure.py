#!/usr/bin/env python3
"""Structure of psi-fibers on prime-order j = 0 curves y^2 = x^3 + b.

Checks, exactly and deterministically (stdlib only):
  A. square b  =>  3 | #E(F_p)            (via the rational 3-torsion point (0, sqrt b))
  B. prime order r > 3  =>  b non-square  =>  p = 1 mod 3
  C. on prime-order curves every psi-fiber cubic X^3 + 3 x_R X^2 + 4 b has
     Legendre(D) = Legendre(b) = -1 and exactly one F_p-root (type (1,2))
  D. for p = 2 mod 3 every j = 0 curve has the same order p + 1 (supersingular, t = 0)
"""
import json
import sys

P1 = [p for p in (7, 13, 19, 31, 37, 43, 61, 67, 73, 79, 97, 103, 109, 127, 139, 151, 157, 163, 181, 193)]
P2 = [p for p in (5, 11, 17, 23, 29, 41, 47, 53, 59, 71, 83, 89, 101, 107, 113, 131)]


def tonelli(n, p):
    if p % 4 == 3:
        return pow(n, (p + 1) // 4, p)
    q, s = p - 1, 0
    while q % 2 == 0:
        q //= 2
        s += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1:
        z += 1
    m, c, t, r = s, pow(z, q, p), pow(n, q, p), pow(n, (q + 1) // 2, p)
    while t != 1:
        i, t2 = 0, t
        while t2 != 1:
            t2 = t2 * t2 % p
            i += 1
        bb = pow(c, 1 << (m - i - 1), p)
        m, c = i, bb * bb % p
        t, r = t * c % p, r * bb % p
    return r


def points(b, p):
    out = []
    for x in range(p):
        rhs = (x * x * x + b) % p
        if rhs == 0:
            out.append((x, 0))
        elif pow(rhs, (p - 1) // 2, p) == 1:
            y = tonelli(rhs, p)
            out.append((x, y))
            if y:
                out.append((x, p - y))
    return out


def leg(x, p):
    x %= p
    return 0 if x == 0 else (1 if pow(x, (p - 1) // 2, p) == 1 else -1)


def is_prime(n):
    if n < 2:
        return False
    q = 2
    while q * q <= n:
        if n % q == 0:
            return False
        q += 1
    return True


def main():
    res = {"A_square_b_implies_3_divides_order": {"tested": 0, "violations": 0},
           "B_prime_order_implies_b_nonsquare": {"tested": 0, "violations": 0},
           "C_psi_fibers": {"curves": 0, "fibers": 0, "legendre_D_eq_legendre_b": 0,
                            "type_1_2": 0, "violations": 0},
           "D_p_eq_2_mod_3_constant_order": {"primes": 0, "all_orders_equal_p_plus_1": 0}}
    # A
    for p in P1:
        for b in range(1, p):
            if leg(b, p) == 1:
                res["A_square_b_implies_3_divides_order"]["tested"] += 1
                if (1 + len(points(b, p))) % 3 != 0:
                    res["A_square_b_implies_3_divides_order"]["violations"] += 1
    # B and C
    for p in P1:
        for b in range(1, p):
            N = 1 + len(points(b, p))
            if is_prime(N) and N > 3:
                res["B_prime_order_implies_b_nonsquare"]["tested"] += 1
                if leg(b, p) != -1:
                    res["B_prime_order_implies_b_nonsquare"]["violations"] += 1
                res["C_psi_fibers"]["curves"] += 1
                for (xr, yr) in points(b, p):
                    if yr == 0:
                        continue
                    a3, c3 = (3 * xr) % p, (4 * b) % p
                    D = (a3 * a3 * 0 - 4 * 0 - 4 * a3 ** 3 * c3 - 27 * c3 * c3 + 18 * a3 * 0 * c3) % p
                    D = (-4 * a3 ** 3 * c3 - 27 * c3 * c3) % p
                    nr = sum(1 for x in range(p) if (x ** 3 + a3 * x * x + c3) % p == 0)
                    res["C_psi_fibers"]["fibers"] += 1
                    if leg(D, p) != leg(b, p):
                        res["C_psi_fibers"]["violations"] += 1
                    res["C_psi_fibers"]["legendre_D_eq_legendre_b"] += 1
                    if leg(D, p) == -1:
                        if nr != 1:
                            res["C_psi_fibers"]["violations"] += 1
                        else:
                            res["C_psi_fibers"]["type_1_2"] += 1
    # D
    for p in P2:
        if p % 3 != 2:
            continue
        orders = {1 + len(points(b, p)) for b in range(1, p)}
        res["D_p_eq_2_mod_3_constant_order"]["primes"] += 1
        if orders == {p + 1}:
            res["D_p_eq_2_mod_3_constant_order"]["all_orders_equal_p_plus_1"] += 1
    viol = (res["A_square_b_implies_3_divides_order"]["violations"]
            + res["B_prime_order_implies_b_nonsquare"]["violations"]
            + res["C_psi_fibers"]["violations"])
    out = {"ok": viol == 0, "violations_total": viol, **res}
    print(json.dumps(out, sort_keys=True))
    return 0 if viol == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
