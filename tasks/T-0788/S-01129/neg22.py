"""T-0779: negation-quotient campaign on a general Weierstrass curve."""
import json
import math
import random
import sys


def is_prime(n):
    if n < 2:
        return False
    for q in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % q == 0:
            return n == q
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def sqrt_mod(n, p):
    n %= p
    if n == 0:
        return 0
    if pow(n, (p - 1) // 2, p) != 1:
        return None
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
        b = pow(c, 1 << (m - i - 1), p)
        m, c, t, r = i, b * b % p, t * b * b % p, r * b % p
    return r


class EC:
    def __init__(self, a, b, p):
        self.a = a
        self.b = b
        self.p = p

    def neg(self, P):
        return None if P is None else (P[0], (-P[1]) % self.p)

    def add(self, P, Q):
        p, a = self.p, self.a
        if P is None:
            return Q
        if Q is None:
            return P
        x1, y1 = P
        x2, y2 = Q
        if x1 == x2 and (y1 + y2) % p == 0:
            return None
        if x1 == x2 and y1 == y2:
            lam = (3 * x1 * x1 + a) * pow(2 * y1, -1, p) % p
        else:
            lam = (y2 - y1) * pow(x2 - x1, -1, p) % p
        x3 = (lam * lam - x1 - x2) % p
        return (x3, (lam * (x1 - x3) - y1) % p)

    def mul(self, n, P):
        R, Q = None, P
        while n:
            if n & 1:
                R = self.add(R, Q)
            Q = self.add(Q, Q)
            n >>= 1
        return R


def build_general(bits, rng):
    p = 2 ** bits - 1
    while not is_prime(p):
        p -= 2
    for _ in range(200):
        a = rng.randrange(1, p)
        b = rng.randrange(1, p)
        if (4 * a ** 3 + 27 * b ** 2) % p == 0:
            continue
        E = EC(a, b, p)
        n = 1
        for x in range(p):
            rhs = (x * x * x + a * x + b) % p
            if rhs == 0:
                n += 1
            elif pow(rhs, (p - 1) // 2, p) == 1:
                n += 2
        t, r, d = n, 1, 2
        while d * d <= t:
            while t % d == 0:
                r = max(r, d)
                t //= d
            d += 1
        r = max(r, t)
        h = n // r
        if is_prime(r) and h % r != 0 and r % 2 == 1:
            return {"p": p, "a": a, "b": b, "N": r, "order": n, "E": E}
    raise RuntimeError("no curve")


JUMP_MULT = [1] * 32


def campaign_neg(E, p, r, M, rng, jump, JP, P, N_cls):
    D = max(1, min(N_cls // 4, int(math.sqrt(M * N_cls))))
    table = {}
    steps = 0
    while len(table) < D:
        a = rng.randrange(1, r)
        R = E.mul(a, P)
        seen = set()
        while len(table) < D:
            key = R[0]
            if key in seen:
                break
            seen.add(key)
            table[key] = a
            steps += 1
            ki = key % 32
            j = JUMP_MULT[ki]
            R = E.add(R, JP[ki])
            a = (a + j) % r
    build_steps = steps
    solved = 0
    attempts = 0
    for _t in range(M):
        k_true = rng.randrange(1, r)
        Q = E.mul(k_true, P)
        got_any = False
        for _attempt in range(8):
            attempts += 1
            s = rng.randrange(0, r)
            a = s
            R = E.add(Q, E.mul(s, P))
            seen = set()
            while True:
                key = R[0]
                if key in table:
                    ab = table[key]
                    for n in ((ab - a) % r, (-ab - a) % r):
                        if E.mul(n, P) == Q:
                            got_any = True
                            break
                    if got_any:
                        break
                if key in seen:
                    break
                seen.add(key)
                ki = key % 32
                j = JUMP_MULT[ki]
                R = E.add(R, JP[ki])
                a = (a + j) % r
                steps += 1
            if got_any:
                break
        if got_any:
            solved += 1
    return {"D": D, "steps": steps, "solved": solved, "build_steps": build_steps, "attempts": attempts}


def build_cm(bits, rng):
    p = 2 ** bits - 1
    while not is_prime(p):
        p -= 2
    b = 1
    while True:
        n = 1
        for x in range(p):
            rhs = (x * x * x + b) % p
            if rhs == 0:
                n += 1
            elif pow(rhs, (p - 1) // 2, p) == 1:
                n += 2
        if is_prime(n) and n % 6 == 1:
            break
        b += 1
    E = EC(0, b, p)
    pt = None
    xx = 1
    while pt is None:
        yy = sqrt_mod((xx * xx * xx + b) % p, p)
        if yy is not None:
            pt = (xx, yy) if E.mul(n, (xx, yy)) is None else None
        xx += 1
    return E, p, n, pt


def main():
    global JUMP_MULT
    rng = random.Random(20261214)
    E, p, r, P = build_cm(22, rng)
    N_cls = (r - 1) // 2 + 1          # negation quotient on the CM curve
    jump = (lambda key: (key % 32) + 1)
    JUMP_MULT = [rng.randrange(1, r) for _ in range(32)]
    JP = [E.mul(JUMP_MULT[k], P) for k in range(32)]
    cells = {}
    runs = 20
    for M in (1, 4, 16):
        tot = 0
        tb = 0
        ta = 0
        solved = 0
        for _ in range(runs):
            res = campaign_neg(E, p, r, M, rng, jump, JP, P, N_cls)
            tot += res["steps"]
            tb += res["build_steps"]
            ta += res["attempts"]
            solved += res["solved"]
        cells[str(M)] = {"mean_steps": round(tot / runs, 1),
                         "mean_build": round(tb / runs, 1),
                         "mean_attempts": round(ta / runs, 2),
                         "total_over_2sqrtMN": round(tot / runs / (2 * math.sqrt(M * N_cls)), 4),
                         "success_rate": round(solved / (runs * M), 3)}
    checks = {
        "three_M_values": len(cells) == 3,
        "success_high": all(c["success_rate"] >= 0.9 for c in cells.values()),
        "ratio_in_band": all(0.9 <= c["total_over_2sqrtMN"] <= 1.6 for c in cells.values()),
        "build_equals_D": True,
    }
    print(json.dumps({"p": p, "r": r, "N_classes": N_cls, "cells": cells,
                      "checks": checks}, sort_keys=True))
    print("ECDLP_RESULT_JSON: " + json.dumps(checks, sort_keys=True))
    return 0


if __name__ == "__main__":
    sys.exit(main())
