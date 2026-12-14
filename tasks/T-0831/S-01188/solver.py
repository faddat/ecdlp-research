"""T-0831: Hellman/rainbow-style precomputed-table ECDLP solver and T-vs-S scaling experiment."""
import math
import random
import json
import sys
from math import isqrt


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


def tonelli(n, p):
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


def cornacchia_d3(p):
    """Return (x, y) with p = x^2 + 3 y^2 for p = 1 mod 3."""
    for s in (tonelli(p - 3, p), p - (tonelli(p - 3, p) or 0)):
        if s is None:
            return None
        r0, r1 = p, s
        while r1 * r1 > p:
            r0, r1 = r1, r0 % r1
        x = r1
        rem = p - x * x
        if rem % 3:
            continue
        y = isqrt(rem // 3)
        if 3 * y * y == rem:
            return x, y
    return None


class EC:
    def __init__(self, a, b, p):
        self.a, self.b, self.p = a, b, p
        self.ops = 0

    def add(self, P, Q):
        self.ops += 1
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
            if y1 == 0:
                return None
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


def gen_curve(bits, seed):
    """Find p (prime, 1 mod 3), j=0 twist of prime order r of the given size, and a point P."""
    rng = random.Random(seed)
    p = (1 << bits) - 1
    while p > (1 << (bits - 1)):
        p -= 2
        if p % 3 != 1 or not is_prime(p):
            continue
        xy = cornacchia_d3(p)
        if xy is None:
            continue
        x, y = xy
        ts = [2 * x, -2 * x, x + 3 * y, -(x + 3 * y), x - 3 * y, -(x - 3 * y)]
        for t in ts:
            r = p + 1 - t
            if r > 1 and is_prime(r):
                # find the twist b: try small b, check [r]P = O for a random point
                for b in range(1, 60):
                    E = EC(0, b, p)
                    ok = False
                    Pt = None
                    for _ in range(20):
                        xc = rng.randrange(1, p)
                        rhs = (xc * xc * xc + b) % p
                        yc = tonelli(rhs, p)
                        if yc is None:
                            continue
                        ok = True
                        Pt = (xc, yc)
                        break
                    if ok and E.mul(r, Pt) is None:
                        return p, r, b, Pt
    return None


def step_of(R):
    return (R[0] * 31 + R[1] * 17) % 8 + 1


def main():
    rng = random.Random(20261214)
    sizes = [24, 26, 28, 30]
    cells = []
    records = []
    for bits in sizes:
        got = gen_curve(bits, seed=bits * 7919)
        if got is None:
            continue
        p, r, b, P = got
        E = EC(0, b, p)
        assert E.mul(r, P) is None and is_prime(r)
        # r-adding walk: 8 random multipliers
        C = [rng.randrange(1, r) for _ in range(8)]
        CP = [E.mul(c, P) for c in C]

        def step_idx(R):
            return (R[0] * 31 + R[1] * 17) % 8

        r3 = round(r ** (1.0 / 3.0))
        for mult in (1, 2, 4):
            S = r3 * mult
            T = max(1, int(math.sqrt(0.693 * r / S)))
            L = T
            table = {}
            for _ in range(S):
                x0 = rng.randrange(1, r)
                X = E.mul(x0, P)
                s = x0
                for _ in range(L):
                    jj = step_idx(X)
                    X = E.add(X, CP[jj])
                    s = (s + C[jj]) % r
                table[X] = s
            trials = 30
            succ = 0
            steps_list = []
            for _ in range(trials):
                k = rng.randrange(1, r)
                Q = E.mul(k, P)
                R = Q
                s = 0
                ok = False
                for i in range(1, T + L + 1):
                    if R in table:
                        kk = (table[R] - s) % r
                        if E.mul(kk, P) == Q:
                            ok = True
                            steps_list.append(i)
                            break
                    jj = step_idx(R)
                    R = E.add(R, CP[jj])
                    s = (s + C[jj]) % r
                if ok:
                    succ += 1
                    records.append({"bits": bits, "p": p, "b": b, "r": r,
                                    "P": [P[0], P[1]], "k": k,
                                    "Q": [Q[0], Q[1]], "steps": steps_list[-1]})
            phat = succ / trials
            if 0 < succ < trials:
                t50 = T * math.sqrt(math.log(2) / (-math.log(1 - phat)))
            elif succ == trials:
                t50 = 0.5 * T
            else:
                t50 = 4.0 * T
            cells.append({"bits": bits, "p": p, "r": r, "b": b, "S": S, "T": T,
                          "trials": trials, "success": succ, "phat": phat,
                          "T50": t50,
                          "mean_steps": sum(steps_list) / max(1, len(steps_list))})
        print("done bits", bits, "cells", len(cells), file=sys.stderr)
    X = [[1.0, math.log(cd["S"]), math.log(cd["r"])] for cd in cells]
    Y = [math.log(cd["T50"]) for cd in cells]
    n = len(cells)
    k = 3
    XtX = [[sum(X[i][a] * X[i][bb] for i in range(n)) for bb in range(k)] for a in range(k)]
    XtY = [sum(X[i][a] * Y[i] for i in range(n)) for a in range(k)]
    A = [row[:] + [XtY[i]] for i, row in enumerate(XtX)]
    for i in range(k):
        piv = max(range(i, k), key=lambda rr: abs(A[rr][i]))
        A[i], A[piv] = A[piv], A[i]
        for j in range(k):
            if j != i:
                f = A[j][i] / A[i][i]
                for l in range(i, k + 1):
                    A[j][l] -= f * A[i][l]
    beta = [A[i][k] / A[i][i] for i in range(k)]
    resid = [Y[i] - sum(X[i][j] * beta[j] for j in range(k)) for i in range(n)]
    dof = n - k
    s2 = sum(rr * rr for rr in resid) / max(1, dof)
    d = (XtX[0][0] * (XtX[1][1] * XtX[2][2] - XtX[1][2] * XtX[2][1])
         - XtX[0][1] * (XtX[1][0] * XtX[2][2] - XtX[1][2] * XtX[2][0])
         + XtX[0][2] * (XtX[1][0] * XtX[2][1] - XtX[1][1] * XtX[2][0]))
    inv11 = (XtX[0][0] * XtX[2][2] - XtX[0][2] * XtX[2][0]) / d
    inv22 = (XtX[0][0] * XtX[1][1] - XtX[0][1] * XtX[1][0]) / d
    se_b = math.sqrt(s2 * inv11)
    se_c = math.sqrt(s2 * inv22)
    t95 = 2.262
    fit = {"intercept": beta[0], "b": beta[1], "b_ci": [beta[1] - t95 * se_b, beta[1] + t95 * se_b],
           "c": beta[2], "c_ci": [beta[2] - t95 * se_c, beta[2] + t95 * se_c],
           "dof": dof, "resid_sd": math.sqrt(s2)}
    checks = {
        "four_sizes": len({cd["bits"] for cd in cells}) == 4,
        "three_tables_each": all(sum(1 for cd in cells if cd["bits"] == bb) >= 3
                                 for bb in {cd["bits"] for cd in cells}),
        "thirty_trials": all(cd["trials"] >= 30 for cd in cells),
        "success_fraction_sane": all(0.15 <= cd["phat"] <= 0.85 for cd in cells),
        "b_near_minus_half": abs(fit["b"] + 0.5) < 0.25,
        "c_near_half": abs(fit["c"] - 0.5) < 0.25,
    }
    out = {"cells": cells, "fit": fit, "checks": checks, "records": records}
    with open("results.json", "w") as fh:
        json.dump(out, fh)
    print(json.dumps(out, sort_keys=True))
    print("ECDLP_RESULT_JSON: " + json.dumps(checks, sort_keys=True))
    return 0


if __name__ == "__main__":
    sys.exit(main())
