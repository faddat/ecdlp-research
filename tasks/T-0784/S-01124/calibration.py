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
        if is_prime(r) and h % r != 0 and r % 2 == 1 and r >= 100000:
            return {"p": p, "a": a, "b": b, "N": r, "order": n, "E": E}
    raise RuntimeError("no curve")



def walk_lengths(E, p, r, rng, jump, JP, P, N_cls, class_deg, n_walks, keymode="class"):
    lens = []
    for _ in range(n_walks):
        s = rng.randrange(0, r)
        R = E.mul(s, P)
        seen = set()
        n = 0
        while True:
            if class_deg == 3:
                key = R[0] ** 3 % p
            else:
                key = R[0]
            if key in seen:
                break
            seen.add(key)
            if keymode == "class":
                ki = key % 32
            else:
                ki = (R[0] * 31 + R[1] * 37) % 32
            R = E.add(R, JP[ki])
            n += 1
        lens.append(n)
    lens.sort()
    return {"mean": round(sum(lens) / len(lens), 1),
            "median": lens[len(lens) // 2],
            "p10": lens[int(0.1 * (len(lens) - 1))],
            "p90": lens[int(0.9 * (len(lens) - 1))],
            "over_sqrtN": round(sum(lens) / len(lens) / math.sqrt(N_cls), 2)}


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


def walk_len_scaled(E, p, r, rng, P, N_cls, class_deg, maxmult, n_walks):
    JP = [E.mul(rng.randrange(1, maxmult + 1), P) for _ in range(32)]
    lens = []
    for _ in range(n_walks):
        s = rng.randrange(0, r)
        R = E.mul(s, P)
        seen = set()
        n = 0
        while True:
            key = R[0] ** 3 % p if class_deg == 3 else R[0]
            if key in seen:
                break
            seen.add(key)
            R = E.add(R, JP[(R[0] * 31 + R[1] * 37) % 32])
            n += 1
        lens.append(n)
    lens.sort()
    return {"mean": round(sum(lens) / len(lens), 1),
            "median": lens[len(lens) // 2],
            "over_sqrtN": round(sum(lens) / len(lens) / math.sqrt(N_cls), 2)}


def main():
    rng = random.Random(20261214)
    out = {}
    E, p, r, P = build_cm(20, rng)
    N6 = (r - 1) // 6 + 1
    cm = {}
    for M in (32, 1000, 10000, 100000, 1000000, r):
        cm[str(M)] = walk_len_scaled(E, p, r, rng, P, N6, 3, M, 60)
    cur = build_general(20, rng)
    E2, p2, r2, n2 = cur["E"], cur["p"], cur["N"], cur["order"]
    pt = None
    xx = 1
    while pt is None:
        yy = sqrt_mod((xx * xx * xx + E2.a * xx + E2.b) % p2, p2)
        if yy is not None:
            cand = E2.mul(n2 // r2, (xx, yy))
            if cand is not None:
                pt = cand
        xx += 1
    Q = pt
    assert E2.mul(r2, Q) is None
    N2 = (r2 - 1) // 2 + 1
    neg = {}
    for M in (32, 1000, 10000, 100000, 1000000, r2):
        neg[str(M)] = walk_len_scaled(E2, p2, r2, rng, Q, N2, 1, M, 60)
    # crossover: first magnitude with over_sqrtN <= 1.5 * (value at r)
    asym = neg[str(r2)]["over_sqrtN"]
    cross = None
    for M in (32, 1000, 10000, 100000, 1000000):
        if neg[str(M)]["over_sqrtN"] <= 1.5 * asym:
            cross = M
            break
    checks = {
        "six_magnitudes": len(cm) == 6 and len(neg) == 6,
        "crossover_found": cross is not None,
        "small_jumps_slow": neg["32"]["over_sqrtN"] > 2 * asym,
    }
    print(json.dumps({"cm": cm, "neg": neg, "crossover": cross,
                      "asymptotic_over_sqrtN": asym, "checks": checks}, sort_keys=True))
    print("ECDLP_RESULT_JSON: " + json.dumps(checks, sort_keys=True))
    return 0


if __name__ == "__main__":
    sys.exit(main())
