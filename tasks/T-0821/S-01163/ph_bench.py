"""T-0818: Pohlig-Hellman vs BSGS vs Pollard rho on smooth and prime j=0 twists."""
import math
import random
import json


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

    def neg(self, P):
        return None if P is None else (P[0], (-P[1]) % self.p)


def key(P):
    return P


def bsgs(E, P, Q, n):
    """Return k with k*P = Q (0 <= k < n) and the ops used."""
    start = E.ops
    m = math.isqrt(n) + 1
    table = {}
    R = None
    for j in range(m):
        if R not in table:
            table[R] = j
        R = E.add(R, P)
    step = E.neg(E.mul(m, P))
    T = Q
    for i in range(m + 1):
        if T in table:
            k = (i * m + table[T]) % n
            return k, E.ops - start
        T = E.add(T, step)
    raise RuntimeError("bsgs failed")


def factor(n):
    f = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            f[d] = f.get(d, 0) + 1
            n //= d
        d += 1 if d == 2 else 2
    if n > 1:
        f[n] = f.get(n, 0) + 1
    return f


def crt(rems, mods):
    x, M = 0, 1
    for r, m in zip(rems, mods):
        # solve x + M*t = r mod m
        t = (r - x) * pow(M, -1, m) % m
        x += M * t
        M *= m
        x %= M
    return x


def rho_dlp(E, P, Q, n, rng):
    """Pollard rho for Q = kP with 3-partition walk; resolves gcd(d, n) > 1 via candidates."""
    start = E.ops

    def adv(R, a, b):
        h = 0 if R is None else (R[0] * 31 + R[1] * 17) % 3
        if h == 0:
            return E.add(R, P), (a + 1) % n, b
        elif h == 1:
            return E.add(R, Q), a, (b + 1) % n
        else:
            return E.add(R, R), (2 * a) % n, (2 * b) % n

    for _restart in range(96):
        a0 = rng.randrange(0, n)
        b0 = rng.randrange(0, n)
        R0 = E.add(E.mul(a0, P), E.mul(b0, Q))
        R1, a1, b1 = R0, a0, b0
        R2, a2, b2 = R0, a0, b0
        for _ in range(4 * n):
            R1, a1, b1 = adv(R1, a1, b1)
            R2, a2, b2 = adv(R2, a2, b2)
            R2, a2, b2 = adv(R2, a2, b2)
            if R1 == R2:
                d = (b1 - b2) % n
                if d == 0:
                    break
                g = math.gcd(d, n)
                rhs = (a2 - a1) % n
                if rhs % g != 0:
                    break
                n2 = n // g
                if n2 == 1:
                    k0 = 0
                else:
                    k0 = (rhs // g) * pow(d // g, -1, n2) % n2
                step = E.mul(n2, P)
                R = E.mul(k0, P)
                for t in range(g):
                    if R == Q:
                        return k0 + t * n2, E.ops - start
                    R = E.add(R, step)
                break
    raise RuntimeError("rho failed")


def ph(E, P, Q, n):
    start = E.ops
    f = factor(n)
    rems, mods = [], []
    for q, e in f.items():
        qe = q ** e
        ni = n // qe
        Pi = E.mul(ni, P)
        Qi = E.mul(ni, Q)
        ki, _ = bsgs(E, Pi, Qi, qe)
        rems.append(ki)
        mods.append(qe)
    k = crt(rems, mods)
    return k, E.ops - start


def pollard_rho(E, P, Q, n, rng):
    """Floyd cycle with a simple 3-partition step; returns k with kP = Q."""
    start = E.ops
    m = n

    def step(R):
        # simple iteration: R -> 2R or R+P or R+Q based on parity
        if R is None:
            return E.add(R, P)
        if R[0] % 2 == 0:
            return E.add(R, R)
        return E.add(R, Q)

    # we track scalars a,b so that R = aP + bQ
    a1, b1 = 0, 0
    a2, b2 = 0, 0
    R1 = None
    R2 = None
    for _ in range(10 ** 6):
        # tortoise
        a1, b1, R1 = _rho_advance(E, P, Q, a1, b1, R1)
        for _ in range(2):
            a2, b2, R2 = _rho_advance(E, P, Q, a2, b2, R2)
        if R1 == R2 and R1 is not None:
            # a1 + b1*k = a2 + b2*k mod n
            den = (b2 - b1) % n
            if den != 0:
                k = (a1 - a2) * pow(den, -1, n) % n
                if E.mul(k, P) == Q:
                    return k, E.ops - start
            # restart
            a1 = b1 = a2 = b2 = 0
            R1 = R2 = None
    raise RuntimeError("rho failed")


def _rho_advance(E, P, Q, a, b, R):
    if R is None:
        return a + 1, b, E.add(R, P)
    if R[0] % 2 == 0:
        return (2 * a) % (10**18), (2 * b) % (10**18), E.add(R, R)
    return a, b + 1, E.add(R, Q)


def find_b(p, target_n, rng):
    for b in range(1, 200):
        found = False
        ok = True
        for _ in range(8):
            x = rng.randrange(1, p)
            rhs = (x * x * x + b) % p
            y = sqrt_mod(rhs, p)
            if y is None:
                continue
            P = (x, y)
            if E_test.mul(target_n, P) is not None:
                ok = False
                break
            found = True
        if found and ok:
            return b
    return None


def point_order(E, P, n):
    """Order of P given that it divides n (n factored by trial)."""
    order = n
    f = factor(n)
    for q in f:
        while order % q == 0 and E.mul(order // q, P) is None:
            order //= q
    return order


def main():
    rng = random.Random(20261214)
    configs = [
        ("20", 1048549, 1046577, 14, 1050523, 7),
        ("24", 16776379, 16784103, 9, 16768657, 7),
    ]
    results = []
    for label, p, ns, bs, npr, bp in configs:
        for (target, b) in ((ns, bs), (npr, bp)):
            E = EC(0, b, p)
            P = None
            for x in range(1, 400):
                y = sqrt_mod((x * x * x + b) % p, p)
                if y is not None:
                    P = (x, y)
                    break
            n = point_order(E, P, target)
            entry = {"bits": label, "p": p, "b": b, "n": target,
                     "point_order": n, "factors": factor(target)}
            trials = 8
            buck = {"bsgs": [], "ph": [], "rho": []}
            oks = True
            is_prime_n = (len(entry["factors"]) == 1)
            for _ in range(trials):
                k = rng.randrange(1, target)
                Qk = E.mul(k, P)
                kb, cb = bsgs(E, P, Qk, target)
                kp, cp = ph(E, P, Qk, target)
                buck["bsgs"].append(cb)
                buck["ph"].append(cp)
                oks = oks and E.mul(kb, P) == Qk and E.mul(kp, P) == Qk
                kr, cr = rho_dlp(E, P, Qk, target, rng)
                buck["rho"].append(cr)
                oks = oks and E.mul(kr, P) == Qk
            mean = {kk: sum(v) // len(v) for kk, v in buck.items() if v}
            entry["mean"] = mean
            entry["all_ok"] = oks
            results.append(entry)
    checks = {
        "four_cells": len(results) == 4,
        "all_ok": all(r["all_ok"] for r in results),
        "smooth_ph_wins": all(
            r["mean"]["ph"] < r["mean"]["bsgs"] // 2
            for r in results if len(r["factors"]) > 1),
        "prime_ph_equals_bsgs": all(
            abs(r["mean"]["ph"] - r["mean"]["bsgs"]) <= 0.05 * r["mean"]["bsgs"]
            for r in results if len(r["factors"]) == 1),
        "rho_all_cells": all("rho" in r["mean"] for r in results),
    }
    print(json.dumps({"results": results, "checks": checks}, default=str, sort_keys=True))
    print("ECDLP_RESULT_JSON: " + json.dumps(checks, sort_keys=True))
    return 0


if __name__ == "__main__":
    import sys
    sys.exit(main())
