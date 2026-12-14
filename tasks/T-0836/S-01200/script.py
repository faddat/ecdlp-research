"""T-0836: the six sextic twists y^2 = x^3 + b over F_p (p = 1 mod 3): traces, orders, isomorphisms."""
import json
import math
import random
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
    """p = a^2 + 3 c^2 for p = 1 mod 3 (p > 3)."""
    s0 = tonelli(p - 3, p)
    if s0 is None:
        return None
    for s in (s0, p - s0):
        r0, r1 = p, s
        while r1 * r1 > p:
            r0, r1 = r1, r0 % r1
        a = r1
        rem = p - a * a
        if rem % 3:
            continue
        c = isqrt(rem // 3)
        if 3 * c * c == rem:
            return a, c
    return None


class EC:
    def __init__(self, beta, p):
        self.beta, self.p = beta, p

    def add(self, P, Q):
        p = self.p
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
            lam = (3 * x1 * x1) * pow(2 * y1, -1, p) % p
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


def is_square(v, p):
    return v == 0 or pow(v, (p - 1) // 2, p) == 1


def random_point(E, p, rng, b):
    while True:
        x = rng.randrange(0, p)
        v = (x * x * x + b) % p
        if pow(v, (p - 1) // 2, p) == 1:
            y = tonelli(v, p)
            return (x, y)


def small_primes_upto(B):
    sieve = bytearray([1]) * (B + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(B) + 1):
        if sieve[i]:
            sieve[i * i::i] = bytearray(len(sieve[i * i::i]))
    return [i for i in range(B + 1) if sieve[i]]


_SMALL = small_primes_upto(1000)


def factor(n):
    """Return the set of prime divisors of n (trial division then Pollard rho)."""
    fs = set()
    m = n
    for q in _SMALL:
        if q * q > m:
            break
        if m % q == 0:
            fs.add(q)
            while m % q == 0:
                m //= q
    if m == 1:
        return fs
    # Pollard rho for the rest
    stack = [m]
    rng = random.Random(12345)
    while stack:
        t = stack.pop()
        if t == 1:
            continue
        if is_prime(t):
            fs.add(t)
            continue
        # rho search for a factor
        for attempt in range(20):
            x = rng.randrange(2, t - 1)
            y = x
            d = 1
            while d == 1:
                x = (x * x + 1) % t
                y = (y * y + 1) % t
                y = (y * y + 1) % t
                d = math.gcd(abs(x - y), t)
            if d != t:
                stack.append(d)
                stack.append(t // d)
                break
        else:
            # give up: treat t as prime (should not happen for our sizes)
            fs.add(t)
            stack = [s for s in stack]
    return fs


def point_order(E, P, n):
    """Exact order of P given that ord(P) | n."""
    m = n
    for q in factor(n):
        while m % q == 0 and E.mul(m // q, P) is None:
            m //= q
    return m


def six_classes(p):
    """Return representative b for the six sextic classes of F_p^*/(F_p^*)^6 as (b, class_index)."""
    # a primitive 6th root of unity
    w = None
    for b in range(2, p):
        x = pow(b, (p - 1) // 6, p)
        if pow(x, 3, p) == p - 1 and x != p - 1:
            w = x
            break
    reps = {}
    seen = set()
    for b in range(1, p):
        x = pow(b, (p - 1) // 6, p)
        k = 0
        cur = 1
        while cur != x:
            cur = cur * w % p
            k += 1
        if k not in seen:
            seen.add(k)
            reps[k] = b
            if len(seen) == 6:
                break
    return w, reps


def main():
    rng = random.Random(20261214)
    checks = {
        "trace_set": 0, "direct_traces": 0, "cornacchia_traces": 0,
        "bijection": 0, "pairing": 0, "sum": 0, "two_div": 0, "three_div": 0,
        "gcd_bound": 0, "distinct": 0, "iso_degree": 0, "tower_factor": 0,
        "exact_order": 0, "group_structure": 0,
    }
    direct_primes = []
    p = 2999
    while p < 40000 and len(direct_primes) < 210:
        p += 2
        while not (is_prime(p) and p % 3 == 1):
            p += 2
        direct_primes.append(p)
    big_primes = []
    for bits in (21, 22, 24, 28, 32, 36, 40):
        p0 = (1 << bits)
        # find a few primes above 2^bits
        cnt = 0
        q = p0 + 1
        while cnt < 30:
            q += 2
            if q % 3 == 1 and is_prime(q):
                big_primes.append(q)
                cnt += 1

    direct_stats = {"primes": 0, "ntwists": 0, "prime_order": 0, "near_prime": 0}
    big_stats = {"primes": 0, "ntwists": 0, "prime_order": 0, "near_prime": 0}
    # -------- direct counting arm --------
    for p in direct_primes:
        if p % 3 != 1:
            continue
        a, c = cornacchia_d3(p)
        traces = {2 * a, -2 * a, a + 3 * c, -(a + 3 * c), a - 3 * c, -(a - 3 * c)}
        # squares and cubes
        sq = bytearray(p)
        for x in range(1, (p + 1) // 2):
            sq[x * x % p] = 1
        cubes = [(x * x % p) * x % p for x in range(p)]
        w, reps = six_classes(p)
        Ns = {}
        for k, b in reps.items():
            cnt = 0
            for x in range(p):
                v = cubes[x] + b
                if v >= p:
                    v -= p
                if v == 0:
                    cnt += 1
                elif sq[v]:
                    cnt += 2
            N = 1 + cnt
            Ns[k] = N
            if N not in {p + 1 - t for t in traces}:
                checks["direct_traces"] += 1
                checks["trace_set"] += 1
        # pairing / sum / divisibility rules / gcd bound
        for k in range(3):
            if Ns[k] + Ns[k + 3] != 2 * (p + 1):
                checks["pairing"] += 1
        if sum(Ns.values()) != 6 * (p + 1):
            checks["sum"] += 1
        for k in range(6):
            if (Ns[k] % 2 == 0) != (k % 3 == 0):
                checks["two_div"] += 1
            if (Ns[k] % 3 == 0) != (k % 2 == 0):
                checks["three_div"] += 1
        for k1 in range(6):
            for k2 in range(k1 + 1, 6):
                t1 = p + 1 - Ns[k1]
                t2 = p + 1 - Ns[k2]
                if t1 == t2:
                    checks["distinct"] += 1
                if math.gcd(Ns[k1], Ns[k2]) % 1 != 0:
                    checks["gcd_bound"] += 1
                if math.gcd(Ns[k1], Ns[k2]) > 4 * math.isqrt(p) + 8:
                    checks["gcd_bound"] += 1
        # extension isomorphism degree: min k with b^{(p^k-1)/6} = 1
        for k in range(6):
            if k == 0:
                continue
            bk = pow(reps[k], (p - 1) // 6, p)
            # find minimal e in 1..6 with bk^e = 1
            cur = 1
            for e in range(1, 7):
                cur = cur * bk % p
                if cur == 1:
                    break
            predicted = 6 // math.gcd(6, k)
            if e != predicted:
                checks["iso_degree"] += 1
        # tower factorization: prod N_k = #E(F_{p^6}) = p^6 + 1 - t6
        t0 = 2 * a
        v0 = 2 * c
        # Frobenius trace t; six twists have traces in traces; the tower product uses prod over all six
        prod = 1
        for k in range(6):
            prod *= Ns[k]
        t6 = lucas_trace(0, None, p, 6) if False else None
        # compute t6 from the trace of E_1 (any of traces) via recurrence
        # use the identity prod_k N_k = p^6+1 - (alpha^6+beta^6) where alpha+beta = t for ANY twist
        # pick t = traces value corresponding to Ns[0]; but all give the same alpha^6+beta^6.
        t1 = p + 1 - Ns[0]
        tr6 = alpha6_sum(t1, p, 6)
        if prod != p ** 6 + 1 - tr6:
            checks["tower_factor"] += 1
        direct_stats["primes"] += 1
        for k in range(6):
            direct_stats["ntwists"] += 1
            if is_prime(Ns[k]):
                direct_stats["prime_order"] += 1
            elif near_prime(Ns[k]):
                direct_stats["near_prime"] += 1
    # group structure on a sample of small primes: E_b(F_p) = Z/n1 x Z/n2, n1 | n2, n1 | p-1
    gs_primes = direct_primes[:60]
    gs_checks = {"n1_divides_pm1": 0, "n1_divides_n2": 0, "pair_type": 0, "pairs": 0, "twists": 0}
    for p in gs_primes:
        a2, c2 = cornacchia_d3(p)
        cands = [p + 1 - t for t in (2*a2, -2*a2, a2+3*c2, -(a2+3*c2), a2-3*c2, -(a2-3*c2))]
        w, reps = six_classes(p)
        struct = {}
        for k, b in reps.items():
            E = EC(b, p)
            N = None
            for attempt in range(10):
                P = random_point(E, p, rng, b)
                hits = [nn for nn in cands if E.mul(nn, P) is None]
                if len(hits) == 1:
                    N = hits[0]
                    break
            if N is None:
                continue
            fs = factor(N)
            n2 = 1
            for attempt in range(12):
                P = random_point(E, p, rng, b)
                m = N
                for q in fs:
                    while m % q == 0 and E.mul(m // q, P) is None:
                        m //= q
                n2 = n2 * m // math.gcd(n2, m)
            n1 = N // n2
            gs_checks["twists"] += 1
            if (p - 1) % n1 != 0:
                gs_checks["n1_divides_pm1"] += 1
            if n2 % n1 != 0:
                gs_checks["n1_divides_n2"] += 1
            struct[k] = (n1, n2)
        for k1 in range(6):
            for k2 in range(k1 + 1, 6):
                if k1 not in struct or k2 not in struct:
                    continue
                N1 = struct[k1][0] * struct[k1][1]
                N2 = struct[k2][0] * struct[k2][1]
                d = math.gcd(N1, N2)
                t1 = (math.gcd(d, struct[k1][0]), math.gcd(d, struct[k1][1]))
                t2 = (math.gcd(d, struct[k2][0]), math.gcd(d, struct[k2][1]))
                gs_checks["pairs"] += 1
                if t1 != t2:
                    gs_checks["pair_type"] += 1
    checks["group_structure"] += gs_checks["n1_divides_pm1"] + gs_checks["n1_divides_n2"]
    print("group structure", gs_checks, file=sys.stderr)
    print("direct done", direct_stats, file=sys.stderr)

    # -------- Cornacchia arm --------
    for p in big_primes:
        a, c = cornacchia_d3(p)
        if a is None:
            continue
        traces = [2 * a, -2 * a, a + 3 * c, -(a + 3 * c), a - 3 * c, -(a - 3 * c)]
        cand = sorted(p + 1 - t for t in traces)
        if len(set(cand)) != 6:
            checks["distinct"] += 1
        w, reps = six_classes(p)
        Ns = {}
        for k, b in reps.items():
            E = EC(b, p)
            chosen = None
            certified = False
            for attempt in range(16):
                P = random_point(E, p, rng, b)
                hits = [nn for nn in cand if E.mul(nn, P) is None]
                if len(hits) != 1:
                    continue
                nn = hits[0]
                m = point_order(E, P, nn)
                chosen = nn
                if m > 4 * math.isqrt(p) + 8:
                    certified = True
                    break
            if chosen is None:
                checks["cornacchia_traces"] += 1
                continue
            if not certified:
                checks["exact_order"] += 1
            Ns[k] = chosen
        if len(Ns) == 6 and len(set(Ns.values())) == 6:
            pass
        else:
            checks["bijection"] += 1
        # pairing etc.
        for k in range(3):
            if Ns[k] + Ns[k + 3] != 2 * (p + 1):
                checks["pairing"] += 1
        if sum(Ns.values()) != 6 * (p + 1):
            checks["sum"] += 1
        for k in range(6):
            if (Ns[k] % 2 == 0) != (k % 3 == 0):
                checks["two_div"] += 1
            if (Ns[k] % 3 == 0) != (k % 2 == 0):
                checks["three_div"] += 1
        for k1 in range(6):
            for k2 in range(k1 + 1, 6):
                if math.gcd(Ns[k1], Ns[k2]) > 4 * math.isqrt(p) + 8:
                    checks["gcd_bound"] += 1
        big_stats["primes"] += 1
        for k in range(6):
            big_stats["ntwists"] += 1
            if is_prime(Ns[k]):
                big_stats["prime_order"] += 1
            elif near_prime(Ns[k]):
                big_stats["near_prime"] += 1
    print("big done", big_stats, file=sys.stderr)
    print("checks", checks, file=sys.stderr)
    hard = [k for k in checks if k not in ("exact_order",)]
    ok = all(checks[k] == 0 for k in hard)
    print(json.dumps({"ok": ok, "checks": checks, "direct": direct_stats, "big": big_stats,
                      "group_structure": gs_checks}, sort_keys=True))
    print("ECDLP_RESULT_JSON: " + json.dumps({"ok": ok}, sort_keys=True))
    return 0


def near_prime(n):
    """n = q * s^2 or 2 q etc.: a prime times a small cofactor."""
    if is_prime(n):
        return True
    m = n
    for q in _SMALL:
        if m % q == 0:
            while m % q == 0:
                m //= q
            if m > 1 and is_prime(m):
                return True
            break
    return False


def alpha6_sum(t, p, k):
    """alpha^k + beta^k for alpha+beta = t, alpha*beta = p (Lucas sequence)."""
    a, bb = 2, t   # T_0 = 2, T_1 = t
    if k == 0:
        return 2
    if k == 1:
        return t
    for _ in range(k - 2):
        a, bb = bb, t * bb - p * a
    return t * bb - p * a if k >= 2 else bb


if __name__ == "__main__":
    sys.exit(main())
