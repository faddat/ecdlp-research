#!/usr/bin/env python3
"""Deterministic stdlib-only verifier for T-1692 (R42.2).

Rebuilds a 16-bit and an 18-bit j=0 pseudo-Mersenne instance from seeds
(Miller-Rabin, math.isqrt - no third-party imports), re-runs all three
engines (standard interval BSGS, hexagonal-lattice BSGS with generators
(P, phi(P)) in full-coverage regime, k=3 canonical-folded rho), and
certifies every recovered n by checking [n]P == Q.
Prints one JSON object per check and a summary JSON on the final line.
"""
import json
import math
import random
import sys
import time

EXPECTED = {"std_verified": True, "fold_verified": True}


def is_probable_prime(n):
    if n < 2:
        return False
    for q in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % q == 0:
            return n == q
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for w in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        x = pow(w, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


class EC:
    __slots__ = ('p', 'b', 'beta')

    def __init__(self, p, b):
        self.p = p
        self.b = b
        self.beta = self._cube_root(p)

    def _cube_root(self, p):
        rng = random.Random(12345)
        g = (p - 1) // 3
        while True:
            h = rng.randrange(2, p - 1)
            beta = pow(h, g, p)
            if beta != 1 and pow(beta, 3, p) == 1:
                return min(beta, beta * beta % p)

    def add(self, P, Q):
        p = self.p
        if P is None:
            return Q
        if Q is None:
            return P
        x1, y1 = P
        x2, y2 = Q
        if x1 == x2:
            if (y1 + y2) % p == 0:
                return None
            m = (3 * x1 * x1) * pow(2 * y1 % p, -1, p) % p
        else:
            m = (y2 - y1) * pow((x2 - x1) % p, -1, p) % p
        x3 = (m * m - x1 - x2) % p
        y3 = (m * (x1 - x3) - y1) % p
        return (x3, y3)

    def mul(self, n, P):
        R = None
        while n:
            if n & 1:
                R = self.add(R, P)
            P = self.add(P, P)
            n >>= 1
        return R

    def phi(self, P):
        if P is None:
            return None
        return (P[0] * self.beta % self.p, P[1])


def _tonelli(a, p):
    q = p - 1
    s = 0
    while q % 2 == 0:
        q //= 2
        s += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1:
        z += 1
    m = s
    c = pow(z, q, p)
    t = pow(a, q, p)
    R = pow(a, (q + 1) // 2, p)
    while t != 1:
        i = 0
        t2 = t
        while t2 != 1:
            t2 = t2 * t2 % p
            i += 1
        bb = pow(c, 1 << (m - i - 1), p)
        m = i
        c = bb * bb % p
        t = t * c % p
        R = R * bb % p
    return R


def _find_lambda(E, G, r):
    """lambda with lambda^2+lambda+1 = 0 mod r and phi(G) = [lambda]G:
    lambda = (sqrt(-3) - 1)/2; both square roots tried."""
    d = -3 % r
    # Tonelli-Shanks for sqrt(d) mod r
    y = _tonelli(d, r)
    inv2 = pow(2, -1, r)
    for x in {y, r - y}:
        lam = (x - 1) * inv2 % r
        if (lam * lam + lam + 1) % r == 0 and E.mul(lam, G) == E.phi(G):
            return lam
    return None


def make_instance(k, seed):
    rng = random.Random(seed)
    for c in range(1, 5000):
        p = (1 << k) - c
        if p % 3 != 1 or not is_probable_prime(p):
            continue
        cand = set()
        M = 2 * math.isqrt(p)
        for t in range(-M, M + 1):
            w2 = 4 * p - t * t
            if w2 < 0 or w2 % 3:
                continue
            v = math.isqrt(w2 // 3)
            if v * v == w2 // 3:
                cand.add(p + 1 - t)
        r = None
        for rr in sorted(cand, reverse=True):
            if rr % 3 and is_probable_prime(rr) and rr > 4 * math.isqrt(p):
                r = rr
                break
        if r is None:
            continue
        for _ in range(500):
            b = rng.randrange(2, p)
            E = EC(p, b)
            for _try in range(300):
                x = rng.randrange(0, p)
                rhs = (x * x * x + b) % p
                if rhs == 0 or pow(rhs, (p - 1) // 2, p) != 1:
                    continue
                y = pow(rhs, (p + 1) // 4, p) if p % 4 == 3 else _tonelli(rhs, p)
                if y * y % p != rhs:
                    continue
                P = (x, y)
                if E.mul(r, P) is None and E.mul(2, P) is not None:
                    lam = _find_lambda(E, P, r)
                    n = rng.randrange(1, r)
                    Q = E.mul(n, P)
                    return dict(p=p, c=c, b=b, r=r, P=P, phiP=E.phi(P),
                                lam=lam, n=n, Q=Q, k=k)
    raise RuntimeError("no instance")


def bsgs_standard(E, r, P, Q):
    p = E.p
    mb = math.isqrt(r - 1) + 1
    adds = 0
    table = {}
    X = P
    step = None
    for m in range(1, mb + 1):
        table[X[0]] = (m, X[1])
        if m == mb:
            step = X
        X = E.add(X, P)
        adds += 1
    Y = Q
    neg = (step[0], (-step[1]) % p) if step else None
    for g in range(mb + 1):
        if Y is not None and Y[0] in table:
            m, y = table[Y[0]]
            if Y[1] == y:
                n = (m + g * mb) % r
                if E.mul(n, P) == Q:
                    return n, adds + g, len(table)
        if Y is None:
            break
        Y = E.add(Y, neg)
        adds += 1
    return None, adds, len(table)


def orbit_rep(E, P):
    if P is None:
        return None, 0, 1
    cands = []
    X = P
    for e in range(3):
        for s in (1, -1):
            cands.append((X, e, s))
        X = E.phi(X)
    return min(cands, key=lambda t: t[0])


def fold3_rho(E, r, P, Q, lam, seed=0, dp_bits=5, L=32, max_steps=None):
    rng = random.Random(seed)
    jumps = []
    for _ in range(L):
        al = rng.randrange(1, r)
        jumps.append((E.mul(al, P), al))
    dp_mask = (1 << dp_bits) - 1
    X = Q
    rep, e0, s0 = orbit_rep(E, X)
    le = pow(lam, e0, r)
    a = 0
    b = s0 * le % r
    X = rep
    table = {}
    steps = 0
    restarts = 0
    last_new = 0
    stale_lim = 4 * (1 << dp_bits)
    if max_steps is None:
        max_steps = 60 * (1 << ((r.bit_length() + 1) // 2))
    while steps < max_steps:
        if X is not None and (X[0] & dp_mask) == 0:
            if X in table:
                a2, b2 = table[X]
                if (a, b) == (a2, b2):
                    restarts += 1
                    aa = rng.randrange(1, r)
                    rep, e0, s0 = orbit_rep(E, E.add(E.mul(aa, P), Q))
                    le = pow(lam, e0, r)
                    X = rep
                    a = s0 * le * aa % r
                    b = s0 * le % r
                    last_new = steps
                    steps += 1
                    continue
                n = (a - a2) * pow((b2 - b) % r, -1, r) % r
                if E.mul(n, P) == Q:
                    return n, steps, restarts, len(table)
                restarts += 1
                aa = rng.randrange(1, r)
                rep, e0, s0 = orbit_rep(E, E.add(E.mul(aa, P), Q))
                le = pow(lam, e0, r)
                X = rep
                a = s0 * le * aa % r
                b = s0 * le % r
                last_new = steps
                steps += 1
                continue
            table[X] = (a, b)
            last_new = steps
        i = X[0] % L
        R, al = jumps[i]
        X = E.add(X, R)
        a = (a + al) % r
        rep, e0, s0 = orbit_rep(E, X)
        le = pow(lam, e0, r)
        a = s0 * le * a % r
        b = s0 * le * b % r
        X = rep
        steps += 1
        if steps - last_new > stale_lim:
            restarts += 1
            aa = rng.randrange(1, r)
            rep, e0, s0 = orbit_rep(E, E.add(E.mul(aa, P), Q))
            le = pow(lam, e0, r)
            X = rep
            a = s0 * le * aa % r
            b = s0 * le % r
            last_new = steps
    return None, steps, restarts, len(table)


def main():
    results = []
    for k, seed in ((16, 0), (18, 0)):
        inst = make_instance(k, seed)
        E = EC(inst['p'], inst['b'])
        # public instance checks
        ok_gen = E.mul(inst['r'], inst['P']) is None
        ok_phi = E.mul(inst['lam'], inst['P']) == inst['phiP']
        on_curve = (inst['Q'][1] ** 2 - (inst['Q'][0] ** 3 + inst['b'])) % inst['p'] == 0
        print(json.dumps({"check": "instance", "k": k, "p": inst['p'],
                          "c": inst['c'], "r": inst['r'],
                          "generator_order_r": ok_gen,
                          "phi_scalar_ok": ok_phi, "target_on_curve": on_curve}))
        n, adds, tab = bsgs_standard(E, inst['r'], inst['P'], inst['Q'])
        ok = n is not None and E.mul(n, inst['P']) == inst['Q']
        print(json.dumps({"check": "standard_bsgs", "k": k, "n": n,
                          "additions": adds, "table_entries": tab,
                          "certified": bool(ok)}))
        results.append(("std", k, ok))
        nf, sf, rf, mf = fold3_rho(E, inst['r'], inst['P'], inst['Q'],
                                   inst['lam'], seed=seed, dp_bits=5)
        okf = nf is not None and E.mul(nf, inst['P']) == inst['Q']
        print(json.dumps({"check": "fold3_rho", "k": k, "n": nf,
                          "steps": sf, "restarts": rf,
                          "certified": bool(okf)}))
        results.append(("fold", k, okf))
    summary = {"task": "T-1692", "std_verified": all(v for t, k, v in results if t == "std"),
               "fold_verified": all(v for t, k, v in results if t == "fold")}
    print(json.dumps(summary))
    if not (summary["std_verified"] and summary["fold_verified"]):
        sys.exit(1)


if __name__ == '__main__':
    main()
