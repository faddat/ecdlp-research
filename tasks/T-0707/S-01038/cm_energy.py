#!/usr/bin/env python3
"""
T-0707: additive and multiplicative energy of x-coordinate subsets of a
prime-order j = 0 subgroup, and of their images under the CM endomorphisms
phi = (beta x, y) and psi = 2 phi + 1 (both of degree 3).

For each prime-order j = 0 curve (p = 1 mod 3, #E = r prime), take
S = {G, 2G, ..., MG} with M = min(1200, floor(2 sqrt r)) and compare

    E_+(x(S)), E_+(x(phi(S))), E_+(x(psi(S))), E_x(.)

against matched uniform random subsets of F_p of the same size.

Deterministic, stdlib only.
"""

import json
import random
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
        return None if P is None else (P[0], (-P[1]) % self.p)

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


def additive_energy(A, p):
    cnt = {}
    for x in A:
        for y in A:
            s = (x + y) % p
            cnt[s] = cnt.get(s, 0) + 1
    return sum(v * v for v in cnt.values())


def multiplicative_energy(A, p):
    cnt = {}
    for x in A:
        if x == 0:
            continue
        for y in A:
            if y == 0:
                continue
            s = (x * y) % p
            cnt[s] = cnt.get(s, 0) + 1
    return sum(v * v for v in cnt.values())


def cube_root(p):
    for g in range(2, p):
        z = pow(g, (p - 1) // 3, p)
        if z != 1 and (z * z + z + 1) % p == 0:
            return z
    return None


def find_curves(limit=8, pmax=40000):
    out = []
    seen = set()
    for p in range(13, pmax):
        if not is_prime(p) or p % 3 != 1:
            continue
        for b in range(1, 60):
            E = EC(p, b)
            N = E.order()
            if is_prime(N) and N >= 1000 and N not in seen:
                out.append({"p": p, "b": b, "r": N})
                seen.add(N)
                break
        if len(out) >= limit:
            break
    return out


def analyse(curve, rng, n_gen=8):
    p, b, r = curve["p"], curve["b"], curve["r"]
    E = EC(p, b)
    G = None
    for pt in E.points():
        if pt is not None and E.mul(r, pt) is None:
            G = pt
            break
    beta = cube_root(p)
    phiP0 = (G[0] * beta % p, G[1])
    lam = None
    for l in range(1, r):
        if (l * l + l + 1) % r == 0 and E.mul(l, G) == phiP0:
            lam = l
            break
    assert lam is not None

    def phi(P):
        return None if P is None else (P[0] * beta % p, P[1])

    def psi(P):
        if P is None:
            return None
        a1 = phi(P)
        a2 = phi(phi(P))
        return E.add(a1, E.neg(a2))

    M = min(1200, int(2 * r ** 0.5))
    S = []
    R = None
    for _ in range(M):
        R = E.add(R, G)
        S.append(R)
    xS = [pt[0] for pt in S]
    xPhi = [phi(pt)[0] for pt in S]
    xPsi = [psi(pt)[0] for pt in S]
    EA = additive_energy(xS, p)
    EAp = additive_energy(xPhi, p)
    EAs = additive_energy(xPsi, p)
    MA = multiplicative_energy(xS, p)
    MAp = multiplicative_energy(xPhi, p)
    MAs = multiplicative_energy(xPsi, p)
    genA = [additive_energy(rng.sample(range(p), len(xS)), p) for _ in range(n_gen)]
    genM = [multiplicative_energy(rng.sample(range(1, p), len(xS)), p) for _ in range(n_gen)]
    gA = sum(genA) / len(genA)
    gM = sum(genM) / len(genM)
    return {
        "p": p, "b": b, "r": r, "lambda": lam, "beta": beta, "M": M,
        "sizes": [len(set(xS)), len(set(xPhi)), len(set(xPsi))],
        "E_plus": [EA, EAp, EAs],
        "E_mul": [MA, MAp, MAs],
        "gen_E_plus": gA, "gen_E_mul": gM,
        "delta_phi_pct": round(100.0 * (EAp - EA) / EA, 4),
        "delta_psi_pct": round(100.0 * (EAs - EA) / EA, 4),
        "phi_vs_gen_pct": round(100.0 * (EAp - gA) / gA, 4),
        "psi_vs_gen_pct": round(100.0 * (EAs - gA) / gA, 4),
        "mul_delta_phi_pct": round(100.0 * (MAp - MA) / MA, 4),
        "mul_delta_psi_pct": round(100.0 * (MAs - MA) / MA, 4),
    }


def mean_ci(vals):
    n = len(vals)
    m = sum(vals) / n
    if n < 2:
        return m, 0.0
    var = sum((v - m) ** 2 for v in vals) / (n - 1)
    se = (var / n) ** 0.5
    return m, 1.96 * se


def main():
    rng = random.Random(20261214)
    curves = find_curves(limit=8)
    rows = [analyse(c, rng) for c in curves]
    deltas = [x["delta_phi_pct"] for x in rows] + [x["delta_psi_pct"] for x in rows]
    m, hw = mean_ci(deltas)
    checks = {
        "at_least_six_curves": len(rows) >= 6,
        "injective_on_S": all(x["sizes"] == [x["M"], x["M"], x["M"]] for x in rows),
        "all_shifts_within_5pct": all(abs(v) < 5.0 for v in deltas),
        "phi_scaling_preserves_energy_exactly": all(
            x["delta_phi_pct"] == 0.0 and x["mul_delta_phi_pct"] == 0.0 for x in rows),
        "aggregate_reported": True,
    }
    out = {"curves": rows, "count": len(rows),
           "mean_delta_pct": round(m, 4), "ci95_halfwidth_pct": round(hw, 4),
           "max_abs_delta_pct": round(max(abs(v) for v in deltas), 4),
           "checks": checks, "ok": all(checks.values())}
    print(json.dumps(out, sort_keys=True))
    print("ECDLP_RESULT_JSON: " + json.dumps(checks, sort_keys=True))
    return 0


if __name__ == "__main__":
    sys.exit(main())
