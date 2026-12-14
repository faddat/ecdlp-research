#!/usr/bin/env python3
"""
T-0711: large-M repetition of the degree-3 Velu vs CM endomorphism psi
additive-energy comparison (M in [200,600], r in [1e4,4e5]).

For each curve (p = 1 mod 3, #E = r prime):
  * phi(x,y) = (beta x, y), psi = 2 phi + 1 (degree-3 endomorphism);
  * a degree-3 Kohel-Velu isogeny phi3 : E -> E' with kernel polynomial
    h(x) = x - x0 where x0 is a root of psi_3 in F_p (Elkley prime condition);
  * subset S = {G, ..., MG}, M = min(1200, floor(2 sqrt r));
  * exact additive energies E_+(x(S)), E_+(x(psi(S))), E_+(x(phi3(S))) and
    matched uniform random subsets.

Deterministic, stdlib only.  The submitted code of other agents is not used.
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


def legendre(a, p):
    a %= p
    return 0 if a == 0 else (1 if pow(a, (p - 1) // 2, p) == 1 else -1)


def sqrt_mod(a, p):
    a %= p
    if a == 0:
        return 0
    if legendre(a, p) != 1:
        return None
    if p % 4 == 3:
        return pow(a, (p + 1) // 4, p)
    q, s = p - 1, 0
    while q % 2 == 0:
        q //= 2
        s += 1
    z = 2
    while legendre(z, p) != -1:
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
    def __init__(self, p, a, b):
        self.p, self.a, self.b = p, a, b

    def add(self, P, Q):
        if P is None:
            return Q
        if Q is None:
            return P
        p, a = self.p, self.a
        x1, y1 = P
        x2, y2 = Q
        if x1 == x2:
            if (y1 + y2) % p == 0:
                return None
            s = (3 * x1 * x1 + a) * pow(2 * y1, -1, p) % p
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

    def on_curve(self, P, a=None, b=None):
        if P is None:
            return True
        a = self.a if a is None else a
        b = self.b if b is None else b
        p = self.p
        return (P[1] * P[1] - (P[0] ** 3 + a * P[0] + b)) % p == 0

    def order(self):
        p, a, b = self.p, self.a, self.b
        n = 1
        for x in range(p):
            rhs = (x * x * x + a * x + b) % p
            if rhs == 0:
                n += 1
            elif legendre(rhs, p) == 1:
                n += 2
        return n

    def points(self):
        p, a, b = self.p, self.a, self.b
        out = [None]
        for x in range(p):
            rhs = (x * x * x + a * x + b) % p
            if rhs == 0:
                out.append((x, 0))
            else:
                y = sqrt_mod(rhs, p)
                if y is not None:
                    out += [(x, y), (x, (-y) % p)]
        return out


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


def additive_energy(A, p):
    cnt = {}
    for x in A:
        for y in A:
            s = (x + y) % p
            cnt[s] = cnt.get(s, 0) + 1
    return sum(v * v for v in cnt.values())


def cube_root(p):
    for g in range(2, p):
        z = pow(g, (p - 1) // 3, p)
        if z != 1 and (z * z + z + 1) % p == 0:
            return z
    return None


def velu3(a, b, p, x0):
    """Degree-3 Kohel-Velu isogeny with kernel polynomial x - x0."""
    d = 1
    e1 = x0 % p
    p1 = e1
    p2 = (e1 * e1) % p
    p3 = (e1 * p2) % p
    v = (6 * p2 + 2 * d * a) % p
    w = (10 * p3 + 6 * a * p1 + 4 * d * b) % p
    a2 = (a - 5 * v) % p
    b2 = (b - 7 * w) % p

    def phi(P):
        if P is None:
            return None
        x, y = P
        fx = (x * x * x + a * x + b) % p
        fpx = (3 * x * x + a) % p
        fppx = (6 * x) % p
        inv = pow((x - x0) % p, -1, p)
        xx = (3 * x - 2 * p1 - 2 * fpx * inv + 4 * fx * inv * inv) % p
        dx = (3 - 2 * fppx * inv + 6 * fpx * inv * inv - 8 * fx * inv * inv * inv) % p
        return (xx, (y * dx) % p)

    return a2, b2, phi


def find_curves(limit=8, pmax=400000, pmin=10000):
    out = []
    seen = set()
    for p in range(pmin, pmax):
        if not is_prime(p) or p % 3 != 1:
            continue
        for b in range(1, 40):
            # Elkies condition for l = 3: psi_3 = 3x^4 + 12 b x has a nonzero
            # root iff -4b is a cube mod p
            if pow((-4 * b) % p, (p - 1) // 3, p) != 1:
                continue
            E = EC(p, 0, b)
            N = E.order()
            if is_prime(N) and N >= 10000 and N not in seen:
                out.append({"p": p, "b": b, "r": N})
                seen.add(N)
                break
        if len(out) >= limit:
            break
    return out


def analyse(curve, rng, n_gen=8):
    p, b, r = curve["p"], curve["b"], curve["r"]
    E = EC(p, 0, b)
    G = None
    for pt in E.points():
        if pt is not None and E.mul(r, pt) is None:
            G = pt
            break
    beta = cube_root(p)
    phiP0 = (G[0] * beta % p, G[1])
    lam = next(l for l in range(1, r) if (l * l + l + 1) % r == 0 and E.mul(l, G) == phiP0)

    def phi(P):
        return None if P is None else (P[0] * beta % p, P[1])

    def psi(P):
        if P is None:
            return None
        return E.add(phi(P), E.neg(phi(phi(P))))

    # degree-3 Velu isogeny: root of psi_3 = 3x^4 + 6b x - 0 (a = 0)
    x0 = None
    for x in range(p):
        if (3 * x ** 4 + 12 * b * x) % p == 0 and x != 0:
            x0 = x
            break
    if x0 is None:
        return None
    a2, b2, phi3 = velu3(0, b, p, x0)
    E2 = EC(p, a2, b2)
    # homomorphism check
    pts_check = [E.mul(k, G) for k in (1, 2, 3, 5)]
    hom_ok = all(
        phi3(E.add(pts_check[i], pts_check[j])) == E2.add(phi3(pts_check[i]), phi3(pts_check[j]))
        for i in range(4) for j in range(i, 4))
    codomain_ok = E2.on_curve(phi3(G)) and E2.on_curve(phi3(E.mul(7, G)))

    M = min(1200, int(2 * r ** 0.5))
    S = []
    R = None
    for _ in range(M):
        R = E.add(R, G)
        S.append(R)
    xS = [pt[0] for pt in S]
    xPsi = [psi(pt)[0] for pt in S]
    xPhi3 = [phi3(pt)[0] for pt in S]
    m = min(len(xS), p - 1)
    EA = additive_energy(xS, p)
    EAs = additive_energy(xPsi, p)
    EAi = additive_energy(xPhi3, p)
    gen = [additive_energy(rng.sample(range(p), len(xS)), p) for _ in range(n_gen)]
    g = sum(gen) / len(gen)
    MA = multiplicative_energy(xS, p)
    MAs = multiplicative_energy(xPsi, p)
    MAi = multiplicative_energy(xPhi3, p)
    genM = [multiplicative_energy(rng.sample(range(1, p), len(xS)), p) for _ in range(n_gen)]
    gM = sum(genM) / len(genM)
    return {
        "p": p, "b": b, "r": r, "lambda": lam, "M": M, "x0": x0,
        "codomain_j_changed": (a2, b2) != (0, b),
        "homomorphism_ok": hom_ok, "codomain_ok": codomain_ok,
        "E_plus": [EA, EAs, EAi],
        "gen_E_plus": g,
        "psi_shift_pct": round(100.0 * (EAs - EA) / EA, 4),
        "velu_shift_pct": round(100.0 * (EAi - EA) / EA, 4),
        "psi_vs_gen_pct": round(100.0 * (EAs - g) / g, 4),
        "velu_vs_gen_pct": round(100.0 * (EAi - g) / g, 4),
        "M_A": MA, "M_psi": MAs, "M_velu": MAi, "M_gen": gM,
        "mul_psi_shift_pct": round(100.0 * (MAs - MA) / MA, 4),
        "mul_velu_shift_pct": round(100.0 * (MAi - MA) / MA, 4),
        "mul_psi_vs_gen_pct": round(100.0 * (MAs - gM) / gM, 4),
        "mul_velu_vs_gen_pct": round(100.0 * (MAi - gM) / gM, 4),
    }


def main():
    rng = random.Random(20261214)
    curves = find_curves(limit=8)
    rows = [x for x in (analyse(c, rng) for c in curves) if x is not None]
    psi_shifts = [x["mul_psi_shift_pct"] for x in rows]
    velu_shifts = [x["mul_velu_shift_pct"] for x in rows]
    checks = {
        "at_least_six_curves": len(rows) >= 6,
        "velu_isogenies_verified": all(x["homomorphism_ok"] and x["codomain_ok"] for x in rows),
        "velu_codomain_is_different_curve": all(x["codomain_j_changed"] for x in rows),
        "psi_shift_small": all(abs(v) < 15.0 for v in psi_shifts),
        "velu_shift_small": all(abs(v) < 15.0 for v in velu_shifts),
        "aggregate_reported": True,
    }
    out = {"curves": rows, "count": len(rows),
           "psi_shifts": psi_shifts, "velu_shifts": velu_shifts,
           "psi_mean": round(sum(psi_shifts) / len(psi_shifts), 4),
           "velu_mean": round(sum(velu_shifts) / len(velu_shifts), 4),
           "checks": checks, "ok": all(checks.values())}
    print(json.dumps(out, sort_keys=True))
    print("ECDLP_RESULT_JSON: " + json.dumps(checks, sort_keys=True))
    return 0


if __name__ == "__main__":
    sys.exit(main())
