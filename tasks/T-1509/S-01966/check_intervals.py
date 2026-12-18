"""Check moments and explicit bounds for prescribed initial intervals in small prime fields."""

import cmath
import json
import math
from collections import Counter


FIELDS = ((2, 1), (3, 2), (5, 2), (7, 3), (11, 2), (13, 2), (17, 3),
          (19, 2), (23, 5), (29, 2), (31, 3), (37, 2), (41, 6), (97, 5))


def product_counts(m, p):
    pairs = [a * b for a in range(1, m + 1) for b in range(1, m + 1)]
    ordinary = Counter(pairs)
    modular = Counter(x % p for x in pairs)
    return sum(c * c for c in ordinary.values()), sum(c * c for c in modular.values())


def coprime_count(m):
    energy = m * m
    for k in range(2, m + 1):
        totient = sum(math.gcd(k, j) == 1 for j in range(1, k))
        energy += 2 * totient * (m // k) ** 2
    return energy


def magnitudes(group_cycle, m):
    n = len(group_cycle)
    roots = [cmath.rect(1, -2 * math.pi * t / n) for t in range(n)]
    indices = [j for j, x in enumerate(group_cycle) if x <= m]
    return [abs(sum(roots[(k * j) % n] for j in indices)) / n for k in range(n)]


def close(x, y):
    return math.isclose(x, y, rel_tol=1e-10, abs_tol=1e-12)


def main():
    cases = 0
    examples = []
    for p, generator in FIELDS:
        n = p - 1
        group_cycle = [pow(generator, j, p) for j in range(n)]
        assert sorted(group_cycle) == list(range(1, p))
        for m in range(1, math.isqrt(p - 1) + 1):
            ordinary, modular = product_counts(m, p)
            assert ordinary == modular == coprime_count(m)
            fourier = magnitudes(group_cycle, m)
            assert close(sum(x * x for x in fourier), m / n)
            assert close(sum(x ** 4 for x in fourier), ordinary / n ** 3)
            norm = sum(fourier)
            energy_bound = math.sqrt(m ** 3 / ordinary)
            log_bound = math.sqrt(m / (1 + 2 * math.log(m)))
            assert log_bound <= energy_bound + 1e-10
            assert energy_bound <= norm + 1e-10
            assert norm <= math.sqrt(m) + 1e-10
            if m == 1:
                assert close(norm, 1)
            if (p, m) in ((7, 2), (17, 4), (97, 9)):
                examples.append({"p": p, "m": m, "energy": ordinary,
                                 "norm": round(norm, 9), "energy_bound": round(energy_bound, 9)})
            cases += 1
    ordinary, modular = product_counts(3, 7)
    assert ordinary == coprime_count(3) < modular
    wrapped = magnitudes([pow(3, j, 7) for j in range(6)], 3)
    assert close(sum(x ** 4 for x in wrapped), modular / 6 ** 3)
    print(json.dumps({"ok": True, "fields": len(FIELDS), "below_threshold_cases": cases,
                      "examples": examples, "wrapped_ordinary_energy": ordinary,
                      "wrapped_modular_energy": modular}))


if __name__ == "__main__":
    main()
