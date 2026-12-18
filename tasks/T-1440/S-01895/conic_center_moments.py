"""First two exact moments of the seven-point concurrence-center count."""

import argparse
from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations
import json
from math import comb

from conic_deletion_profiles_direct import census
from odd_stabilizer import pairings
from t1000_centers import Field, prime_power


PAIRINGS = tuple(pairings(tuple(range(6))))
KINDS = (
    "same_deletion_shared_edge",
    "same_deletion_cycle",
    "different_deletions_shared_edge",
    "different_deletions_path_and_cycle",
    "different_deletions_path",
)


def exact_counts(q):
    p, degree = prime_power(q)
    group = q * (q * q - 1)
    odd = p != 2
    rho = 2 if q % 3 == 1 else 0
    eta = rho + int(p == 3)

    if odd:
        chi_five = 0 if p == 5 else 1 if pow(5, (q - 1) // 2, p) == 1 else -1
        point_incidence = Fraction(group * (q - 5) * (q - 3) ** 2, 48)
        normalization_counts = (
            (q - 5) * (q - 3),
            (q - 5) * (q - 2 - eta),
            (q - 3) * (q - 5) + rho,
            (q - 5) * (q - 3),
            (q - 3) * (q - 5) + eta + chi_five,
        )
    else:
        point_incidence = Fraction(group * (q - 2) * (q - 4) * (q - 5), 48)
        normalization_counts = (
            0,
            (q - 5) * (q - 2 - eta),
            (q - 2) * (q - 5) + rho,
            (q - 2) * (q - 4),
            (q - 2) * (q - 6) + 4 * int(degree % 2 == 0),
        )
    marked_counts = [
        Fraction(group * n, multiplicity)
        for n, multiplicity in zip(normalization_counts, (16, 12, 4, 8, 2))
    ]
    assert point_incidence.denominator == 1
    assert all(value.denominator == 1 for value in marked_counts)
    return int(point_incidence), dict(zip(KINDS, map(int, marked_counts)))


def matching_counter(q):
    field = Field(q)
    m, s, add = field.mul, field.sub, field.add
    chords = {
        (a, b): ((field.negative[a], 1, 0) if b == q else
                 (m[a][b], field.negative[add[a][b]], 1))
        for a, b in combinations(range(q + 1), 2)
    }

    @cache
    def counts(six):
        witnesses = []
        for partition in PAIRINGS:
            edges = tuple((six[i], six[j]) for i, j in partition)
            (x, y, z), (a, b, c), (u, v, w) = map(chords.__getitem__, edges)
            determinant = s[
                add[add[m[x][m[b][w]]][m[y][m[c][u]]]][m[z][m[a][v]]]
            ][
                add[add[m[x][m[c][v]]][m[y][m[a][w]]]][m[z][m[b][u]]]
            ]
            if determinant == 0:
                witnesses.append(frozenset(edges))
        return witnesses

    return counts


def pair_kind(first, second):
    omit_a, matching_a = first
    omit_b, matching_b = second
    shared = len(matching_a & matching_b)
    assert shared in (0, 1)
    if omit_a == omit_b:
        return KINDS[0 if shared else 1]
    if shared:
        return KINDS[2]
    # Follow the unique alternating path from an omitted vertex.
    adjacency = {}
    for a, b in matching_a | matching_b:
        adjacency.setdefault(a, []).append(b)
        adjacency.setdefault(b, []).append(a)
    vertex, previous, length = omit_a, None, 0
    while vertex != omit_b:
        (next_vertex,) = [item for item in adjacency[vertex] if item != previous]
        previous, vertex = vertex, next_vertex
        length += 1
    assert length in (2, 6)
    return KINDS[3 if length == 2 else 4]


def direct_pair_counts(q):
    matching = matching_counter(q)
    framed = Counter()
    incidence = 0
    for middle in combinations(range(2, q), 4):
        support = (0, 1, *middle, q)
        witnesses = [
            (vertex, partition)
            for i, vertex in enumerate(support)
            for partition in matching(support[:i] + support[i + 1:])
        ]
        incidence += len(witnesses)
        framed.update(pair_kind(a, b) for a, b in combinations(witnesses, 2))
    group = q * (q * q - 1)
    assert incidence * group % 210 == 0
    assert all(n * group % 210 == 0 for n in framed.values())
    return incidence * group // 210, {key: framed[key] * group // 210 for key in KINDS}


def covariance_formula(q):
    p, degree = prime_power(q)
    if p == 2:
        return (
            -Fraction(15 * (q - 8) * (q - 9), (q - 3) ** 2 * (q - 4) * (q - 5))
            + Fraction(600 * int(degree % 2 == 0), (q - 2) * (q - 3) * (q - 4) * (q - 5))
        )
    a = (q - 2) * (q - 4)
    rho = 2 if q % 3 == 1 else 0
    eta = rho + int(p == 3)
    chi_five = 0 if p == 5 else 1 if pow(5, (q - 1) // 2, p) == 1 else -1
    return -Fraction(15 * (a + 15), a * a) + Fraction(
        60 * (rho + 2 * eta + 2 * chi_five), a * (q - 3) * (q - 5)
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true", help="Run the longer determinant census as well")
    args = parser.parse_args()
    fields = [q for q in range(7, 42 if args.full else 27) if prime_power(q)]
    for q in fields:
        first, by_kind = exact_counts(q)
        rows = census(q)["profiles"]
        assert first == sum(row["count"] * sum(row["profile"]) for row in rows), q
        assert sum(by_kind.values()) == sum(
            row["count"] * comb(sum(row["profile"]), 2) for row in rows
        ), q
        if q <= (29 if args.full else 19):
            assert (first, by_kind) == direct_pair_counts(q), q
    for q in range(7, 501):
        if not prime_power(q):
            continue
        first, by_kind = exact_counts(q)
        total = comb(q + 1, 7)
        mean = Fraction(first, total * 7)
        covariance = Fraction(sum(by_kind[key] for key in KINDS[2:]), total * 21) - mean**2
        assert covariance == covariance_formula(q)
        assert covariance == 0 if q in (7, 8) else covariance < 0
    return {"ok": True, "fields": fields, "example_q17": exact_counts(17),
            "covariance_q9": str(covariance_formula(9))}


if __name__ == "__main__":
    print(json.dumps(main(), separators=(",", ":")))
