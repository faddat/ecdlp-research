"""Canonical marked matching systems on seven vertices."""

from collections import Counter
from itertools import combinations, permutations


def matching_type(matchings):
    best = None
    automorphisms = 0
    for perm in permutations(range(7)):
        rows = [None] * 7
        for i, matching in enumerate(matchings):
            edges = []
            for a, b in matching:
                u, v = sorted((perm[a], perm[b]))
                edges.append(7 * u + v)
            rows[perm[i]] = tuple(sorted(edges))
        code = tuple(rows)
        if best is None or code < best:
            best, automorphisms = code, 1
        elif best == code:
            automorphisms += 1
    text = ";".join(" ".join(f"{e // 7}{e % 7}" for e in row) for row in best)
    edge_mult = Counter(tuple(sorted(edge)) for row in matchings for edge in row)
    histogram = Counter(edge_mult[e] for e in combinations(range(7), 2))
    common = Counter(len(set(a) & set(b)) for a, b in combinations(matchings, 2))
    return {
        "canonical_rows": text,
        "automorphisms": automorphisms,
        "edge_multiplicity": dict(sorted(histogram.items())),
        "pairwise_shared_edges": dict(sorted(common.items())),
    }
