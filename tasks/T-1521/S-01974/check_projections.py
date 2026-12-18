"""Numerical checks of two projections on the centered tables of small prime fields."""

import json
from itertools import combinations
from math import sqrt

import numpy as np


FIELDS = ((2, 1), (3, 2), (5, 2), (7, 3), (11, 2), (13, 2), (17, 3))
TOL = 3e-10


def supports(size, exhaustive):
    if exhaustive:
        return [s for k in range(size + 1) for s in combinations(range(size), k)]
    families = {(), tuple(range(size))}
    for k in {0, 1, 2, size // 2, size - 1, size}:
        if 0 <= k <= size:
            families.add(tuple(range(k)))
            indices = list(range(0, size, 2)) + list(range(1, size, 2))
            families.add(tuple(sorted(indices[-k:])) if k else ())
    return sorted(families)


def basis(columns):
    if not columns.shape[1]:
        return columns
    u, s, _ = np.linalg.svd(columns, full_matrices=False)
    return u[:, s > 1e-11]


def projection(q, f):
    return q @ (q.conj().T @ f)


def make_spaces(p, generator):
    n = p - 1
    units = np.arange(1, p)
    raw_add = np.exp(2j * np.pi * np.outer(units, units) / p) / sqrt(n)
    raw_mult = np.zeros((n, n - 1), dtype=complex)
    group_cycle = [pow(generator, j, p) for j in range(n)]
    assert sorted(group_cycle) == list(units)
    raw_mult[np.asarray(group_cycle) - 1, :] = (
        np.exp(2j * np.pi * np.outer(np.arange(n), np.arange(1, n)) / n) / sqrt(n)
    )
    one = np.ones(n, dtype=complex) / sqrt(n)
    families = []
    for raw, additive in ((raw_add, True), (raw_mult, False)):
        spaces = []
        for indices in supports(raw.shape[1], n <= 6):
            chosen = raw[:, list(indices)]
            centered = chosen - chosen.mean(axis=0)
            q = basis(centered)
            full = basis(np.column_stack((one, chosen)))
            k = len(indices)
            rank = min(k, n - 1) if additive else k
            assert q.shape[1] == rank and full.shape[1] == rank + 1
            if additive:
                gram = p / n * (np.eye(k) - np.ones((k, k)) / n)
                observed_gram = centered.conj().T @ centered
                assert np.allclose(observed_gram, gram, atol=TOL, rtol=0)
                if k:
                    eig = np.linalg.eigvalsh(observed_gram)
                    assert abs(eig[0] - p * (n - k) / n ** 2) < TOL
            else:
                assert np.allclose(centered.conj().T @ centered, np.eye(k), atol=TOL, rtol=0)
            spaces.append((k, q, full))
        families.append(spaces)
    return families


def sample_tables(qa, qb, generic, overlap, left, right):
    yield generic, False
    if qa.shape[1]:
        yield qa[:, 0], False
        transverse = generic - projection(qa, generic)
        if np.linalg.norm(transverse) > 0.1:
            yield qa[:, 0] + 1e-10 * transverse / np.linalg.norm(transverse), True
    if qb.shape[1]:
        yield qb[:, 0], False
    if qa.shape[1] and qb.shape[1]:
        # Left and right principal vectors have real nonnegative inner product.
        u, v = qa @ left, qb @ right
        assert abs(np.vdot(u, v) - overlap) < TOL
        yield u + v, False


def run():
    pairs = trials = bounded = positive_inexact = tiny = exact_both = endpoints = 0
    for p, generator in FIELDS:
        n = p - 1
        additives, multiplicatives = make_spaces(p, generator)
        if n == 1:  # Both centered spaces have rank zero and no centered unit table exists.
            continue
        rng = np.random.default_rng(9000 + p)
        generic = rng.normal(size=n) + 1j * rng.normal(size=n)
        generic -= generic.mean()
        generic /= np.linalg.norm(generic)
        for a, qa, full_a in additives:
            for b, qb, full_b in multiplicatives:
                pairs += 1
                overlap = 0.0
                left = right = None
                if qa.shape[1] and qb.shape[1]:
                    u, s, vh = np.linalg.svd(qa.conj().T @ qb, full_matrices=False)
                    overlap, left, right = s[0], u[:, 0], vh.conj().T[:, 0]
                cap = sqrt(a * b / (n - a)) if a < n else None
                if cap is None:
                    assert qa.shape[1] == n - 1
                    endpoints += 1
                else:
                    assert overlap <= cap + TOL
                for raw, near in sample_tables(qa, qb, generic, overlap, left, right):
                    f = raw / np.linalg.norm(raw)
                    assert abs(f.mean()) < TOL
                    pa, pb = projection(qa, f), projection(qb, f)
                    e, t = np.linalg.norm(f - pa), np.linalg.norm(f - pb)
                    ca, cb = np.linalg.norm(pa), np.linalg.norm(pb)
                    assert abs(ca * ca + e * e - 1) < TOL and abs(cb * cb + t * t - 1) < TOL
                    # Projection norms compute sqrt(1-error^2) without subtracting numbers near one.
                    lower = max(0.0, ca * cb - e * t)
                    assert lower <= overlap + TOL
                    if cap is not None:
                        assert lower <= cap + TOL
                        bounded += 1
                        if e > 1e-6 and t > 1e-6 and lower > 1e-6 and cap < 1 - 1e-6:
                            positive_inexact += 1
                    shifted = f + 2.5 - 1.75j
                    assert np.linalg.norm((shifted - projection(full_a, shifted)) - (f - pa)) < TOL
                    assert np.linalg.norm((shifted - projection(full_b, shifted)) - (f - pb)) < TOL
                    if near:
                        assert abs(e - 1e-10) < 1e-13
                        tiny += 1
                    if e < 1e-12 and t < 1e-12:
                        exact_both += 1
                    trials += 1
    assert min(positive_inexact, tiny, exact_both, endpoints) > 0
    return {"ok": True, "fields": len(FIELDS), "support_pairs": pairs, "tables": trials,
            "finite_bound_checks": bounded, "positive_two_error_nontrivial_bound": positive_inexact,
            "tiny_positive_residual_checks": tiny, "simultaneous_exact_fits": exact_both,
            "full_additive_endpoint_pairs": endpoints}


if __name__ == "__main__":
    print(json.dumps(run(), separators=(",", ":")))
