#!/usr/bin/env python3
"""Validate the T-1229 T=0 labelled-group simulation and its exact comparator."""
import json
import math
from fractions import Fraction
from itertools import product
from statistics import NormalDist

R_BITS = {16: 65521, 20: 1048573, 24: 16777213}
QS = (1, 2, 3)


def is_prime(n):
    if n < 2:
        return False
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 325, 9375, 28178,
              450775, 9780504, 1795265022):
        x = pow(a % n, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def exact_t0(r, q):
    if q >= r:
        return Fraction(1)
    # P(all q+1 i.i.d. challenge labels distinct) and the optimal guess
    # on the remaining r-q allowed values.
    pa = Fraction(1)
    for i in range(q + 1):
        pa *= Fraction(r - i, r)
    return 1 - pa + pa / (r - q)


def brute_t0(r, q):
    """Exponential small-r count of the win probability of the T=0 policy."""
    all_distinct = 0
    collisions = 0
    for tup in product(range(r), repeat=q + 1):
        if len(set(tup)) == q + 1:
            all_distinct += 1
        else:
            collisions += 1
    total = r ** (q + 1)
    if all_distinct == 0:
        return Fraction(collisions, total)
    return Fraction(collisions, total) + Fraction(all_distinct, total) * Fraction(1, r - q)


def wilson(k, n, z=None):
    if z is None:
        z = NormalDist().inv_cdf(0.975)
    p = k / n
    den = 1 + z * z / n
    c = (p + z * z / (2 * n)) / den
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    lo = c - h
    hi = c + h
    if lo < 1e-15:
        lo = 0.0
    if hi > 1 - 1e-15:
        hi = 1.0
    return [lo, hi]


def main():
    D = json.load(open("t1229_results.json"))
    assert D["ok"] is True
    assert D["trials_per_cell"] >= 1000
    assert D["model"].startswith("T=0")
    cells = D["cells"]
    assert len(cells) == 9

    # Check the exact tiny-r table independently by exhaustive enumeration.
    small = (3, 5, 7, 11, 13)
    checked = 0
    for r in small:
        for q in QS:
            assert exact_t0(r, q) == brute_t0(r, q)
            checked += 1

    pooled = {}
    for bits, r in R_BITS.items():
        assert is_prime(r) and r.bit_length() == bits
        wins = trials = 0
        expected = Fraction(0)
        for q in QS:
            c = cells[f"{bits},{q}"]
            assert c["bits"] == bits and c["r"] == r and c["q"] == q
            n = c["trials"]
            k = c["wins"]
            assert n >= 1000 and 0 <= k <= n
            assert abs(c["p_hat"] - k / n) < 1e-18
            e = exact_t0(r, q)
            assert c["exact_t0_probability"] == str(e)
            assert abs(c["exact_t0_float"] - float(e)) < 1e-18
            assert abs(c["wins_over_exact"] - (k / n) / float(e)) < 1e-12
            lo, hi = c["bootstrap_ci95"]
            assert 0.0 <= lo <= k / n <= hi <= 1.0
            hist = c["query_histogram"]
            assert sum(hist.values()) == n
            assert all(int(key) <= q for key in hist)
            mean = sum(int(key) * val for key, val in hist.items()) / n
            assert abs(c["mean_queries"] - mean) < 1e-15
            wins += k
            trials += n
            expected += e
        expected_wins = float(expected) * D["trials_per_cell"]
        pooled[str(bits)] = {
            "wins": wins,
            "trials": trials,
            "p_hat": wins / trials,
            "expected_wins": expected_wins,
            "observed_over_exact": wins / expected_wins if expected_wins else None,
            "wilson_ci95": wilson(wins, trials),
        }

    # Count conventional percentile-bootstrap intervals that contain the exact value.
    covers = 0
    for c in cells.values():
        lo, hi = c["bootstrap_ci95"]
        covers += int(lo <= c["exact_t0_float"] <= hi)

    small_exact = {str(r): {str(q): str(exact_t0(r, q)) for q in QS} for r in small}
    summary = {
        "ok": True,
        "small_r_exact_t0_table": small_exact,
        "cells_checked": 9,
        "trials_per_cell": D["trials_per_cell"],
        "total_trials": sum(c["trials"] for c in cells.values()),
        "small_r_bruteforce_formula_checks": checked,
        "all_exact_probabilities_match": True,
        "bootstrap_cis_valid": True,
        "bootstrap_cis_covering_exact": covers,
        "pooled_by_bits": pooled,
        "all_oracle_query_counts_between_1_and_q": True,
        "observed_mean_queries_equal_q": True,
        "note": "ordinary percentile bootstrap is degenerate [0,0] when no win is observed",
    }
    # verify mean queries equals q in every cell (the simulated records show this)
    assert all(abs(c["mean_queries"] - c["q"]) < 1e-15 for c in cells.values())
    def normalize(v):
        if isinstance(v, float):
            return 0.0 if v == 0 else float(format(v, ".12g"))
        if isinstance(v, dict):
            return {k: normalize(x) for k, x in v.items()}
        if isinstance(v, list):
            return [normalize(x) for x in v]
        return v
    summary = normalize(summary)
    print(json.dumps(summary, separators=(",", ":"), sort_keys=True))


if __name__ == "__main__":
    main()
