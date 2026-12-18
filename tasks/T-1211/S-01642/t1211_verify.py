#!/usr/bin/env python3
"""Exact small-r Las Vegas generic-group game: strategies, tail bounds, certificates.

Model (matching T-1210 / adapted from T-0917):
  * secret n is uniform in Z/rZ;
  * initially the two free affine forms are f_0(x)=1 and f_1(x)=x;
  * each further query is any affine form f(x)=a*x+b in Z/rZ;
  * after each query one sees which previously held forms equal the new form
    at the secret (comparison-only; no label reading);
  * query count t counts additional queries beyond the two initial forms.

Only the Python standard library is used.
"""
from fractions import Fraction
import json


PRIMES = (5, 7, 11, 13)
CONTROL_PRIME = 3

# Full held-form lists H_0,...,H_t: the first two are the free initial forms
# (0,1)=1 and (1,0)=n; every subsequent pair is one adaptive-path query.
STRATEGIES = {
    3: [(0, 1), (1, 0), (2, 1)],
    5: [(0, 1), (1, 0), (3, 2), (3, 0)],
    7: [(0, 1), (1, 0), (6, 4), (4, 2)],
    11: [(0, 1), (1, 0), (6, 10), (7, 10), (5, 5)],
    13: [(0, 1), (1, 0), (10, 2), (9, 4), (2, 3), (4, 2)],
}


def inverse_mod(a, p):
    return pow(a % p, p - 2, p)


def collision_root(f, g, p):
    """Return the unique n where f(n)=g(n), or None if f=g or never equal."""
    a, b = f
    c, d = g
    if a == c:
        return None
    return ((d - b) * inverse_mod(a - c, p)) % p


def coverage(forms, p):
    """Set of secrets at which at least two held forms collide."""
    roots = set()
    for i in range(len(forms)):
        for j in range(i):
            root = collision_root(forms[i], forms[j], p)
            if root is not None:
                roots.add(root)
    return roots


def comb2(n):
    return n * (n - 1) // 2


def full_tail_lower(r):
    """T-1210's full-tail lower bound L(r,1), using its t convention."""
    t = 0
    numerator = 0
    terms = 0
    while comb2(t + 2) + 1 < r:
        numerator += r - (comb2(t + 2) + 1)
        terms += 1
        t += 1
    return Fraction(numerator, r), terms


def collision_only_tail_lower(r):
    """Sharpened tail lower bound for zero-error Las Vegas strategies.

    For t with C(t+2,2) <= r-2, at most C(t+2,2) secrets can have terminated:
    every collision response is a singleton, and one remaining generic branch
    cannot be a singleton until the whole instance is finished.
    """
    t = 0
    numerator = 0
    terms = 0
    while comb2(t + 2) <= r - 2:
        numerator += r - comb2(t + 2)
        terms += 1
        t += 1
    return Fraction(numerator, r), terms


def worst_case_queries(r):
    t = 0
    while comb2(t + 2) + 1 < r:
        t += 1
    return t


def evaluate_strategy(r, held):
    """Return per-secret stopping times and first witnesses from a held-form chain."""
    assert held[:2] == [(0, 1), (1, 0)]
    assert len({tuple(h) for h in held}) == len(held)
    covs = [coverage(held[: t + 2], r) for t in range(len(held) - 1)]
    taus = []
    witnesses = []
    for n in range(r):
        hit = None
        for t, cov in enumerate(covs):
            # If n is a collision point, its transcript is a singleton.
            if n in cov:
                for i in range(t + 2):
                    for j in range(i):
                        if collision_root(held[i], held[j], r) == n:
                            hit = (t, "collision", (j, i), n)
                            break
                    if hit is not None:
                        break
                break
            residual = [x for x in range(r) if x not in cov]
            if len(residual) == 1:
                assert residual[0] == n
                hit = (t, "elimination", None, n)
                break
        assert hit is not None, (r, n)
        taus.append(hit[0])
        witnesses.append(hit)
    return taus, witnesses, [len(c) for c in covs]


def one_prime(r):
    held = STRATEGIES[r]
    taus, witnesses, cov_sizes = evaluate_strategy(r, held)
    exact = Fraction(sum(taus), r)
    full, n0 = full_tail_lower(r)
    sharp_lb, nsharp = collision_only_tail_lower(r)
    wc = worst_case_queries(r)
    assert n0 == nsharp == wc
    assert exact == sharp_lb
    assert max(taus) == wc
    assert exact - full == Fraction(n0, r)
    # At every prefix, coverage attains its pair-count ceiling (capped by r).
    for t, cov_size in enumerate(cov_sizes):
        m = t + 2
        assert cov_size == min(comb2(m), r)
    # Envelope of optimal fixed-budget deterministic trees, from T-0917.
    envelope = [min(r, comb2(t + 2) + 1) for t in range(n0 + 1)]
    assert envelope[-1] == r
    # Every secret is terminated at the first hit and its output is correct.
    for n, w in enumerate(witnesses):
        assert w[3] == n
    return {
        "r": r,
        "expected_optimum": str(exact),
        "expected_float": float(exact),
        "full_tail_bound": str(full),
        "full_tail_float": float(full),
        "collision_only_tail_bound": str(sharp_lb),
        "gap_to_full_tail": str(exact - full),
        "gap_float": float(exact - full),
        "n0": n0,
        "worst_case_queries": wc,
        "tau_histogram": {str(i): taus.count(i) for i in sorted(set(taus))},
        "queries": held[2:],
        "coverage_after_each_query": cov_sizes,
        "best_fixed_budget_success": envelope,
        "optimal_equals_collision_only_lower_bound": exact == sharp_lb,
        "gap_equals_n0_over_r": exact - full == Fraction(n0, r),
    }


def main():
    rows = [one_prime(r) for r in PRIMES]
    control = one_prime(CONTROL_PRIME)
    first = rows[0]
    out = {
        "ok": True,
        "model": "two-free-form adaptive affine comparison-only Las Vegas game",
        "primes": list(PRIMES),
        "exact_values": {str(x["r"]): x["expected_optimum"] for x in rows},
        "full_tail_bounds": {str(x["r"]): x["full_tail_bound"] for x in rows},
        "gaps": {str(x["r"]): x["gap_to_full_tail"] for x in rows},
        "worst_case_queries": {str(x["r"]): x["worst_case_queries"] for x in rows},
        "all_match_sharp_collision_only_tail_bound": all(
            x["optimal_equals_collision_only_lower_bound"] for x in rows
        ),
        "all_gap_equals_n0_over_r": all(x["gap_equals_n0_over_r"] for x in rows),
        "first_r_gap": {
            "r": first["r"],
            "gap": first["gap_to_full_tail"],
            "gap_float": first["gap_float"],
            "first_t_gap": 0,
            "first_t_gap_size": "1/%d" % first["r"],
        },
        "control_r3": control,
    }
    print(json.dumps(out, separators=(",", ":")))


if __name__ == "__main__":
    main()
