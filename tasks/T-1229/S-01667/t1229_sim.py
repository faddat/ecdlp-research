#!/usr/bin/env python3
"""T-1229: finite one-more-DL simulation at 16, 20, 24 bits (zero-group-op regime).

The public game text of R27 does not specify a group-operation budget.  This
script measures the exact T=0 boundary regime, where q DL-oracle queries are
allowed and q+1 i.i.d. uniform challenge group elements are supplied with a
random injective labelling.  The strategy below is adaptive in the visible
label-collision pattern and is optimal in this regime.

Pure Python 3 standard library.  Run: python3 t1229_sim.py
"""
import json
import math
import random
from fractions import Fraction

R_BITS = ((16, 65521), (20, 1048573), (24, 16777213))
QS = (1, 2, 3)
TRIALS = 500000
BOOT = 5000
SEED = 20261218


def is_prime(n):
    if n < 2:
        return False
    small = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
    for p in small:
        if n == p:
            return True
        if n % p == 0:
            return False
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 325, 9375, 28178, 450775, 9780504, 1795265022):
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


def exact_t0_probability(r, q):
    """P(win | T=0, q+1 iid uniform challenges, no free g/O labels).

    A repeated challenge label needs no extra oracle query; when all q+1
    labels are distinct, the q queried logs exclude q values and the optimal
    guess is uniform on the other r-q values.
    """
    product = 1
    for i in range(q + 1):
        product *= r - i
    pa = Fraction(product, r ** (q + 1))          # all q+1 distinct
    return 1 - pa + pa * Fraction(1, r - q)       # collisions => automatic win


def safe_float(frac):
    return float(frac)


def one_trial(r, q, rng):
    """Return (won, queries_used) for the adaptive no-group-op strategy.

    Random labels are 128-bit tokens.  Only equality of labels is consulted
    by the strategy; no arithmetic on label values is used.
    """
    exps = [rng.randrange(r) for _ in range(q + 1)]
    token = {}
    labels = []
    for x in exps:
        if x not in token:
            token[x] = rng.getrandbits(128)
        labels.append(token[x])
    reverse = {v: k for k, v in token.items()}
    distinct = len(token)
    if distinct <= q:
        # Query one representative of every visible label class.  All answers
        # (including duplicate-label copies) are thereby known.
        return True, distinct
    # All q+1 labels are distinct.  Query q of them (random order is immaterial).
    order = labels[:]
    rng.shuffle(order)
    known = [reverse[lab] for lab in order[:q]]
    knownset = set(known)
    remaining_label = order[q]
    remaining_exp = reverse[remaining_label]
    # Uniform guess on the allowed complement Z_r \ knownset.
    k = rng.randrange(r - q)
    guess = k
    for used in sorted(knownset):
        if guess >= used:
            guess += 1
    return guess == remaining_exp, q


def bootstrap_ci(rng, n, k, b=BOOT):
    """Percentile bootstrap CI for a Bernoulli proportion (binomial draws)."""
    if k == 0:
        return [0.0, 0.0]
    p = k / n
    draws = sorted(rng.binomialvariate(n, p) / n for _ in range(b))
    return [draws[int(0.025 * b)], draws[int(0.975 * b)] - 0.0]


def main():
    rng = random.Random(SEED)
    brng = random.Random(SEED ^ 0x5EEDB007)
    out = {
        "ok": True,
        "model": "T=0 zero-group-operation adaptive one-more DL boundary regime",
        "seed": SEED,
        "trials_per_cell": TRIALS,
        "bootstrap_resamples": BOOT,
        "bits_r": [[b, r] for b, r in R_BITS],
        "exact_t0_formula": "1 - P_distinct + P_distinct/(r-q), P_distinct=prod_{i=0}^{q}(r-i)/r^(q+1)",
        "cells": {},
    }
    for bits, r in R_BITS:
        assert is_prime(r) and r.bit_length() == bits
        for q in QS:
            wins = 0
            qhist = {}
            for _ in range(TRIALS):
                won, used = one_trial(r, q, rng)
                wins += int(won)
                qhist[used] = qhist.get(used, 0) + 1
            exact = exact_t0_probability(r, q)
            ci = bootstrap_ci(brng, TRIALS, wins)
            key = f"{bits},{q}"
            cells = out["cells"]
            cells[key] = {
                "bits": bits,
                "r": r,
                "q": q,
                "trials": TRIALS,
                "wins": wins,
                "p_hat": wins / TRIALS,
                "bootstrap_ci95": ci,
                "exact_t0_probability": str(exact),
                "exact_t0_float": float(exact),
                "wins_over_exact": (wins / TRIALS) / float(exact) if exact else None,
                "query_histogram": {str(k): v for k, v in sorted(qhist.items())},
                "mean_queries": sum(k * v for k, v in qhist.items()) / TRIALS,
            }
            print(json.dumps({"bits": bits, "q": q, "wins": wins, "trials": TRIALS,
                              "p_hat": wins / TRIALS, "exact": float(exact)}), flush=True)
    print(json.dumps(out, separators=(",", ":")))


if __name__ == "__main__":
    main()
