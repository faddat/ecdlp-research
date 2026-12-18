"""Deterministic verifier for R32.1 (T-1479): canonical balanced GLV representatives on j=0 CM
curves, their timing/Hamming-weight leak fibers, the Shoup-budget success bounds, and the
attainment of those bounds by the explicit adversaries formalised in the Lean 4 artifact.

Pure Python standard library, no network, deterministic, runs in well under one second.
Every table is recomputed from scratch and then compared against the tables hardcoded in the
Lean file; the script fails loudly on any mismatch.
"""
import json
from collections import Counter
from math import comb

# Tables as they appear in the Lean artifact (repTable7 / repTable13 / repTable19).
LEAN_TABLES = {
    7: [(0, 0), (1, 0), (0, 1), (1, 1), (-1, -1), (0, -1), (-1, 0)],
    13: [(0, 0), (1, 0), (-1, 1), (0, 1), (1, 1), (2, 1), (-1, -2), (1, 2), (-2, -1),
         (-1, -1), (0, -1), (1, -1), (-1, 0)],
    19: [(0, 0), (1, 0), (2, 0), (-2, -2), (-1, -2), (0, -2), (-1, 1), (0, 1), (1, 1), (2, 1),
         (-2, -1), (-1, -1), (0, -1), (1, -1), (0, 2), (1, 2), (2, 2), (-2, 0), (-1, 0)],
}
LEAN_FIBERS = {
    7: {(0, 0): 1, (0, 1): 2, (1, 0): 2, (1, 1): 2},
    13: {(0, 0): 1, (0, 1): 2, (1, 0): 2, (1, 1): 8},
    19: {(0, 0): 1, (0, 1): 4, (1, 0): 4, (1, 1): 10},
}
LEAN_U = {7: [7, 7, 7, 7, 7], 13: [7, 9, 12, 13, 13], 19: [7, 13, 16, 19, 19]}
LEAN_PLAIN = {11: {0: 1, 1: 4, 2: 5, 3: 1}, 17: {0: 1, 1: 5, 2: 6, 3: 4, 4: 1}}


def popcount(n):
    return bin(abs(n)).count("1")


def lam_of(r):
    roots = sorted(x for x in range(r) if x != 1 and (x * x + x + 1) % r == 0)
    return roots[0] if roots else None


def canonical_reps(r, lam):
    """Minimal Eisenstein norm a^2 - a*b + b^2, ties: min max(|a|,|b|), then lexicographic."""
    best = {}
    for a in range(-r, r + 1):
        for b in range(-r, r + 1):
            n = (a + b * lam) % r
            key = (a * a - a * b + b * b, max(abs(a), abs(b)), a, b)
            if n not in best or key < best[n]:
                best[n] = key
    return [(best[n][2], best[n][3]) for n in range(r)]


def named_count(fibers, reps, adversary):
    """Scalars an explicit adversary names: |fiber ∩ ({queries} ∪ {out})| summed over fibers."""
    total = 0
    for leak, members in fibers.items():
        q, out = adversary.get(leak, ([], None))
        named = set(q) | ({out} if out is not None else set())
        total += len(set(members) & named)
    return total


out = {"ok": True, "checks": {}}

for r in (7, 13, 19):
    lam = lam_of(r)
    assert lam is not None, f"r={r} must admit a primitive cube root of unity"
    assert (lam * lam + lam + 1) % r == 0
    reps = canonical_reps(r, lam)
    assert reps == LEAN_TABLES[r], f"r={r}: recomputed table differs from the Lean table"
    for n, (a, b) in enumerate(reps):
        assert (a + b * lam) % r == n, f"r={r}: representative of {n} is not congruent"
    hist = Counter((popcount(a), popcount(b)) for a, b in reps)
    assert dict(hist) == LEAN_FIBERS[r], f"r={r}: leak fibers differ from the Lean statement"
    assert sum(hist.values()) == r
    # Shoup budget: T group operations afford N = C(T+2,2) truthful equality tests,
    # so at most min(m, N+1) scalars of a fiber of size m can be named.
    u = [sum(min(m, comb(T + 2, 2) + 1) for m in hist.values()) for T in range(5)]
    assert u == LEAN_U[r], f"r={r}: U_T sequence {u} differs from {LEAN_U[r]}"
    # Maximum-posterior single guess = number of nonempty fibers.
    assert sum(min(m, 1) for m in hist.values()) == len(hist)
    out["checks"][f"r{r}"] = {
        "lambda": lam, "fibers": {f"{k[0]}{k[1]}": v for k, v in sorted(hist.items())},
        "U_T": u, "max_posterior_successes": len(hist),
    }

# Attainment of the bounds by the explicit adversaries of the Lean artifact.
fibers13 = {}
for n, (a, b) in enumerate(LEAN_TABLES[13]):
    fibers13.setdefault((popcount(a), popcount(b)), []).append(n)
adv13_T1 = {(0, 0): ([0, 0, 0], 0), (1, 0): ([1, 1, 1], 12), (0, 1): ([3, 3, 3], 10),
            (1, 1): ([2, 4, 5], 6)}
got13 = named_count(fibers13, LEAN_TABLES[13], adv13_T1)
assert got13 == 9, f"r=13 T=1 attainment: {got13} != 9"

fibers19 = {}
for n, (a, b) in enumerate(LEAN_TABLES[19]):
    fibers19.setdefault((popcount(a), popcount(b)), []).append(n)
adv19_T2 = {(0, 0): ([0, 0, 0, 0, 0, 0], 0), (1, 0): ([1, 2, 17, 17, 17, 17], 18),
            (0, 1): ([5, 7, 12, 12, 12, 12], 14), (1, 1): ([3, 4, 6, 8, 9, 10], 11)}
got19 = named_count(fibers19, LEAN_TABLES[19], adv19_T2)
assert got19 == 16, f"r=19 T=2 attainment: {got19} != 16"
out["checks"]["attainment"] = {"r13_T1": got13, "r19_T2": got19}

# Degenerate controls: r = 2 mod 3 has no primitive cube root of unity.
for r in (11, 17):
    assert lam_of(r) is None, f"r={r} must have no primitive cube root of unity"
    hist = Counter(popcount(n) for n in range(r))
    assert dict(hist) == LEAN_PLAIN[r], f"r={r}: plain popcount fibers differ"
    out["checks"][f"r{r}_degenerate"] = {k: v for k, v in sorted(hist.items())}

out["u_r7"] = out["checks"]["r7"]["U_T"]
out["u_r13"] = out["checks"]["r13"]["U_T"]
out["u_r19"] = out["checks"]["r19"]["U_T"]
out["max_posterior_successes"] = 4
out["attain_r13_T1"] = got13
out["attain_r19_T2"] = got19

print(json.dumps(out, sort_keys=True))
