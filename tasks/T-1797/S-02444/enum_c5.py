#!/usr/bin/env python3
"""T-1797: exact enumeration of interval-indecomposable jump-index pairings.

Definition (S-02209, verified): a lag-2k fruitless cycle of the negation walk
corresponds, at leading order in 1/J, to a pairing of the 2k step positions
{0,...,2k-1} into k pairs such that
  (a) paired positions carry opposite suffix sign products d_s + d_s' = 0
  (b) the pairing is interval-indecomposable: no proper contiguous
      even-length subsegment [i, j) of the 2k positions is closed under the
      pairing (else a shorter lag repeat is detected first).
N_k = number of interval-indecomposable pairings; c_k = N_k / 2^(k-1) under
rate(lag 2k) = c_k / (2 J^k).

This script enumerates ALL pairings of 2k positions by recursive matching of
position 0 and keeps only the indecomposable ones, first validating
N_1..N_4 = 1, 1, 4, 27 (published values), then computing N_5.
"""
import itertools, json

def pairings(items):
    """All perfect matchings of a list, as frozensets of pairs (positions sorted)."""
    items = tuple(items)
    if not items:
        yield frozenset()
        return
    a, rest = items[0], items[1:]
    for i in range(len(rest)):
        b = rest[i]
        inner = rest[:i] + rest[i+1:]
        for sub in pairings(inner):
            yield frozenset([(a, b)]) | sub

def indecomposable(pairs, n):
    """No proper contiguous even-length subsegment closed under the pairing."""
    for start in range(0, n - 1):
        s = set()
        ok = True
        for end in range(start + 2, n + 1, 2):
            # segment positions start..end-1
            seg = set(range(start, end))
            if all((a in seg) == (b in seg) for a, b in pairs):
                if (end - start) < n:  # proper
                    return False
    return True

def main():
    out = {}
    for k in range(1, 7):
        n = 2 * k
        total = 0; indec = []
        for pr in pairings(range(n)):
            total += 1
            if indecomposable(pr, n):
                indec.append(sorted(pr))
        out[k] = {"n_positions": n, "total_pairings": total,
                  "N_k": len(indec), "c_k": len(indec) / 2 ** (k - 1)}
        print(k, total, len(indec), "c_k =", len(indec) / 2 ** (k - 1))
    ok = (out[1]["N_k"], out[2]["N_k"], out[3]["N_k"], out[4]["N_k"]) == (1, 1, 4, 27)
    res = {"ok": bool(ok), "N_5": out[5]["N_k"], "c_5": out[5]["c_k"],
           "cells": {str(k): v for k, v in out.items()}}
    print("ECDLP_RESULT_JSON: " + json.dumps(res))
    return res

if __name__ == "__main__":
    main()
