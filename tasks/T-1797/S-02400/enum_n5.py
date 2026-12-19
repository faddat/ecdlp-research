#!/usr/bin/env python3
"""Exact enumeration of indecomposable pairings N_k (S-02209 definition).

A pairing of the 2k step positions 1..2k partitions them into k unordered pairs.
Interval-indecomposable: no proper contiguous even-length subsegment
[i..j] (j-i+1 even, 0 < j-i+1 < 2k) is closed under the pairing (every member's
partner also lies in the subsegment). Such a subsegment would itself be a
shorter fruitless cycle detected first.

Brute force over all (2k-1)!! pairings. Validate k = 1..4 against the verified
N = 1, 1, 4, 27, then report N_5.
"""
import itertools, json, sys

def pairings(items):
    items = list(items)
    if not items:
        yield []
        return
    first = items[0]
    for i in range(1, len(items)):
        partner = items[i]
        rest = [x for x in items[1:] if x != partner]
        for p in pairings(rest):
            yield [(first, partner)] + p

def indecomposable(n, pairing):
    partner = {}
    for a, b in pairing:
        partner[a] = b; partner[b] = a
    for length in range(2, n, 2):
        for start in range(1, n - length + 2):
            seg = range(start, start + length)
            if all(start <= partner[x] <= start + length - 1 for x in seg):
                return False
    return True

def count(k):
    n = 2 * k
    tot = 0
    for p in pairings(range(1, n + 1)):
        if indecomposable(n, p):
            tot += 1
    return tot

def main():
    res = {}
    for k in range(1, 6):
        res[k] = count(k)
    print(json.dumps({"N_1": res[1], "N_2": res[2], "N_3": res[3], "N_4": res[4],
                      "N_5": res[5],
                      "total_pairings": [math_fact := __import__("math").prod(range(1, 2*k, 2)) for k in range(1, 6)]}))
    assert [res[1], res[2], res[3], res[4]] == [1, 1, 4, 27], res
    print("VALIDATED N_1..N_4 = 1,1,4,27 ; N_5 =", res[5], "; c_5 = N_5/2^4 =", res[5]/16)

if __name__ == "__main__":
    main()
