#!/usr/bin/env python3
"""Independent enumeration of interval-indecomposable perfect matchings of
positions 1..2k (S-02209's N_k). A matching is a set of k pairs covering all
positions; it is decomposable if some proper contiguous even-length
subsegment [i..j] (length >= 2) is closed under the matching (every position
in the segment is paired inside it). N_k = count of matchings with no such
proper closed segment. Pure recursion over canonical pair structures;
no reference to the prior implementation."""
import sys
from functools import lru_cache
from itertools import combinations

def matchings(k):
    """all perfect matchings of 2k positions as frozenset of pairs"""
    n = 2*k
    pos = list(range(n))
    def rec(remaining):
        if not remaining:
            yield frozenset()
            return
        first = remaining[0]
        rest = remaining[1:]
        for partner in rest:
            rem2 = [x for x in rest if x != partner]
            for m in rec(rem2):
                yield frozenset([(first, partner)]) | m
    yield from rec(pos)

def closed_segments(matching, n):
    """lengths of contiguous closed even segments (proper: length < n)"""
    segs = []
    for i in range(0, n, 1):
        for j in range(i+1, n, 2):  # even length: j-i+1 even -> i..j inclusive
            seg = set(range(i, j+1))
            if all((a in seg and b in seg) for (a, b) in matching
                   if a in seg or b in seg):
                if len(seg) < n:
                    segs.append((i, j))
    return segs

def N(k):
    n = 2*k
    cnt = 0
    for m in matchings(k):
        if not closed_segments(m, n):
            cnt += 1
    return cnt

if __name__ == '__main__':
    out = {}
    for k in range(1, 6):
        out[k] = N(k)
        print(f"N_{k} = {out[k]}", flush=True)
    print("c_k = N_k / 2^(k-1):", {k: out[k]/2**(k-1) for k in out})
    print("PREDICTION c_5 =", out[5]/16)
