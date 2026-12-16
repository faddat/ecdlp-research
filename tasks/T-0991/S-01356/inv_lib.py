# Independent method: a 6-set T of F_p is realizable iff some involution of PGL2(F_p) swaps the points of T in three pairs.
import itertools, sys, json, time
from collections import defaultdict
def involutions(p):
    # matrices [[a,b],[c,d]] with trace 0 (a+d=0), up to scalar, det != 0: x -> (a x + b)/(c x - a)
    seen = set(); out = []
    for a in range(p):
        for b in range(p):
            for c in range(p):
                if (-a * a - b * c) % p == 0: continue
                v = (a, b, c)
                # normalise up to scalar
                for s in (a, b, c):
                    if s % p: inv = pow(s, -1, p); break
                n = tuple((x * inv) % p for x in v)
                if n in seen: continue
                seen.add(n); out.append(n)
    return out
def realizable_sets(p):
    R = set()
    for a, b, c in involutions(p):
        pairs = []
        for x in range(p):
            den = (c * x - a) % p
            if den == 0: continue
            y = ((a * x + b) * pow(den, -1, p)) % p
            if y > x: pairs.append((x, y))
        for tri in itertools.combinations(pairs, 3):
            pts = tuple(sorted(sum(tri, ())))
            if len(set(pts)) == 6: R.add(pts)
    return R
def histogram(p, R):
    if p < 7: return None
    h = [0] * 8
    for T in itertools.combinations(range(p), 7):
        cnt = 0
        for i in range(7):
            if T[:i] + T[i + 1:] in R: cnt += 1
        h[cnt] += 1
    return h
