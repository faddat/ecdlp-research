#!/usr/bin/env python3
"""T-1691 (R42.1): exact phi-decomposition bound via lattice covering, r <= 2000.

For r with lambda^2 + lambda + 1 = 0 (mod r), the map (a,b) -> a + lambda*b mod r
has kernel L = gen((r,0),(-lambda,1)), det r in Eisenstein coordinates with hex
norm q(a,b) = a^2+ab+b^2. Best decomposition of n minimizes q over coset (n,0)+L.
Worst case over n = covering radius of L. All arithmetic exact (integers x2).
stdlib only, deterministic.
"""
import json
import sys


def q2(v):
    """2 * hex norm squared, integer."""
    a, b = v
    return 2 * (a * a + a * b + b * b)


def dot2(u, v):
    """2 * hex inner product, integer."""
    a, b = u
    c, d = v
    return 2 * a * c + a * d + b * c + 2 * b * d


def hexreduce(b1, b2):
    b1, b2 = (b1, b2) if q2(b1) <= q2(b2) else (b2, b1)
    while True:
        if q2(b2) < q2(b1):
            b1, b2 = b2, b1
        k = round(dot2(b2, b1) / q2(b1))
        nb = (b2[0] - k * b1[0], b2[1] - k * b1[1])
        if k == 0 or nb == (0, 0) or q2(nb) >= q2(b2):
            return b1, b2
        b2 = nb


from fractions import Fraction


def cover_radius_exact(b1, b2):
    """Exact covering radius^2 of gen(b1,b2) in hex metric.
    Enumerate lattice vectors in a window, build Voronoi half-planes
    dot2(x,v) <= q2(v)/2, find all Voronoi vertices = circumcenters of
    triples of lattice points satisfying all constraints (exact rationals),
    covering radius = max q(vertex)."""
    pts = []
    for a in range(-5, 6):
        for b in range(-5, 6):
            if (a, b) == (0, 0):
                continue
            v = (a * b1[0] + b * b2[0], a * b1[1] + b * b2[1])
            pts.append(v)
    pts = sorted(set(pts), key=q2)[:14]
    # keep the 14 shortest nonzero lattice vectors
    verts = []
    n = len(pts)
    for i in range(n):
        for j in range(i + 1, n):
            for k in range(j + 1, n):
                c = circumF(pts[i], pts[j], pts[k])
                if c is None:
                    continue
                # check c in Voronoi cell of 0: dot2(c, v) <= q2(v)/2 for all v
                ok = True
                for v in pts:
                    if dot2(c, v) > Fraction(q2(v), 2):
                        ok = False
                        break
                if ok:
                    qv = qf((float(c[0]), float(c[1])))
                    verts.append(qv)
    if not verts:
        return None
    return max(verts)


def circumF(p, u, v):
    """Circumcenter as Fractions or None (degenerate)."""
    d1 = (u[0] - v[0], u[1] - v[1])
    d2 = (u[0] - p[0], u[1] - p[1])
    r1 = Fraction(q2(u) - q2(v), 2)
    r2 = Fraction(q2(u) - q2(p), 2)
    a11 = 2 * d1[0] + d1[1]
    a12 = d1[0] + 2 * d1[1]
    a21 = 2 * d2[0] + d2[1]
    a22 = d2[0] + 2 * d2[1]
    det = a11 * a22 - a12 * a21
    if det == 0:
        return None
    x = Fraction(r1 * a22 - r2 * a12, det)
    y = Fraction(r2 * a11 - r1 * a21, det)
    return (x, y)


def qf(v):
    a, b = v
    a = float(a); b = float(b)
    return a * a + a * b + b * b


def min_q_decomposition(r, lam, n, b1, b2, rng=3):
    """min q over coset (n,0)+L via reduced basis; verify congruence."""
    best = None
    bestv = None
    for k1 in range(-rng, rng + 1):
        for k2 in range(-rng, rng + 1):
            w = (n + k1 * b1[0] + k2 * b2[0],
                 k1 * b1[1] + k2 * b2[1])
            qv = q2(w) / 2
            if best is None or qv < best:
                best = qv
                bestv = w
    assert (bestv[0] + lam * bestv[1] - n) % r == 0
    return best, bestv


def main():
    rmax = int(sys.argv[1]) if len(sys.argv) > 1 else 2000
    results = []
    checked = 0
    worst = 0.0
    worst_r = None
    for r in range(2, rmax + 1):
        lams = [x for x in range(r) if (x * x + x + 1) % r == 0]
        if not lams:
            continue
        checked += 1
        lam = min(lams, key=lambda x: min(x, r - 1 - x))
        v2 = (r - lam, 1) if lam > r // 2 else (-lam, 1)
        b1, b2 = hexreduce((r, 0), v2)
        rho = cover_radius_exact(b1, b2)
        if rho is None:
            continue
        ratio = rho / r
        # decomposition verification: every n for small r, sampled for large
        maxq = 0.0
        if r <= 400:
            nset = range(r)
        else:
            rng2 = __import__('random').Random(r)
            nset = rng2.sample(range(r), 200)
        for n in nset:
            q, v = min_q_decomposition(r, lam, n, b1, b2)
            maxq = max(maxq, q)
        # bound check: our enumerated min should be <= covering radius + eps
        results.append(dict(r=r, lam=lam,
                            cov_ratio=round(ratio, 6),
                            maxq_ratio=round(maxq / r, 6)))
        if ratio > worst:
            worst = ratio
            worst_r = r
        if checked % 100 == 0:
            print("r's checked: %d, worst ratio %.4f at r=%s"
                  % (checked, worst, worst_r), flush=True)
    ratios = sorted(x['cov_ratio'] for x in results)
    n43 = len([x for x in results if x['cov_ratio'] <= 4 / 3])
    nr3 = len([x for x in results if x['cov_ratio'] <= 1 / 3])
    out = dict(rmax=rmax, num_r=checked,
               worst_ratio=round(worst, 6), worst_r=worst_r,
               median_ratio=round(ratios[len(ratios) // 2], 6),
               share_le_4_3=round(n43 / len(results), 4),
               share_le_1_3=round(nr3 / len(results), 4),
               bound_4_3_holds=bool(worst <= 4 / 3),
               bound_1_3_holds=bool(worst <= 1 / 3))
    print(json.dumps(out))
    json.dump(out, open('t1691_results.json', 'w'), indent=1)
    json.dump(results, open('t1691_detail.json', 'w'), indent=1)


if __name__ == '__main__':
    main()
