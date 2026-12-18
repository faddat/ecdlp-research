"""Verify quotient period formulas on synthetic curves and finite rank-two modules."""

import json
from itertools import combinations
from math import gcd


def graph_periods(image):
    """Count periodic vertices by their first-return time using the plain graph."""
    spectrum = {}
    for start in image:
        seen = set()
        current = start
        while current not in seen:
            seen.add(current)
            current = image[current]
        if current == start:
            spectrum[len(seen)] = spectrum.get(len(seen), 0) + 1
    return spectrum


def add(P, Q, p):
    if P is None or Q is None:
        return Q if P is None else P
    x, y = P
    u, v = Q
    if x == u and (y+v) % p == 0:
        return None
    slope = (3*x*x*pow(2*y, -1, p) if x == u
             else (v-y)*pow(u-x, -1, p)) % p
    z = (slope*slope-x-u) % p
    return z, (slope*(x-z)-y) % p


def curve(p, b, ms):
    points = [None] + [(x,y) for x in range(p) for y in range(p)
                       if (y*y-x**3-b) % p == 0]
    N = len(points)
    roots = [v for v in range(1,p) if pow(v,3,p) == 1]
    assert len(roots) == 3
    orbit_multiset = {P: ([None]*6 if P is None else
                          [(P[0]*v % p, P[1]*sign % p) for v in roots for sign in (-1,1)])
                      for P in points}
    quotient = lambda P: p if P is None else pow(P[0],3,p)
    lifts = {quotient(P): P for P in points}
    multiples = {}
    orders = {}
    for P in points:
        row = [None]
        Q = P
        while Q is not None:
            row.append(Q)
            Q = add(P, Q, p)
        orders[P] = len(row)
        assert N % len(row) == 0
        multiples[P] = row

    def scalar(P, a):
        return multiples[P][a % orders[P]]

    period_cells = 0
    examples = []
    for m in ms:
        image = {t:quotient(scalar(P,m)) for t,P in lifts.items()}
        observed = graph_periods(image)
        counted = {}
        for n in range(1,len(image)+1):
            s = pow(m,n,N)
            incidences = sum(orbit_multiset[P].count(scalar(P,s)) for P in points)
            assert incidences % 6 == 0
            fixed = incidences // 6
            counted[n] = fixed-sum(k for d,k in counted.items() if n % d == 0)
            assert counted[n] == observed.get(n,0) and counted[n] % n == 0
            period_cells += 1
        nperiodic = sum(observed.values())
        assert nperiodic == sum(gcd(orders[P],m)==1 for P in lifts.values())
        good = [P for P in points if gcd(orders[P],m) == 1]
        two_torsion = sum(scalar(P,2) is None for P in good)
        rotation_fixed = sum(P is None or P[0] == 0 for P in good)
        assert 6*nperiodic == len(good)+two_torsion+2*rotation_fixed+2
        if N > 3 and all(N % k for k in range(2, int(N**0.5)+1)):
            predicted = {1:1}
            if m % N:
                v = pow(m,6,N)
                k = 1
                while v != 1:
                    v = v*pow(m,6,N) % N
                    k += 1
                predicted[k] = predicted.get(k,0) + (N-1)//6
            assert predicted == observed
        if ((p,b,m) in {(7,3,2), (31,1,2), (31,1,5), (37,1,2), (37,1,5)}
                or (len(observed)>=3 and not examples)):
            examples.append(dict(p=p,b=b,m=m,group_order=N,quotient_size=len(image),
                                 exact_period_points=observed,strictly_preperiodic=len(image)-nperiodic))
    return period_cells, examples


def module_test(d, e):
    """The order-six matrix [[0,1],[-1,1]] acts on the square module."""
    G = [(x,y) for x in range(d) for y in range(e)]
    matrices = []
    M = (1,0,0,1)
    for _ in range(6):
        matrices.append(M)
        a,b,c,f = M
        M = (c,f,c-a,f-b) if e == d else (-a,-b,-c,-f)
    assert M == (1,0,0,1)
    checked = 0
    for s in range(13):
        for a,b,c,f in matrices:
            actual = sum(((s-a)*x-b*y) % d == 0 and
                         (-c*x+(s-f)*y) % e == 0 for x,y in G)
            columns = [(d,0),(0,e),(s-a,-c),(-b,s-f)]
            expected = gcd(*(x*v-y*u for (x,y),(u,v) in combinations(columns,2)))
            assert actual == expected
            checked += 1
    return checked


def main():
    ms = range(1,13)
    geometries = 0
    period_cells = 0
    examples = []
    varied = None
    for p in (7,13,19,31,37,43):
        for b in range(1,p):
            cells, cases = curve(p,b,ms)
            geometries += 1
            period_cells += cells
            for entry in cases:
                if len(entry["exact_period_points"]) >= 3 and varied is None:
                    varied = entry
                if (p,b,entry["m"]) in {(7,3,2), (31,1,2), (31,1,5)}:
                    examples.append(entry)
    if varied is not None and varied not in examples:
        examples.append(varied)
    smith_checks = sum(module_test(d,e) for d,e in
                       [(1,1),(2,2),(3,3),(4,4),(5,5),(6,6),(1,5),(2,6),(3,9)])
    print(json.dumps(dict(ok=True, curves=geometries, maps=geometries*len(ms),
                          exact_period_cells=period_cells, matrix_kernel_checks=smith_checks,
                          examples=examples)))


if __name__ == "__main__":
    main()
