"""Compare direct point and orbit sampling on small smooth plane cubics."""

import json
from collections import Counter, defaultdict
from fractions import Fraction


def points(p, b):
    return [None] + [(x,y) for x in range(p) for y in range(p)
                     if (y*y-x**3-b) % p == 0]


def add(P, R, p):
    if P is None:
        return R
    if R is None:
        return P
    x,y = P
    u,v = R
    if x == u and (y+v) % p == 0:
        return None
    slope = (3*x*x*pow(2*y,-1,p) if P == R else
             (v-y)*pow(u-x,-1,p)) % p
    t = (slope*slope-x-u) % p
    return t, (slope*(x-t)-y) % p


def label(P, p):
    return "O" if P is None else str(pow(P[0],3,p))


def collision(histogram, total):
    return Fraction(sum(v*v for v in histogram.values()), total*total)


def check_curve(p, b):
    group = points(p,b)
    n = len(group)
    fibers = defaultdict(list)
    for P in group:
        fibers[label(P,p)].append(P)
    zeta = next(w for w in range(2,p) if pow(w,3,p) == 1)
    for orbit in fibers.values():
        P = orbit[0]
        if P is None:
            assert orbit == [None]
        else:
            x,y = P
            assert set(orbit) == {(x*pow(zeta,i,p)%p, sign*y%p)
                                  for i in range(3) for sign in (-1,1)}
    X, Y = "0", str((-b)%p)
    J = 5+4*(X in fibers)+3*(Y in fibers)
    assert 6*len(fibers)==n+J
    comparisons = targets = law_equal = cp_equal = cp_above = 0
    cases = []
    for m in sorted(set(range(1,13)) | {n}):
        multiples = {}
        for P in group:
            Q = None
            for _ in range(m):
                Q = add(Q,P,p)
            multiples[P] = Q
        image = set(multiples.values())
        k = sum(Q is None for Q in multiples.values())
        h = len(image)
        assert k*h==n
        direct_points = Counter(label(Q,p) for Q in multiples.values())
        direct_orbits = Counter()
        for orbit in fibers.values():
            images_of_orbit = {label(multiples[P],p) for P in orbit}
            assert len(images_of_orbit)==1
            direct_orbits[images_of_orbit.pop()] += 1
        correction = Counter({"O":5})
        if X in fibers:
            correction["O" if m%3==0 else X] += 4
        if Y in fibers:
            correction["O" if m%2==0 else Y] += 3
        B = C = F = 0
        table = []
        for t,orbit in fibers.items():
            s = len(orbit)
            inside = orbit[0] in image
            assert all((P in image)==inside for P in orbit)
            e = correction[t]
            assert direct_points[t] == k*s*inside
            assert 6*direct_orbits[t] == k*s*inside+e
            if inside:
                B += s*s
                C += s*e
                F += e*e
            table.append([t,s,direct_orbits[t],direct_points[t]])
            targets += 1
        u = collision(direct_orbits,len(fibers))
        v = collision(direct_points,n)
        assert u == Fraction(k*k*B+2*k*C+F,(n+J)**2)
        assert v == Fraction(B,h*h)
        same = all(direct_orbits[t]*n==direct_points[t]*len(fibers) for t in fibers)
        assert same == (h==1)
        assert (u==v) == (h*h*(2*k*C+F)==B*(2*n*J+J*J))
        assert (u==v) == (h==1) and u<=v
        law_equal += same
        cp_equal += u==v
        cp_above += u>v
        comparisons += 1
        if (p,b,m) in [(7,1,2),(7,1,3),(7,1,1),(7,1,n),(31,1,2)]:
            cases.append({"p":p,"b":b,"m":m,"N":n,"k":k,"targets":table,
                          "collision_orbits":str(u),"collision_points":str(v)})
    return comparisons,targets,law_equal,cp_equal,cp_above,cases


def main():
    totals = [0]*5
    examples = []
    models = 0
    for p in (7,13,19,31,37,43):
        for b in range(1,p):
            *counts, cases = check_curve(p,b)
            totals = [x+y for x,y in zip(totals,counts)]
            examples.extend(cases)
            models += 1
    print(json.dumps({"ok":True,"models":models,"maps":totals[0],
                      "target_checks":totals[1],"equal_laws":totals[2],
                      "equal_collisions":totals[3],"orbit_collision_larger":totals[4],
                      "examples":examples},sort_keys=True))


if __name__ == "__main__":
    main()
