"""Integral cubic certificate for the asymmetric matching type in the frame (infinity,0,1)."""
from collections import Counter
from itertools import combinations, permutations
from pathlib import Path
import json

from odd_galois_family import (add, chord, cross, determinant, matchings, multiply,
                               neg, norm, one, prime_divisors, scale, subtract, t, zero)

ROWS = (((1,2),(3,4),(5,6)), ((0,2),(3,5),(4,6)), ((0,1),(3,6),(4,5)),
        ((0,1),(2,4),(5,6)), ((0,2),(1,5),(3,6)), ((0,3),(1,2),(4,6)),
        ((0,3),(1,5),(2,4)))
T2 = multiply(t,t)
LABELS = [None,zero,one,T2,subtract(add(t,one),T2),t,subtract(T2,one)]


def chart(labels,i):
    a = labels[i]
    return (one, zero) if a is None else (a,one)


def bracket(a,b):
    return subtract(multiply(a[0],b[1]),multiply(a[1],b[0]))


def frame_value(z,a,b,c):
    # Homogeneous coordinate of z after (a,b,c) -> (infinity,0,1).
    return (multiply(bracket(z,b),bracket(c,a)), multiply(bracket(z,a),bracket(c,b)))


def cert():
    det = lambda rows: determinant(*rows, multiply, subtract, add)
    roots = [t, subtract(T2,scale(one,2)), subtract(subtract(one,t),T2)]
    finite_element = lambda a: a is not None
    labels = LABELS
    sep_norms = [abs(norm(subtract(x,y))) for x,y in combinations(filter(finite_element,labels),2)]
    all_center_data = []
    centers = []
    exceptional = set()
    all_other_dets = []
    for i, row in enumerate(ROWS):
        marked = [j for j in range(7) if i!=j]
        others = Counter()
        for matching in matchings(tuple(marked)):
            chords = [chord(labels[a],labels[b]) for a,b in matching]
            value = det(chords)
            if matching == row:
                assert value == zero
                centers.append(cross(chords[0],chords[1]))
            else:
                nv = abs(norm(value))
                assert nv
                others[nv] += 1
                exceptional.update(prime_divisors(nv))
                all_other_dets.append((i,value))
        assert sum(others.values()) == 14
        all_center_data.append(dict(sorted(others.items())))
    triangles = Counter(abs(norm(det((centers[i],centers[j],centers[k]))))
                        for i,j,k in combinations(range(7),3))
    perms = []
    for perm in permutations(range(7)):
        if all(tuple(sorted(tuple(sorted((perm[a],perm[b]))) for a,b in row)) == ROWS[perm[i]]
               for i,row in enumerate(ROWS)):
            perms.append(perm)
    assert len(perms) == 3
    projective_tests = []
    orbit_change = []
    for perm in perms:
        p = [chart(labels,perm[i]) for i in range(7)]
        defects = [bracket(frame_value(p[i],p[0],p[1],p[2]),chart(labels,i)) for i in range(3,7)]
        projective_tests.append({"perm":perm,"defect_norms":[norm(x) for x in defects]})
        # Determine which conjugate t' gives this presentation of the same unlabelled set.
        n,d = frame_value(p[5],p[0],p[1],p[2])
        matches = [r for r in roots if multiply(d,r) == n]
        assert len(matches) == 1
        orbit_change.append(matches[0])

    exceptional_rows = {}
    for prime in sorted(exceptional):
        roots_mod = [u for u in range(prime) if (u**3+u**2-2*u-1)%prime == 0]
        if roots_mod:
            outcomes = {}
            for u in roots_mod:
                counts = [1]*7
                for i,(a,b,c) in all_other_dets:
                    if (a+b*u+c*u*u)%prime == 0:
                        counts[i] += 1
                outcomes[u] = counts
            exceptional_rows[prime] = outcomes
        else:
            # Cyclic cubic: no linear factor implies irreducibility over F_p.
            counts = [1]*7
            for i,coeff in all_other_dets:
                if all(a%prime==0 for a in coeff):
                    counts[i] += 1
            exceptional_rows[prime] = {"all_roots_in_extension":counts}
    return {"labels":labels, "separation_norms":dict(sorted(Counter(sep_norms).items())),
            "other_determinants":all_center_data, "exceptional":exceptional_rows,
            "center_triangle_norms":dict(sorted(triangles.items())), "centers":centers,
            "combinatorial_automorphisms":projective_tests, "parameter_after_relabelling":orbit_change}


if __name__ == "__main__":
    result = cert()
    Path(__file__).with_suffix(".json").write_text(json.dumps(result,indent=2)+"\n", encoding="utf-8")
    print(json.dumps({k:v for k,v in result.items() if k != "other_determinants"}))
