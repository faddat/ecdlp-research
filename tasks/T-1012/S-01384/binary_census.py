"""Conic centers for the seven nonzero elements of a binary three-space.

Parameters t label [1:t:t²], and q labels infinity. "Scalar" acts on three-spaces
by multiplication by Fq^*. "Projective" is ambient PGL(2,q) equivalence restricted
to these seven-sets. The latter group need not preserve the family as a whole.
Each space occurs once by uniqueness of the reduced binary echelon basis.
Each ordered triple is taken to (infinity,0,1) by a unique projectivity, so
two sets have the same least normalized image exactly when they are equivalent.
For a fixed normalized image, the transformations producing it are a coset of
the stabilizer. Independent direct point-line incidence checks run on a
representative of every scalar orbit.

For a nonzero omitted a, translation by a pairs the six remaining labels in
three chords. Each chord (v,v+a) has equation v(v+a) X + a Y + Z = 0, so its
center is [0:1:a] on the tangent X=0 at infinity. The other centers are
computed geometrically. The reported totals count distinct projective points.
"""

from collections import Counter, defaultdict
from itertools import combinations, permutations, product
from math import prod
from time import perf_counter


MODULI = {8: 0b1011, 16: 0b10011, 32: 0b100101, 64: 0b1000011, 128: 0b10000011}


def field(q):
    modulus = MODULI[q]

    def multiply(a, b):
        c = 0
        while b:
            if b & 1:
                c ^= a
            a <<= 1
            if a & q:
                a ^= modulus
            b >>= 1
        return c

    mul = [[multiply(a, b) for b in range(q)] for a in range(q)]
    inv = [None] + [row.index(1) for row in mul[1:]]
    return mul, inv


def subspaces(q):
    """Use the highest nonzero bit of each row as its pivot, in increasing order."""
    m = q.bit_length() - 1
    for pivots in combinations(range(m), 3):
        rows = []
        for i in pivots:
            choices = [1 << i]
            for j in range(i):
                if j not in pivots:
                    choices += [v ^ (1 << j) for v in choices]
            rows.append(choices)
        for a, b, c in product(*rows):
            yield tuple(sorted((a, b, c, a ^ b, a ^ c, b ^ c, a ^ b ^ c)))


def pairings(labels):
    if not labels:
        yield ()
        return
    a, *tail = labels
    for i, b in enumerate(tail):
        for remaining in pairings(tail[:i] + tail[i+1:]):
            yield ((a, b),) + remaining


MATCHINGS = tuple(pairings(range(6)))


def centers(seven, mul, inv):
    """Use intersections of three projective chord lines, with normalized centers."""
    all_centers = set()
    faces = {}
    for omitted in seven:
        six = tuple(t for t in seven if t != omitted)
        found = set()
        for (i, j), (k, l), (m, n) in MATCHINGS:
            a, b, c, d, e, f = six[i], six[j], six[k], six[l], six[m], six[n]
            # The chord (a,b) has equation ab X + (a+b) Y + Z = 0.
            p, s = mul[a][b], a ^ b
            h, t = mul[c][d], c ^ d
            x, y, z = s ^ t, p ^ h, mul[p][t] ^ mul[s][h]
            if mul[mul[e][f]][x] ^ mul[e ^ f][y] ^ z:
                continue
            scale = inv[x or y or z]
            point = (mul[scale][x], mul[scale][y], mul[scale][z])
            if point in found or mul[point[0]][point[2]] == mul[point[1]][point[1]]:
                raise ArithmeticError("Repeated center within a deletion or center on the conic")
            found.add(point)
        if (0, 1, omitted) not in found or len(all_centers & found):
            raise ArithmeticError("Missing tangent-line center or repeated center across deletions")
        all_centers.update(found)
        faces[omitted] = found
    return faces


def plane_centers(seven, mul):
    """Scan every projective plane point using the 21 chord equations directly."""
    q = len(mul)
    chords = [(a, b, mul[a][b], a ^ b) for a, b in combinations(seven, 2)]
    faces = {v: set() for v in seven}
    plane = ([(1, b, c) for b in range(q) for c in range(q)] +
             [(0, 1, c) for c in range(q)] + [(0, 0, 1)])
    for x, y, z in plane:
        if mul[x][z] == mul[y][y]:
            continue
        incident = [(a, b) for a, b, p, s in chords if (mul[p][x] ^ mul[s][y] ^ z) == 0]
        if len(incident) < 3:
            continue
        covered = {v for chord in incident for v in chord}
        if len(incident) != 3 or len(covered) != 6:
            raise ArithmeticError("Unexpected chord incidence at off-conic point")
        omitted, = set(seven) - covered
        faces[omitted].add((x, y, z))
    return faces


def projective_key(seven, mul, inv):
    """Canonical image with frame (infinity,0,1), and order of ambient stabilizer."""
    images = Counter()
    for a, b, c in permutations(seven, 3):
        # The unique transformation taking a,b,c to infinity,0,1.
        ratio = mul[c ^ a][inv[c ^ b]]
        tail = tuple(sorted(mul[ratio][mul[t ^ b][inv[t ^ a]]]
                            for t in seven if t != a and t != b and t != c))
        images[tail] += 1
    key = min(images)
    if len(set(images.values())) != 1 or len(images) * images[key] != 210:
        raise ArithmeticError("Inconsistent projective stabilizer count")
    return key, images[key]


def census(q):
    mul, inv = field(q)
    spaces = set(subspaces(q))
    total = prod(q - i for i in (1, 2, 4)) // (7 * 6 * 4)
    if len(spaces) != total or len(MATCHINGS) != 15:
        raise ArithmeticError("Incomplete enumeration")
    direct = {}
    for s in spaces:
        profile = tuple(sorted(map(len, centers(s, mul, inv).values())))
        direct[s] = sum(profile), profile
    spectrum = Counter(n for n, _ in direct.values())
    profiles = Counter(profile for _, profile in direct.values())
    scalar_counts, projective_counts = Counter(), Counter()
    projective = {}
    left = set(spaces)
    while left:
        s = min(left)
        orbit = {tuple(sorted(mul[u][x] for x in s)) for u in range(1, q)}
        if not orbit <= left or any(direct[v] != direct[s] for v in orbit):
            raise ArithmeticError("Scalar orbit partition or invariance failed")
        if plane_centers(s, mul) != centers(s, mul, inv):
            raise ArithmeticError("Point-line census disagrees with the matching census")
        left.difference_update(orbit)
        n = direct[s][0]
        scalar_counts[n] += 1
        key, stabilizer = projective_key(s, mul, inv)
        if key in projective:
            old_n, old_stab, old_rep, count = projective[key]
            if (n, stabilizer) != (old_n, old_stab):
                raise ArithmeticError("Projective invariance failed")
            projective[key] = (n, stabilizer, old_rep, count + len(orbit))
        else:
            projective[key] = (n, stabilizer, s, len(orbit))
            projective_counts[n] += 1
    strata = defaultdict(Counter)
    for n, stabilizer, _, raw in projective.values():
        strata[n][stabilizer, raw] += 1
    spectrum_rows = [(n, spectrum[n], scalar_counts[n], projective_counts[n])
                     for n in sorted(spectrum)]
    witness = min((s for s, (n, _) in direct.items() if n == 7), default=None)
    return spectrum_rows, dict(sorted(profiles.items())), dict(sorted(strata.items())), witness


def main():
    first = None
    for q in MODULI:
        start = perf_counter()
        rows, profiles, strata, witness = census(q)
        print(f"q={q} modulus={MODULI[q]:#b} (centers,raw,scalar,projective)={rows}", flush=True)
        print(f"  face profiles={profiles}", flush=True)
        print(f"  ambient classes by (stabilizer order, selected raw size)={strata}", flush=True)
        print(f"  tight example={witness} seconds={perf_counter()-start:.3f}", flush=True)
        if witness is not None and first is None:
            first = q
        if q >= 64 and first is not None:
            break
    if first is None:
        raise RuntimeError("Threshold not found")
    print(f"First binary field for total seven in this family: {first}")


if __name__ == "__main__":
    main()
