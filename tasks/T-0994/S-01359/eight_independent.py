"""Count projective eight-sets avoiding three concurrent disjoint conic chords."""

import json
from itertools import combinations, count
from math import isqrt, perm
from time import perf_counter


def matchings(indices):
    if not indices:
        yield ()
        return
    first, *rest = indices
    for i, second in enumerate(rest):
        for matching in matchings(rest[:i] + rest[i + 1:]):
            yield ((first, second),) + matching


PAIRINGS = tuple(matchings(list(range(6))))


def chord_rows(p):
    # Homogeneous (s:t) coordinates, with the point indexed by p at infinity.
    points = [(x, 1) for x in range(p)] + [(1, 0)]
    return [[(t * v, (s * v + t * u) % p, s * u % p) for u, v in points]
            for s, t in points]


def avoids(six, chords, p):
    for pairs in PAIRINGS:
        (a, b, c), (d, e, f), (g, h, k) = (chords[six[i]][six[j]] for i, j in pairs)
        if (a * (e * k - f * h) + b * (f * g - d * k) + c * (d * h - e * g)) % p == 0:
            return False
    return True


def reanchoring_maps(p):
    inv = [0] + [pow(x, -1, p) for x in range(1, p)]
    maps = {}
    for a in range(2, p):
        # Delete infinity, zero or one and use a as the replacement anchor.
        # Each transformation sends the three kept anchors to infinity, zero, one.
        maps[a] = ([x * (1 - a) * inv[(x - a) % p] % p for x in range(p)],
                   [(x - 1) * inv[a - 1] % p for x in range(p)],
                   [x * inv[a] % p for x in range(p)])
    return maps


def extend(avoiding, maps, p):
    """A set of size at least seven avoids iff all one-point deletions avoid."""
    result = set()
    for prefix in avoiding:
        for last in range(prefix[-1] + 1, p):
            tail = prefix + (last,)
            # Deleting last already gives prefix. Check every other non-anchor.
            if any(tail[:i] + tail[i + 1:] not in avoiding for i in range(len(prefix))):
                continue
            # For deletions of the three anchors, restore the standard anchor triple.
            if all(tuple(sorted(mapping[x] for x in tail[1:])) in avoiding for mapping in maps[tail[0]]):
                result.add(tail)
    return result


def census(p):
    chords = chord_rows(p)
    maps = reanchoring_maps(p)
    sixes = {tail for tail in combinations(range(2, p), 3) if avoids((p, 0, 1) + tail, chords, p)}
    sevens = extend(sixes, maps, p)
    eights = extend(sevens, maps, p)
    # Double-count ordered triples from an avoiding eight-set, using sharp
    # 3-transitivity on the p+1 projective points.
    total, remainder = divmod(len(eights) * perm(p + 1, 3), perm(8, 3))
    if remainder:
        raise ArithmeticError(f"Nonintegral count at p={p}")
    witness = None
    if eights:
        tail = min(eights)
        full = (p, 0, 1) + tail
        if not all(avoids(six, chords, p) for six in combinations(full, 6)):
            raise ArithmeticError(f"Witness failed direct chord check at p={p}")
        witness = ("infinity", 0, 1) + tail
    return {"p": p, "normalized_sixes": len(sixes), "normalized_sevens": len(sevens),
            "normalized_eights": len(eights), "projective_eights": total, "witness": witness}


def main():
    start = perf_counter()
    rows = []
    for p in count(31, 2):
        if any(p % divisor == 0 for divisor in range(3, isqrt(p) + 1, 2)):
            continue
        row = census(p)
        rows.append(row)
        if row["projective_eights"]:
            break
    print(json.dumps({"ok": True, "rows": rows, "seconds": round(perf_counter() - start, 3)}))


if __name__ == "__main__":
    main()
