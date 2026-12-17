"""Classify a complete census of framed seven-subsets under PGL(2)."""

from __future__ import annotations

from itertools import permutations
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from t1000_centers import Field


def point_column(field: Field, point: int) -> tuple[int, int]:
    if point == field.q:
        return (1, 0)
    return (point, 1)


def to_standard_frame(
    field: Field, first: int, second: int, third: int
) -> tuple[int, int, int, int]:
    """Return the normalized matrix sending (first, second, third) to (0, 1, infinity)."""
    ax, ay = point_column(field, first)
    bx, by = point_column(field, second)
    cx, cy = point_column(field, third)
    numerator_scale = field.sub[field.mul[bx][cy]][field.mul[by][cx]]
    denominator_scale = field.sub[field.mul[bx][ay]][field.mul[by][ax]]
    entries = (
        field.mul[numerator_scale][ay],
        field.negative[field.mul[numerator_scale][ax]],
        field.mul[denominator_scale][cy],
        field.negative[field.mul[denominator_scale][cx]],
    )
    inverse = field.inv[next(entry for entry in entries if entry != 0)]
    return tuple(field.mul[entry][inverse] for entry in entries)


def apply_matrix(
    field: Field, matrix: tuple[int, int, int, int], point: int
) -> int:
    """Apply (a,b,c,d) by multiplying the column (point,1), or (1,0) at infinity."""
    a, b, c, d = matrix
    x, y = point_column(field, point)
    numerator = field.add[field.mul[a][x]][field.mul[b][y]]
    denominator = field.add[field.mul[c][x]][field.mul[d][y]]
    if denominator == 0:
        return field.q
    return field.div(numerator, denominator)


def classify(field: Field, frame_hits: list[tuple[int, ...]]) -> list[dict]:
    """Return canonical representatives and their stabilizers and orbit sizes.

    The input consists of all hits containing (0,1,infinity), as increasing
    tuples. The first nonzero entry of each stabilizing matrix is one.
    """
    pending = set(frame_hits)
    if len(pending) != len(frame_hits):
        raise ValueError("The framed census contains duplicate hits")
    classes = []
    for representative in sorted(pending):
        if representative not in pending:
            continue
        if (
            len(representative) != 7
            or tuple(sorted(set(representative))) != representative
            or not {0, 1, field.q}.issubset(representative)
            or any(not 0 <= point <= field.q for point in representative)
        ):
            raise ValueError("Every hit must be a sorted seven-set containing the standard frame")
        frame_orbit = set()
        stabilizer = []
        for triple in permutations(representative, 3):
            matrix = to_standard_frame(field, *triple)
            image = tuple(sorted(apply_matrix(field, matrix, point) for point in representative))
            frame_orbit.add(image)
            if image == representative:
                stabilizer.append(matrix)
        if not frame_orbit.issubset(pending):
            raise ValueError("The framed census is not a union of complete PGL(2) frame orbits")
        group_size = field.q * (field.q**2 - 1)
        if len(frame_orbit) * len(stabilizer) != 210 or group_size % len(stabilizer):
            raise ArithmeticError("Orbit and stabilizer counts disagree")
        classes.append(
            {
                "representative": representative,
                "stabilizer": sorted(stabilizer),
                "raw_orbit_size": group_size // len(stabilizer),
                "frame_count": len(frame_orbit),
            }
        )
        pending.difference_update(frame_orbit)
    return classes
