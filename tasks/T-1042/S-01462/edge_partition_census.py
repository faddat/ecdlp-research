"""Exact-cover census of edge partitions on seven labeled omissions."""

from itertools import combinations, permutations
import json


VERTICES = tuple(range(7))
EDGES = tuple(combinations(VERTICES, 2))
EDGE_INDEX = {edge: i for i, edge in enumerate(EDGES)}
PUBLISHED_840 = (
    '12|34|56', '03|25|46', '04|16|35', '05|14|26',
    '06|15|23', '01|24|36', '02|13|45',
)


def matching_rows():
    """Use combinations of three edges, independently of pairing recursion."""
    rows = []
    for omitted in VERTICES:
        eligible = [edge for edge in EDGES if omitted not in edge]
        block = [candidate for candidate in combinations(eligible, 3)
                 if len({endpoint for edge in candidate for endpoint in edge}) == 6]
        assert len(block) == 15
        rows.extend((omitted, matching) for matching in block)
    return tuple(rows)


def exact_covers(rows):
    """Cover both the 21 edges and the seven omission columns exactly once."""
    row_columns = []
    column_rows = [0] * 28
    for row_index, (omitted, matching) in enumerate(rows):
        columns = (len(EDGES) + omitted, *(EDGE_INDEX[edge] for edge in matching))
        row_columns.append(sum(1 << column for column in columns))
        for column in columns:
            column_rows[column] |= 1 << row_index

    def bit_indices(mask):
        while mask:
            first = mask & -mask
            yield first.bit_length() - 1
            mask ^= first

    conflicts = []
    for columns in row_columns:
        conflict = 0
        for column in bit_indices(columns):
            conflict |= column_rows[column]
        conflicts.append(conflict)

    covers = set()

    def visit(uncovered, available, chosen):
        if not uncovered:
            assert len(chosen) == 7
            cover = tuple(sorted(chosen))
            assert cover not in covers
            covers.add(cover)
            return
        # The next constraint can be an edge or an omission. Choose the
        # most constrained column so each branch is short and deterministic.
        candidates = min((column_rows[i] & available for i in bit_indices(uncovered)),
                         key=int.bit_count)
        for row in bit_indices(candidates):
            visit(uncovered ^ row_columns[row], available & ~conflicts[row], (*chosen, row))

    visit((1 << len(column_rows)) - 1, (1 << len(rows)) - 1, ())
    return covers


def transformed_row(omitted, matching, permutation):
    return (permutation[omitted],
            tuple(sorted(tuple(sorted((permutation[u], permutation[v]))) for u, v in matching)))


def relabel(partition, permutation, rows, row_index):
    image = [None] * 7
    for row in partition:
        omitted, matching = rows[row]
        transformed = transformed_row(omitted, matching, permutation)
        image[transformed[0]] = row_index[transformed]
    return tuple(image)


def cyclic_partition(row_index):
    partition = []
    for i in VERTICES:
        pairs = [tuple(sorted(((i + d) % 7, (i - d) % 7))) for d in (1, 2, 3)]
        partition.append(row_index[(i, tuple(sorted(pairs)))])
    return tuple(partition)


def augmented_involutions(partition, rows):
    result = []
    for row in partition:
        omitted, matching = rows[row]
        image = [-1] * 8
        for u, v in (*matching, (omitted, 7)):
            image[u], image[v] = v, u
        assert all(image[image[j]] == j and image[j] != j for j in range(8))
        result.append(tuple(image))
    return result


def closure_data(partition, rows):
    involutions = augmented_involutions(partition, rows)
    candidates = []
    failures = []
    for i, j in EDGES:
        left, right = involutions[i], involutions[j]
        k = left[right[7]]
        if k != right[left[7]]:
            continue
        assert k < 7 and k not in (i, j)
        candidates.append((i, j, k))
        product = tuple(left[right[u]] for u in range(8))
        if product != involutions[k]:
            label = next(u for u in range(8) if product[u] != involutions[k][u])
            failures.append(((i, j, k), (label, product[label], involutions[k][label])))
    return candidates, failures


def representative_row(matching):
    return '|'.join(f'{u}{v}' for u, v in matching)


def census():
    rows = matching_rows()
    row_index = {row: index for index, row in enumerate(rows)}
    covers = exact_covers(rows)
    labeled_count = len(covers)
    cyclic = cyclic_partition(row_index)
    assert cyclic in covers
    classes = []
    actions = tuple(permutations(VERTICES))
    while covers:
        representative = min(covers)
        orbit = {relabel(representative, permutation, rows, row_index) for permutation in actions}
        assert representative in orbit and orbit <= covers
        assert len(actions) % len(orbit) == 0
        covers.difference_update(orbit)
        candidates, failures = closure_data(representative, rows)
        item = {
            'orbitSize': len(orbit),
            'stabilizerSize': len(actions) // len(orbit),
            'representative': tuple(representative_row(rows[row][1]) for row in representative),
            'commutingCount': len(candidates),
            'closureFailureCount': len(failures),
            'firstClosureFailure': failures[0][0] if failures else None,
            'firstClosureFailureWitness': failures[0][1] if failures else None,
            'cyclic': cyclic in orbit,
        }
        classes.append(item)
    assert labeled_count == sum(item['orbitSize'] for item in classes) == 6240
    assert len(classes) == 7
    signatures = [(item['orbitSize'], item['stabilizerSize'], item['commutingCount'], item['firstClosureFailure'])
                  for item in classes]
    assert signatures == [(30, 168, 21, None), (630, 8, 13, (1, 3, 5)), (2520, 2, 7, (0, 3, 4)),
                          (420, 12, 9, (3, 4, 2)), (1680, 3, 3, (0, 1, 2)), (840, 6, 0, None),
                          (120, 42, 0, None)]
    assert [item['representative'] for item in classes if item['orbitSize'] == 840] == [PUBLISHED_840]
    assert [(item['orbitSize'], item['commutingCount'], item['cyclic']) for item in classes
            if item['firstClosureFailure'] is None] == [(30, 21, False), (840, 0, False), (120, 0, True)]
    affine_actions = {tuple((a * x + b) % 7 for x in VERTICES)
                      for a in range(1, 7) for b in VERTICES}
    assert len(affine_actions) == 42
    assert all(relabel(cyclic, permutation, rows, row_index) == cyclic for permutation in affine_actions)
    return {'ok': True, 'labeledCount': labeled_count, 'classes': classes}


if __name__ == '__main__':
    print(json.dumps(census(), separators=(',', ':')))
