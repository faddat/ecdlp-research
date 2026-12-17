"""Projective orbit and field classification in the exceptional characteristics."""

from collections import Counter
import json

from seven_centers_three_chart import old_chart
from seven_centers_three_orbits import normalized_pairs, witnesses
from seven_centers_three_specialization import PrimePoly, classify_prime, possible_bad_primes
from shared_edge_modular import Poly, Prime, prime_irreducibles


class PrimeCoordinateField:
    def __init__(self, p, modulus):
        self.p = p
        self.modulus = modulus
        self.poly = PrimePoly(p)

    def reduce(self, a):
        return self.poly.div(self.poly.trim(a), self.modulus)[1]

    def add(self, a, b):
        return self.poly.add(a, b)

    def sub(self, a, b):
        return self.poly.sub(a, b)

    def neg(self, a):
        return self.poly.scale(a, -1)

    def mul(self, a, b):
        return self.reduce(self.poly.mul(a, b))

    def inverse(self, a):
        return self.poly.inverse_in_quotient(a, self.modulus)


def coordinates_in_basis(field, basis, value):
    dimension = len(field.modulus) - 1
    p = field.p
    matrix = [[poly[i] if i < len(poly) else 0 for poly in (*basis, value)] for i in range(dimension)]
    for j in range(len(basis)):
        swap = next(i for i in range(j, dimension) if matrix[i][j])
        matrix[j], matrix[swap] = matrix[swap], matrix[j]
        inverse = pow(matrix[j][j], -1, p)
        matrix[j] = [x * inverse % p for x in matrix[j]]
        for i in range(dimension):
            if i != j:
                multiple = matrix[i][j]
                matrix[i] = [(x - multiple * y) % p for x, y in zip(matrix[i], matrix[j])]
    if any(row[-1] for row in matrix[len(basis) :]):
        return None
    return field.poly.trim(row[-1] for row in matrix[:len(basis)])


def chart_id(field, z, w):
    basis = [(1,)]
    power = z
    while (relation := coordinates_in_basis(field, basis, power)) is None:
        basis.append(power)
        power = field.mul(power, z)
    z_poly = field.neg(relation) + (0,) * (len(basis) - len(relation)) + (1,)
    w_value = coordinates_in_basis(field, basis, w)
    assert w_value is not None
    return z_poly, w_value


def classify_orbits(p, select=None):
    solutions = classify_prime(p, select)
    assert not solutions['generic']
    records = []
    registry = {}
    for cell in solutions['special']:
        for polynomial in prime_irreducibles(Poly(Prime(p)), cell['z_polynomial']):
            field = PrimeCoordinateField(p, polynomial)
            for entry in cell['extensions']:
                w = field.reduce(entry['w'])
                key = polynomial, w
                assert key not in registry
                registry[key] = len(records)
                records.append((key, entry['profile']))
    old_points = old_chart()[0]
    assigned = set()
    models = []
    for i, (key, profile) in enumerate(records):
        if i in assigned:
            continue
        polynomial, w = key
        field = PrimeCoordinateField(p, polynomial)
        points = tuple(tuple(field.reduce(a) for a in point) for point in old_points) + ((w, (1,)),)
        rows = witnesses(field, points)
        assert tuple(sorted(len(r) for r in rows if r)) == profile
        charts = normalized_pairs(field, points, rows)
        orders = Counter(registry[chart_id(field, z, w)] for z, w in charts)
        assert i in orders and not assigned.intersection(orders)
        assigned.update(orders)
        degree = len(polynomial) - 1
        assert all(len(records[j][0][0]) - 1 == degree for j in orders)
        orbit_count, rem1 = divmod(degree * len(orders), len(charts))
        stabilizer_order, rem2 = divmod(36 * profile.count(3), len(charts))
        assert rem1 == rem2 == 0
        models.append({
            'z_polynomial': polynomial,
            'w_value': w,
            'field_degree': degree,
            'profile': profile,
            'stabilizer_order': stabilizer_order,
            'geometric_orbit_count': orbit_count,
            'geometric_charts_per_orbit': len(charts),
        })
    assert len(assigned) == len(records)
    return models


if __name__ == '__main__':
    import sys
    bad, _, _ = possible_bad_primes()
    primes = [int(a) for a in sys.argv[1:]] or bad
    print(json.dumps({p: classify_orbits(p) for p in primes}, separators=(',', ':')))
