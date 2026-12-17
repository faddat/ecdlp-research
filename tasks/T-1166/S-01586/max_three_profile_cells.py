"""Exact multiplicity profiles with a marked deletion of count three."""

import argparse
from collections import Counter, defaultdict
from functools import cache
from itertools import product
import json
from math import gcd, isqrt

from seven_centers_three_chart import run as rational_extensions
from seven_centers_three_specialization import PrimePoly, possible_bad_primes, raw_chart
from shared_edge_six_extensions_mod import PrimePolynomial, root_groups
from t1022_odd_symbolic_scratch import div, primitive


def all_extensions(_profile):
    # Counting prohibited high-multiplicity directions is necessary for the
    # exact number of choices off the directions over a finite field.
    return True


def profile_code(profile):
    return ''.join(map(str, profile))


def direction_fiber(extensions, get_witness):
    counts = Counter()
    witnesses = {}
    for extension in extensions:
        profile = extension['profile']
        if profile[-1] > 3:
            continue
        code = profile_code(profile)
        counts[code] += 1
        witnesses.setdefault(code, get_witness(extension))
    return {
        'directions': len(extensions),
        'profile_counts': dict(sorted(counts.items())),
        'witnesses': dict(sorted(witnesses.items())),
    }


def positive_divisors(n):
    n = abs(n)
    assert n
    return sorted({d for i in range(1, isqrt(n) + 1) if n % i == 0 for d in (i, n // i)})


@cache
def integer_factors(f):
    """Irreducible primitive factors of a square-free polynomial of degree ≤5."""
    assert primitive(f) == f and 2 <= len(f) <= 6
    if len(f) == 2:
        return (f,)
    constant = positive_divisors(f[0])
    leading = positive_divisors(f[-1])
    for a, b, sign in product(constant, leading, (-1, 1)):
        if gcd(a, b) != 1:
            continue
        factor = (sign * a, b)
        quotient, remainder = div(f, factor)
        if not remainder:
            return (factor, *integer_factors(primitive(quotient)))
    if len(f) >= 5:
        # A quadratic factor's roots are roots of f. Cauchy's bound R on
        # their absolute values gives |linear coefficient| ≤ 2 * lead * R.
        cauchy_numerator = f[-1] + max(map(abs, f[:-1]))
        for a, b, sign in product(constant, leading, (-1, 1)):
            bound = 2 * b * cauchy_numerator // f[-1]
            for c in range(-bound, bound + 1):
                if gcd(a, b, c) != 1:
                    continue
                factor = (sign * a, c, b)
                quotient, remainder = div(f, factor)
                if not remainder:
                    return (*integer_factors(factor), *integer_factors(primitive(quotient)))
    return (f,)


@cache
def rational_model():
    census = rational_extensions(all_extensions)

    def direction(extension):
        return extension['directions'][0][0]

    generic = direction_fiber(census['generic_exact_seven'], direction)
    cells = []
    for entry in census['special_exact_seven']:
        z = entry['z_polynomial']
        fiber = direction_fiber(entry['extensions'], direction)
        cells.append({'z_polynomial': z, 'irreducible_factors': integer_factors(z), **fiber})
    assert len(cells) == census['special_cell_count']
    assert len(cells) == 81 and generic['profile_counts'] == {'113': 18, '13': 36}
    return {'forbidden_z': census['forbidden_z'], 'generic': generic, 'special': cells}


def degree_groups(ring, polynomial):
    return {d: factor for d, factor in ring.degree_factors(ring.monic(ring.reduce(polynomial)))}


def forbidden_modulo(ring):
    _, _, failed, invalid, _, _ = raw_chart()
    forbidden = (1,)
    for polynomial in (*failed, *invalid):
        reduced = ring.reduce(polynomial)
        if not reduced:
            return ()
        root_polynomial = ring.radical(reduced)
        overlap = ring.gcd(forbidden, root_polynomial)
        forbidden = ring.mul(forbidden, ring.quotient(root_polynomial, overlap))
    return forbidden


def modular_raw_fibers(p, forbidden):
    field = PrimePoly(p)
    points, _, _, _, candidates, brackets = raw_chart()
    reduced = [tuple(field.trim(f) for f in point) for _, point in candidates]
    for pair in reduced:
        common = field.radical(field.gcd(*pair))
        assert common and not field.div(forbidden, common)[1]

    permanent = []
    collisions = defaultdict(list)
    for i, j, bracket in brackets:
        value = field.radical(field.trim(bracket))
        if not value:
            permanent.append((i, j))
            continue
        allowed_roots = field.exact(value, field.gcd(value, forbidden))
        if len(allowed_roots) > 1:
            collisions[allowed_roots].append((i, j))

    def fiber(cell=None):
        edges = permanent.copy()
        if cell:
            for polynomial, extra in collisions.items():
                if not field.div(polynomial, cell)[1]:
                    edges.extend(extra)
        components = root_groups(len(points) + len(candidates), edges)
        excluded = set(components[:len(points)])
        assert len(excluded) == len(points)
        groups = defaultdict(list)
        for i, group in enumerate(components[len(points):]):
            if group not in excluded:
                groups[group].append(i)
        extensions = []
        for indices in groups.values():
            deletion_counts = Counter(candidates[i][0] for i in indices)
            profile = tuple(sorted((3, *deletion_counts.values())))
            u, v = reduced[indices[0]]
            if cell:
                u = field.div(field.mul(u, field.inverse_in_quotient(v, cell)), cell)[1]
                v = (1,)
            extensions.append({'profile': profile, 'w': (u, v)})
        return direction_fiber(extensions, lambda row: row['w'])

    cells = sorted(field.cells(set(collisions)), key=lambda a: (len(a), a))
    return fiber(), [{'z_polynomial': cell, **fiber(cell)} for cell in cells]


@cache
def specialization_certificate():
    primes, cells, bits = possible_bad_primes()
    return tuple(primes), cells, bits


@cache
def modular_model(p, force_rebuild=False):
    ring = PrimePolynomial(p)
    rebuild = force_rebuild or p in specialization_certificate()[0]
    if rebuild:
        forbidden = forbidden_modulo(ring)
        if not forbidden:
            return {'all_inadmissible': True}
        generic, special = modular_raw_fibers(p, forbidden)
    else:
        census = rational_model()
        forbidden = ring.monic(ring.reduce(census['forbidden_z']))
        generic = census['generic']
        special = census['special']
    special = [
        {**cell, 'z_degrees': degree_groups(ring, cell['z_polynomial'])}
        for cell in special
    ]
    return {
        'forbidden_z': forbidden,
        'forbidden_degrees': degree_groups(ring, forbidden),
        'generic': generic,
        'special': special,
    }


def root_count(degrees, d):
    return sum(len(f) - 1 for k, f in degrees.items() if d % k == 0)


def field_profile_counts(p, d, force_rebuild=False):
    """Exact number of normalized chart pairs and seven-point sets over F_(p^d)."""
    assert d >= 1
    q = p ** d
    model = modular_model(p, force_rebuild)
    if model.get('all_inadmissible'):
        return {'prime': p, 'degree': d, 'order': q, 'profiles': {}}
    forbidden_count = root_count(model['forbidden_degrees'], d)
    special_counts = [root_count(cell['z_degrees'], d) for cell in model['special']]
    open_count = q - forbidden_count - sum(special_counts)
    assert open_count >= 0
    profiles = Counter()
    for z_count, cell in zip([open_count, *special_counts], [model['generic'], *model['special']]):
        if z_count == 0:
            continue
        outside = q - 5 - cell['directions']
        assert outside >= 0
        profiles['3'] += z_count * outside
        for key, w_count in cell['profile_counts'].items():
            profiles[key] += z_count * w_count
    group_size = q * (q * q - 1)
    records = {}
    for key, normalized_pairs in sorted(profiles.items()):
        if not normalized_pairs:
            continue
        raw_count, remainder = divmod(group_size * normalized_pairs, 36 * key.count('3'))
        assert not remainder, (p, d, key, normalized_pairs)
        records[key] = {'chart_pairs': normalized_pairs, 'seven_sets': raw_count}
    return {
        'prime': p,
        'degree': d,
        'order': q,
        'open_z_count': open_count,
        'special_z_count': sum(special_counts),
        'profiles': records,
    }


def evaluate(f, x):
    value = 0
    for coefficient in reversed(f):
        value = x * value + coefficient
    return value


def rational_examples(model):
    examples = {}
    special = model['special']
    z = 2
    while not evaluate(model['forbidden_z'], z) or any(not evaluate(cell['z_polynomial'], z) for cell in special):
        z += 1
    _, _, _, _, candidates, _ = raw_chart()
    all_w_values = [(evaluate(u, z), evaluate(v, z)) for _, (u, v) in candidates]
    w = 2
    while w * (z * z - z + 1) in (z, z * z) or w == z or any(u == w * v for u, v in all_w_values):
        w += 1
    examples['3'] = {'z': z, 'w': w, 'degree': 1}
    for key, (u, v) in model['generic']['witnesses'].items():
        examples[key] = {'z': z, 'w_fraction': (evaluate(u, z), evaluate(v, z)), 'degree': 1}
    allowed_degrees = defaultdict(set)
    for cell in special:
        for factor in cell['irreducible_factors']:
            degree = len(factor) - 1
            for key, direction in cell['witnesses'].items():
                allowed_degrees[key].add(degree)
                if key not in examples or examples[key]['degree'] > degree:
                    examples[key] = {'z_polynomial': factor, 'w_homogeneous': direction, 'degree': degree}
    return dict(sorted(examples.items())), {key: sorted(ds) for key, ds in sorted(allowed_degrees.items())}


def summarize_prime(model):
    if model.get('all_inadmissible'):
        return {'all_inadmissible': True, 'profiles_over_algebraic_closure': []}
    degrees_per_profile = defaultdict(set)
    for cell in model['special']:
        for key in cell['profile_counts']:
            degrees_per_profile[key].update(cell['z_degrees'])
    closure = set(degrees_per_profile) | set(model['generic']['profile_counts']) | {'3'}
    return {
        'profiles_over_algebraic_closure': sorted(closure),
        'special_parameter_degrees': {key: sorted(ds) for key, ds in sorted(degrees_per_profile.items())},
    }


def census():
    zero = rational_model()
    zero_examples, zero_special_degrees = rational_examples(zero)
    primes, atoms, bits = specialization_certificate()
    exceptional = {p: modular_model(p) for p in primes}
    summaries = {p: summarize_prime(model) for p, model in exceptional.items()}
    zero_profiles = sorted(zero_examples)
    differences = {}
    for p, s in summaries.items():
        profiles = set(s['profiles_over_algebraic_closure'])
        gained = sorted(profiles - set(zero_profiles))
        lost = sorted(set(zero_profiles) - profiles)
        if gained or lost:
            differences[p] = {'gained': gained, 'lost': lost}
    return {
        'ok': True,
        'profile_encoding': 'positive multiplicities in sorted order; pad with zeros to length seven',
        'coefficient_order': 'constant term first',
        'characteristic_zero': {
            **zero,
            'profiles_over_algebraic_closure': zero_profiles,
            'special_parameter_degrees': zero_special_degrees,
            'minimal_degree_examples': zero_examples,
        },
        'exceptional_primes': primes,
        'raw_atoms': atoms,
        'largest_resultant_bits': bits,
        'closure_differences': differences,
        'exceptional_summaries': summaries,
        'exceptional_characteristics': exceptional,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--field', nargs=2, type=int, metavar=('P', 'D'))
    parser.add_argument('--summary', action='store_true')
    args = parser.parse_args()
    if args.field:
        p, d = args.field
        if p < 2 or d < 1 or any(p % factor == 0 for factor in range(2, isqrt(p) + 1)):
            parser.error('P must be prime and D positive')
        data = field_profile_counts(p, d)
    else:
        data = census()
        if args.summary:
            del data['exceptional_characteristics']
            del data['characteristic_zero']['special']
    print(json.dumps(data, separators=(',', ':')))


if __name__ == '__main__':
    main()
