"""Fresh exact arithmetic certificate for the 20 exceptional ratio types.

Pairs (a,b) represent a+b*w with w*w+w+1=0. No external packages.
"""
from fractions import Fraction
from itertools import combinations, product
import json
from math import lcm


def add(left, right):
    return tuple(x + y for x, y in zip(left, right))


def subtract(left, right):
    return tuple(x - y for x, y in zip(left, right))


def multiply(left, right):
    a, b = left
    c, d = right
    return (a*c - b*d, a*d + b*c - b*d)


def norm(value):
    a, b = value
    return a*a - a*b + b*b


def divide(left, right):
    c, d = right
    n = norm(right)
    assert n != 0
    return multiply(left, ((c-d)/n, -d/n))


def cleared_norm(value):
    denominator = lcm(*(coefficient.denominator for coefficient in value))
    integral = tuple(coefficient * denominator for coefficient in value)
    result = norm(integral)
    assert result.denominator == 1
    return int(result), denominator


def main():
    units = [tuple(map(Fraction, pair)) for pair in
             [(1,0), (-1,0), (0,1), (0,-1), (-1,-1), (1,1)]]
    one, minus_one = units[:2]
    zero = (Fraction(0), Fraction(0))
    rows = []
    for nu, rho in product(units, repeat=2):
        if nu == one or rho == one or nu == rho:
            continue
        s = divide(subtract(one, rho), subtract(nu, rho))
        q = divide(add(one, multiply(nu, s)), add(one, s))
        assert s not in [zero, one, minus_one]
        rows.append((nu, rho, s, q, q not in units))
    assert len(rows) == len({row[2] for row in rows}) == 20
    assert sum(row[4] for row in rows) == 12
    s_differences = [subtract(x[2], y[2]) for x,y in combinations(rows, 2)]
    q_differences = [subtract(row[3], unit) for row in rows for unit in units
                     if row[3] != unit]
    forbidden_differences = [subtract(row[2], z) for row in rows
                            for z in [zero, one, minus_one]]
    assert max(cleared_norm(value)[1] for value in s_differences) <= 6
    assert max(cleared_norm(value)[1] for value in q_differences) <= 13
    assert max(cleared_norm(value)[1] for value in forbidden_differences) <= 3
    max_s_norm = max(norm(value) for value in s_differences)
    max_q_norm = max(norm(value) for value in q_differences)
    max_s_integral = max(cleared_norm(value)[0] for value in s_differences)
    max_q_integral = max(cleared_norm(value)[0] for value in q_differences)
    max_forbidden_integral = max(cleared_norm(value)[0] for value in forbidden_differences)
    assert max_s_norm <= 13 and max_q_norm <= 4
    assert max_s_integral <= 468 and max_q_integral <= 676
    assert max_forbidden_integral <= 63
    s_denominators = sorted({x.denominator for row in rows for x in row[2]})
    q_denominators = sorted({x.denominator for row in rows for x in row[3]})
    assert s_denominators == [1,2,3] and q_denominators == [1,7,13]
    print(json.dumps({
        'ok': True, 'types': len(rows), 'conflicting_types': 12,
        'nonconflicting_types': 8,
        's_coefficient_denominators': s_denominators,
        'q_coefficient_denominators': q_denominators,
        'max_norm_s_difference': str(max_s_norm),
        'max_norm_q_minus_unit': str(max_q_norm),
        'max_integral_norm_s_difference': max_s_integral,
        'max_integral_norm_q_minus_unit': max_q_integral,
        'max_integral_norm_s_minus_forbidden': max_forbidden_integral,
        'transfer_safe_for_prime_r_gt': 676,
        'ratio_rows': [{'s': list(map(str, row[2])), 'conflicting': row[4]}
                       for row in rows]
    }, sort_keys=True))


if __name__ == '__main__':
    main()
