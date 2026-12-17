"""Expand the seven-point identity in Z[x,y,z,w] using the frame infinity,0,1.

A sparse polynomial maps i + 19*j + 19**2*k + 19**3*l to the exact integer
coefficient of x**i*y**j*z**k*w**l. Each free point occurs once per matching
determinant, at most linearly, and once per incident bracket. In summand i
the deleted point has degree at most 18 from six cubed brackets; every other
point has degree at most 15+3=18. The same bounds hold for partial products,
so adding exponent codes introduces no carries. This computes coefficients,
not values of the polynomial at sample points.

Write a point as (s,t), set [i,j]=s_i*t_j-t_i*s_j, and give the chord ij the
row (t_i*t_j, s_i*t_j+t_i*s_j, s_i*s_j). With finite representatives (x,1)
these specialize to x_i-x_j and (1,x_i+x_j,x_i*x_j), respectively. With
infinity=(1,0) we obtain [infinity,x]=1, [x,infinity]=-1 and the row (0,1,x).
Each D_i uses [i,j] with i FIRST; the determinant rows appear in increasing
order of the smaller ORIGINAL endpoint in each pair. The sextuple retains
the order of the seven points after deletion. Only whole factors commute.

Under a common invertible 2-by-2 matrix each bracket gains det(M), and each
matching determinant gains det(M)**3 by the symmetric-square representation.
Thus all summands have the same weight det(M)**63, and each point has common
homogeneous degree 18 in each summand. Rescaling any point therefore affects
all terms identically. Any generic ordered triple can be taken to infinity,
0,1, so vanishing on this frame implies the original identity over Q and Z.
"""

import json
from time import perf_counter


ONE = {0: 1}
ZERO = {}
RADIX = 19


def add(left, right, sign=1):
    result = left.copy()
    for exponent, coefficient in right.items():
        value = result.get(exponent, 0) + sign * coefficient
        if value:
            result[exponent] = value
        else:
            result.pop(exponent, None)
    return result


def multiply(left, right):
    if not left or not right:
        return ZERO
    result = {}
    for i, a in left.items():
        for j, b in right.items():
            exponent = i + j
            result[exponent] = result.get(exponent, 0) + a * b
    return {i: a for i, a in result.items() if a}


def minor(a, b, c, d):
    return add(multiply(a, d), multiply(b, c), -1)


def determinant(r, s, t):
    first = multiply(r[0], minor(s[1], s[2], t[1], t[2]))
    second = multiply(r[1], minor(s[0], s[2], t[0], t[2]))
    third = multiply(r[2], minor(s[0], s[1], t[0], t[1]))
    return add(add(first, second, -1), third)


def matchings(indices):
    if not indices:
        yield ()
        return
    first, *rest = indices
    for pos, second in enumerate(rest):
        for suffix in matchings(rest[:pos] + rest[pos + 1:]):
            yield ((first, second),) + suffix


def expand():
    symbols = [{RADIX ** i: 1} for i in range(4)]
    points = [(ONE, ZERO), (ZERO, ONE), (ONE, ONE)] + [(x, ONE) for x in symbols]
    rows = {}
    for i, (s, t) in enumerate(points):
        for j, (u, v) in enumerate(points[i + 1:], i + 1):
            rows[i, j] = (multiply(t, v), add(multiply(s, v), multiply(t, u)), multiply(s, u))

    total = ZERO
    term_sizes = []
    for i, (s, t) in enumerate(points):
        remaining = [j for j in range(7) if j != i]
        factors = [determinant(*(rows[pair] for pair in pairing)) for pairing in matchings(remaining)]
        if len(factors) != 15:
            raise ArithmeticError("Incomplete matching product")
        for j in remaining:
            u, v = points[j]
            bracket = minor(s, t, u, v)
            factors.append(multiply(multiply(bracket, bracket), bracket))
        term = ONE
        for factor in sorted(factors, key=len):
            term = multiply(term, factor)
        if not term:
            raise ArithmeticError(f"Unexpectedly zero summand {i}")
        term_sizes.append(len(term))
        total = add(total, term)
    return total, term_sizes


def main():
    start = perf_counter()
    total, sizes = expand()
    if total:
        raise ArithmeticError(f"Nonzero coefficient: {next(iter(total.items()))}")
    print(json.dumps({"ok": True, "integer_variables": 4, "radix": RADIX,
                      "summand_monomials": sizes, "nonzero_coefficients": len(total),
                      "seconds": round(perf_counter() - start, 3)}))


if __name__ == "__main__":
    main()
