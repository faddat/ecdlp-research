"""Leading term of the ordered distinct-center moment with unequal secant thresholds."""

from fractions import Fraction
from functools import lru_cache
from math import comb, factorial


def falling(n, k):
    return comb(n, k) * factorial(k) if k <= n else 0


def path_constant(n, a, b):
    """Two-colored induced runs on long alternating components, optionally with a shared edge."""
    @lru_cache(maxsize=None)
    def run_lists(red, blue, length):
        if length == 0:
            return int(red == blue == 0)
        if length > red + blue or length < abs(red - blue):
            return 0
        balanced = sum(run_lists(red - i, blue - i, length - 1)
                       for i in range(1, min(red, blue) + 1))
        red_ended = sum(run_lists(red - i - 1, blue - i, length - 1)
                        for i in range(min(red - 1, blue) + 1))
        blue_ended = sum(run_lists(red - i, blue - i - 1, length - 1)
                         for i in range(min(red, blue - 1) + 1))
        return balanced + Fraction(red_ended + blue_ended, 2)

    return sum(Fraction(falling(n, a + b + u), 2 ** h * factorial(u))
               * run_lists(a - h, b - h, u)
               for h in (0, 1)
               for u in range(a - b, min(n - a - b, a + b - 2 * h) + 1))


def boundary_path_constant(n, a, b):
    """Closed form of the long-order contribution when n=2a or n=2a+1."""
    if n not in (2 * a, 2 * a + 1):
        raise ValueError('require n=2a or 2a+1')
    gap = a - b
    result = Fraction()
    for shared in (0, 1):
        top = b - shared + gap - 1
        result += Fraction(falling(n, 2 * a) * comb(top, gap - 1)
                           + falling(n, 2 * a + 1) * comb(top, gap),
                           2 ** (gap + shared) * factorial(gap))
    return result


def square_constant(q, n, a, b):
    """Contribution of product order two at its own leading exponent."""
    gap = a - b
    k = b // 2
    base = 4 ** k * factorial(k)
    reds = 2 ** gap * factorial(gap)
    saturated = falling(n, 2 * a)
    if b % 2 == 0:
        return Fraction(saturated, base * reds)
    shared = Fraction((q % 2) * saturated, 2 * reds)
    triple = Fraction(falling(n, 2 * a + 1), reds)
    separate = Fraction(falling(n, 2 * a + 2), 2 ** (gap + 2) * factorial(gap + 1))
    extra_square = Fraction(saturated, 4 * (k + 1) * 2 ** (gap - 1) * factorial(gap - 1))
    return (shared + triple + separate + extra_square) / base


def mixed_leading(q, n, red_threshold, blue_threshold):
    """Return (exponent, exact coefficient); None means the moment is zero."""
    if q < 2 or n < 0 or min(red_threshold, blue_threshold) < 1:
        raise ValueError('require q>=2, n>=0 and positive thresholds')
    a, b = sorted((red_threshold, blue_threshold), reverse=True)
    if a == b:
        raise ValueError('require distinct thresholds')
    if n < 2 * a:
        return None
    long_power = 4 - a - b
    square_power = 3 - a - b + b // 2
    if b == 1:
        return long_power, Fraction(comb(n, 2) * falling(n, 2 * a), 2 ** a * factorial(a))
    coefficient = square_constant(q, n, a, b)
    if square_power == long_power:
        coefficient += path_constant(n, a, b)
        if b == 3:
            coefficient += Fraction(falling(n, 2 * a), 6 * 2 ** (a - b) * factorial(a - b))
    return square_power, coefficient
