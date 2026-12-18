"""Fresh finite-curve differential-chain experiment for T-1461.

No input files, network, external dependencies, or discrete-log solving.
All coordinate lift tables are constructed locally and their setup is excluded
from operation totals. These tables cost O(r) space/time on the toy curves.
"""
from collections import Counter
from random import Random
from time import perf_counter
import json
import math

CURVES = [(1021, 10, 1069), (1033, 5, 1087), (1039, 6, 1033),
          (1051, 3, 1093), (1063, 3, 1129), (2029, 10, 1951)]
SUCCESSES = 10000


def prime(n):
    return n >= 2 and all(n % d for d in range(2, math.isqrt(n) + 1))


class Curve:
    def __init__(self, p, b, r):
        self.p, self.b, self.r = p, b, r
        assert prime(p) and prime(r) and b % p
        roots = {}
        for y in range(p):
            roots.setdefault(y*y % p, []).append(y)
        points = [(x, y) for x in range(p) for y in roots.get((x*x*x+b) % p, [])]
        assert len(points) + 1 == r
        self.ops = Counter()
        self.g = points[0]
        self.points = [None]
        t = self.g
        for k in range(1, r):
            assert t is not None
            self.points.append(t)
            t = self.add(t, self.g)
        assert t is None and len(set(self.points)) == r
        self.u = [self.orbit(t) for t in self.points]
        self.lifts = {}
        for t in points:
            self.lifts.setdefault(self.orbit(t), []).append(t)
        assert len(self.lifts) == (r-1)//6
        assert all(len(v) == 6 for v in self.lifts.values())
        self.ops.clear()

    def orbit(self, point):
        return None if point is None else pow(point[0], 3, self.p)

    def add(self, a, b):
        self.ops['ec_add_calls'] += 1
        if a is None:
            return b
        if b is None:
            return a
        p = self.p
        x, y = a
        X, Y = b
        if x == X:
            if (y + Y) % p == 0:
                return None
            self.ops['field_inversions'] += 1
            slope = 3*x*x * pow(2*y, -1, p) % p
        else:
            self.ops['field_inversions'] += 1
            slope = (Y-y) * pow(X-x, -1, p) % p
        z = (slope*slope-x-X) % p
        return z, (slope*(x-z)-y) % p

    def partial(self, state):
        ua, ub, ud = state
        if ua is None or ub is None or ud is None:
            return 'boundary', None
        if ua not in self.lifts or ub not in self.lifts or ud not in self.lifts:
            return 'invalid', None
        a = self.lifts[ua][0]
        outputs = set()
        for b in self.lifts[ub]:
            self.ops['candidate_lifts'] += 1
            delta = self.add(a, (b[0], -b[1] % self.p))
            if self.orbit(delta) == ud:
                outputs.add(self.orbit(self.add(a, b)))
        if not outputs:
            return 'invalid', None
        if len(outputs) > 1:
            return 'exception', None
        value = next(iter(outputs))
        return ('boundary', None) if value is None else ('ok', value)

    def xstep(self, state):
        xa, xb, xd = state
        if xa is None or xb is None or xd is None or xa == xb:
            return 'boundary', None
        p = self.p
        self.ops['field_inversions'] += 1
        value = (2*((xa+xb)*xa*xb + 2*self.b)
                 * pow((xa-xb)**2, -1, p) - xd) % p
        return 'ok', value


def campaign(curve, mode, seed, successes=SUCCESSES):
    """Restart at independently sampled admissible pairs on a tagged failure.

    Scalar indices only provide reproducible initialization and audit truth.
    The u and x transition procedures receive their coordinate triples alone.
    For affine, infinity/equality boundaries are handled by the group law.
    """
    rng = Random(seed)
    r = curve.r
    counts = Counter()
    curve.ops.clear()
    state = None
    seen = set()
    current_streak = 0
    longest_streak = 0
    start = perf_counter()
    while counts['successes'] < successes:
        if state is None:
            while True:
                a, b = rng.randrange(1, r), rng.randrange(1, r)
                counts['seed_pair_draws'] += 1
                if a != b and (a+b) % r:
                    break
            if mode == 'u':
                state = (curve.u[a], curve.u[b], curve.u[(a-b) % r])
            elif mode == 'x':
                state = tuple(curve.points[k][0] for k in (a, b, (a-b) % r))
            else:
                state = (curve.points[a], curve.points[b])
            counts['initializations'] += 1
        counts['attempts'] += 1
        if state in seen:
            counts['repeated_coordinate_states'] += 1
        seen.add(state)
        target = (a+b) % r
        boundary = a == 0 or b == 0 or a == b or target == 0
        if mode == 'u':
            tag, value = curve.partial(state)
            assert tag != 'invalid'
            if tag == 'ok':
                assert not boundary and value == curve.u[target]
                state = (state[1], value, state[0])
            elif tag == 'boundary':
                assert boundary
            else:
                assert not boundary
        elif mode == 'x':
            tag, value = curve.xstep(state)
            if tag == 'ok':
                assert not boundary and value == curve.points[target][0]
                state = (state[1], value, state[0])
            else:
                assert boundary
        else:
            value = curve.add(*state)
            assert value == curve.points[target]
            if boundary:
                counts['boundaries_handled'] += 1
            tag = 'ok'
            state = (state[1], value)
        if tag != 'ok':
            counts[tag] += 1
            state = None
            longest_streak = max(longest_streak, current_streak)
            current_streak = 0
            continue
        counts['successes'] += 1
        current_streak += 1
        a, b = b, target
    elapsed = perf_counter() - start
    assert counts['attempts'] == successes + counts['exception'] + counts['boundary']
    return {**dict(counts), 'exception': counts['exception'], 'boundary': counts['boundary'],
            'distinct_coordinate_states': len(seen),
            'longest_success_streak': max(longest_streak, current_streak),
            'restart_count': counts['initializations']-1,
            'attempts_per_success': counts['attempts']/successes,
            'exception_fraction_all_attempts': counts['exception']/counts['attempts'],
            'exception_fraction_admissible_attempts': counts['exception']/(counts['attempts']-counts['boundary']),
            'arithmetic_operations': dict(curve.ops), 'seconds_including_audit': round(elapsed, 6)}


def coupled_checks(curve, seed, n=2000):
    """Audit u and x on exactly the same independent admissible point pairs."""
    rng = Random(seed)
    c = Counter()
    r = curve.r
    while c['pairs'] < n:
        a, b = rng.randrange(1, r), rng.randrange(1, r)
        if a == b or (a+b) % r == 0:
            continue
        d, s = (a-b) % r, (a+b) % r
        A, B = curve.points[a], curve.points[b]
        tag, uvalue = curve.partial((curve.u[a], curve.u[b], curve.u[d]))
        xtag, xvalue = curve.xstep((A[0], B[0], curve.points[d][0]))
        affine = curve.add(A, B)
        assert xtag == 'ok' and xvalue == affine[0] == curve.points[s][0]
        assert tag in ('ok', 'exception')
        if tag == 'ok':
            assert uvalue == curve.orbit(affine)
        c[tag] += 1
        c['pairs'] += 1
    return dict(c)


def main():
    start = perf_counter()
    rows = []
    for p, b, r in CURVES:
        curve = Curve(p, b, r)
        row = {'p': p, 'b': b, 'r': r,
               'uniform_pair_exception_probability': 12/(r-3),
               'uniform_distinct_triple_exception_probability': 6/(r-13),
               'coupled_random_pairs': coupled_checks(curve, 146100+r),
               'campaigns': {}}
        for mode in ('u', 'x', 'affine'):
            row['campaigns'][mode] = campaign(curve, mode, 1461000+r)
        rows.append(row)
    print(json.dumps({'ok': True, 'curves': len(rows), 'successes_per_mode_curve': SUCCESSES,
                      'seconds': round(perf_counter()-start, 6), 'rows': rows}, separators=(',', ':')))


if __name__ == '__main__':
    main()
