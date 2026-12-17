#!/usr/bin/env python3
"""T-1029 corrected verification: Frobenius eigenlines on j=0 curves.

Pure standard-library Python.  Verifies 16 certified prime-order j=0 curves
with r != p and t != 2, the characteristic polynomial factorization, the
omega eigenvalue, the one-dimensional eigenvalue kernels, and d=ord_r(p).
"""
import json
from math import isqrt

CURVES = [{'P': [6, 8949508],
  'b': 7,
  'beta': 5097910,
  'c': 3,
  'factors_r_minus_1': [2, 3, 5, 5, 23, 4861],
  'k': 24,
  'lam': 14401602,
  'p': 16777213,
  'r': 16770451,
  't': 6763},
 {'P': [2, 3585774],
  'b': 10,
  'beta': 4210052,
  'c': 63,
  'factors_r_minus_1': [2, 3, 3, 7, 7, 7, 11, 13, 19],
  'k': 24,
  'lam': 11608444,
  'p': 16777153,
  'r': 16774759,
  't': 2395},
 {'P': [1, 268435145],
  'b': 3,
  'beta': 206117926,
  'c': 309,
  'factors_r_minus_1': [2, 2, 3, 22366889],
  'k': 28,
  'lam': 263691965,
  'p': 268435147,
  'r': 268402669,
  't': 32479},
 {'P': [1, 210083749],
  'b': 13,
  'beta': 182930585,
  'c': 495,
  'factors_r_minus_1': [2, 3, 44739967],
  'k': 28,
  'lam': 62135256,
  'p': 268434961,
  'r': 268439803,
  't': -4841},
 {'P': [2, 213086585],
  'b': 13,
  'beta': 3097197480,
  'c': 315,
  'factors_r_minus_1': [2, 3, 5, 5, 37, 773863],
  'k': 32,
  'lam': 2626719654,
  'p': 4294966981,
  'r': 4294939651,
  't': 27331},
 {'P': [1, 2],
  'b': 3,
  'beta': 3960345212,
  'c': 705,
  'factors_r_minus_1': [2, 2, 2, 3, 5, 19, 1883773],
  'k': 32,
  'lam': 3006897050,
  'p': 4294966591,
  'r': 4295002441,
  't': -35849},
 {'P': [6, 2747322667],
  'b': 11,
  'beta': 43659274282,
  'c': 345,
  'factors_r_minus_1': [2, 3, 607, 18868721],
  'k': 36,
  'lam': 55637458062,
  'p': 68719476391,
  'r': 68719881883,
  't': -405491},
 {'P': [1, 2],
  'b': 3,
  'beta': 26084208668,
  'c': 489,
  'factors_r_minus_1': [2, 2, 2, 3, 17, 17, 79, 83, 1511],
  'k': 36,
  'lam': 8931357878,
  'p': 68719476247,
  'r': 68719300873,
  't': 175375},
 {'P': [3, 263841980912],
  'b': 11,
  'beta': 960335059614,
  'c': 789,
  'factors_r_minus_1': [2, 3, 3, 3, 20361289703],
  'k': 40,
  'lam': 1028319576708,
  'p': 1099511626987,
  'r': 1099509643963,
  't': 1983025},
 {'P': [4, 1034432963889],
  'b': 2,
  'beta': 676245569431,
  'c': 1005,
  'factors_r_minus_1': [2, 2, 2, 3, 7933, 5774981],
  'k': 40,
  'lam': 501583758620,
  'p': 1099511626771,
  'r': 1099510182553,
  't': 1444219},
 {'P': [1, 17592186044297],
  'b': 3,
  'beta': 5554484776294,
  'c': 117,
  'factors_r_minus_1': [2, 2, 2, 2, 2, 3, 183251859607],
  'k': 44,
  'lam': 16361277387360,
  'p': 17592186044299,
  'r': 17592178522273,
  't': 7522027},
 {'P': [3, 273564570153],
  'b': 6,
  'beta': 7246569972111,
  'c': 609,
  'factors_r_minus_1': [2, 3, 7, 131, 5879, 543871],
  'k': 44,
  'lam': 1304231170123,
  'p': 17592186043807,
  'r': 17592191684719,
  't': -5640911},
 {'P': [3, 208469848170238],
  'b': 5,
  'beta': 250391575663873,
  'c': 513,
  'factors_r_minus_1': [2, 3, 3, 11, 1421590736017],
  'k': 48,
  'lam': 169928142579125,
  'p': 281474976710143,
  'r': 281474965731367,
  't': 10978777},
 {'P': [2, 227603929855996],
  'b': 34,
  'beta': 232243720078943,
  'c': 549,
  'factors_r_minus_1': [2, 3, 3, 164623, 94989757],
  'k': 48,
  'lam': 208030190187033,
  'p': 281474976710107,
  'r': 281474977798999,
  't': -1088891},
 {'P': [1, 2185549274932057],
  'b': 12,
  'beta': 2258253997234526,
  'c': 669,
  'factors_r_minus_1': [2, 2, 3, 375299976883133],
  'k': 52,
  'lam': 2317476135815060,
  'p': 4503599627369827,
  'r': 4503599722597597,
  't': -95227769},
 {'P': [6, 1861759717839152],
  'b': 5,
  'beta': 3379803681270069,
  'c': 699,
  'factors_r_minus_1': [2, 2, 3, 3, 3, 3, 3, 12589, 368046139],
  'k': 52,
  'lam': 4184617752535341,
  'p': 4503599627369797,
  'r': 4503599524242613,
  't': 103127185}]

def is_prime64(n):
    if n < 2:
        return False
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % q == 0:
            return n == q
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2,325,9375,28178,450775,9780504,1795265022):
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x in (1, n-1):
            continue
        for _ in range(s-1):
            x = x * x % n
            if x == n-1:
                break
        else:
            return False
    return True


def ec_add(P, Q, p):
    if P is None: return Q
    if Q is None: return P
    x1, y1 = P; x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0: return None
        slope = (3 * x1 * x1) * pow(2 * y1, -1, p) % p
    else:
        slope = (y2 - y1) * pow((x2 - x1) % p, -1, p) % p
    x3 = (slope * slope - x1 - x2) % p
    return (x3, (slope * (x1 - x3) - y1) % p)


def ec_mul(k, P, p):
    R = None
    while k:
        if k & 1: R = ec_add(R, P, p)
        P = ec_add(P, P, p)
        k >>= 1
    return R


def rank2(M, mod):
    a, b = M[0]; c, d = M[1]
    if (a*d - b*c) % mod:
        return 2
    if any(x % mod for x in (a, b, c, d)):
        return 1
    return 0


def order_mod(a, r, factors):
    d = r - 1
    for q in sorted(set(factors)):
        while d % q == 0 and pow(a, d // q, r) == 1:
            d //= q
    assert pow(a, d, r) == 1
    for q in set(factors):
        if d % q == 0:
            assert pow(a, d // q, r) != 1
    return d


def tiny_direct_control():
    """Enumerate every point of a tiny non-anomalous j=0 curve."""
    p, b, r, t = 19, 2, 13, 7
    points = [None]
    for xx in range(p):
        for yy in range(p):
            if (yy * yy - xx * xx * xx - b) % p == 0:
                points.append((xx, yy))
    assert len(points) == r
    assert all(ec_mul(r, Q, p) is None for Q in points)
    P = points[1]
    beta, lam = 7, 9
    assert ec_mul(lam, P, p) == ((beta * P[0]) % p, P[1])
    return {'p': p, 'b': b, 'r': r, 't': t,
            'points_enumerated': len(points),
            'all_points_are_r_torsion': True,
            'beta': beta, 'lambda': lam}


def main():
    rows = []
    for index, q in enumerate(CURVES, 1):
        k, c, p, b, r, t = q['k'], q['c'], q['p'], q['b'], q['r'], q['t']
        x, y = q['P']; P = (x, y)
        assert is_prime64(p) and is_prime64(r)
        assert p % 3 == 1 and p > 3 and r != p and t not in (1, 2)
        assert (27 * b * b) % p != 0
        assert (y*y - (x*x*x + b)) % p == 0
        assert ec_mul(r, P, p) is None
        assert 2*r > p + 1 + 2*isqrt(p)       # with rP=O: #E(Fp)=r
        assert t == p + 1 - r
        assert abs(t) <= 2*isqrt(p) + 1
        # p = t-1 (mod r) and charpoly = (X-1)(X-(t-1))
        assert p % r == (t-1) % r
        assert t % r != 2 % r and (t-1) % r != 0
        # M is a model of Frobenius on E[r] with charpoly X^2 - tX + p.
        M = [[0, (-p) % r], [1, t % r]]
        assert (M[0][0]*M[1][1] - M[0][1]*M[1][0]) % r == p % r
        assert (M[0][0]+M[1][1]) % r == t % r
        # Eigenvectors (1-t,1) for 1 and (-1,1) for t-1.
        v1 = [(1-t) % r, 1 % r]; v2 = [(-1) % r, 1 % r]
        for v, eig in ((v1, 1), (v2, (t-1) % r)):
            Mv = [(M[0][0]*v[0]+M[0][1]*v[1]) % r, (M[1][0]*v[0]+M[1][1]*v[1]) % r]
            assert Mv == [(eig*xx) % r for xx in v]
        assert ((1-t)*1 - (-1)*1) % r != 0    # independent (since t != 2)
        MI = [[(M[0][0]-1) % r, M[0][1]], [M[1][0], (M[1][1]-1) % r]]
        ML = [[(M[0][0]-(t-1)) % r, M[0][1]],
              [M[1][0], (M[1][1]-(t-1)) % r]]
        assert rank2(MI, r) == 1 and rank2(ML, r) == 1
        assert rank2(M, r) == 2
        # omega automorphism eigenroot lambda on the rational line.
        beta, lam = q['beta'], q['lam']
        assert beta != 1 and pow(beta, 3, p) == 1
        assert (lam*lam + lam + 1) % r == 0
        assert ec_mul(lam, P, p) == ((beta*x) % p, y)
        # d = ord_r(p) = ord_r(t-1).
        fac = q['factors_r_minus_1']
        prod = 1
        for f in fac: prod *= f
        assert prod == r-1 and all(is_prime64(f) for f in fac)
        d = order_mod(p % r, r, fac)
        assert pow((t-1) % r, d, r) == 1
        rows.append({'index': index, 'k': k, 'c': c, 'b': b,
                     'p': p, 'r': r, 't': t, 'lambda': lam,
                     'embedding_degree': d, 'd_over_r': d / r,
                     'eigenvalues': [1, (t-1) % r],
                     'kernel_dims': [rank2(MI, r) and 2-rank2(MI, r),
                                     2-rank2(ML, r)]})
    assert len(rows) == 16
    dlist = [x['embedding_degree'] for x in rows]
    rat = [x['d_over_r'] for x in rows]
    out = {'ok': True, 'curves': len(rows), 'all_charpoly_factor': True,
           'all_eigenvalues_distinct': True, 'all_eigenspace_dims_1': True,
           'all_lambda_verified': True, 'all_embedding_degrees_exact': True,
           'd_min': min(dlist), 'd_max': max(dlist),
           'd_over_r_min': round(min(rat), 6), 'd_over_r_max': round(max(rat), 6),
           'd_over_r_mean': round(sum(rat)/len(rat), 6),
           'd_ge_1e6': all(x >= 1000000 for x in dlist)}
    out['tiny_control'] = tiny_direct_control()
    print(json.dumps(rows))
    print('ECDLP_RESULT_JSON: ' + json.dumps(out, sort_keys=True))
    return rows, out

if __name__ == '__main__':
    main()
