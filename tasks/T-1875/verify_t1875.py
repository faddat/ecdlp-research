#!/usr/bin/env python3
"""T-1875 verifier: independent stdlib check of every experimental claim.

1. Curve certifications: for every curve, r prime, r > 4*sqrt(p), 3 | r-1,
   beta^3 = 1 (beta != 1), lambda^2+lambda+1 = 0 (mod r), [r]P = O,
   CM pairing [lambda](beta*Px, Py) = (Px, Py).
2. Every recovered scalar: [k]P == Q recomputed from the curve data
   (Q is reconstructed as [n]P with the recorded n, then compared to [k]P).
3. Cross-checks between the two arms of the same (curve, target): same n.

Prints RESULT {...} JSON on the final line.
Usage: verify_t1875.py <max_targets_per_curve_to_verify_full> (default: all)
"""
import json, math, sys

HERE = '/tmp/t1875'


def eadd(P, Q, p):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        l = 3 * x1 * x1 % p * pow(2 * y1, -1, p) % p
    else:
        l = (y2 - y1) % p * pow((x2 - x1) % p, -1, p) % p
    x3 = (l * l - x1 - x2) % p
    return (x3, (l * (x1 - x3) - y1) % p)


def emul(k, P, p):
    if k == 0:
        return None
    neg = k < 0
    k = abs(k)
    R = None
    A = P
    while k:
        if k & 1:
            R = eadd(R, A, p)
        A = eadd(A, A, p)
        k >>= 1
    if neg and R is not None:
        R = (R[0], (-R[1]) % p)
    return R


def is_prime(n):
    if n < 2:
        return False
    for q in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % q == 0:
            return n == q
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def main():
    curves_all = {}
    for bits in (36, 40, 44):
        d = json.load(open('%s/cm_curves%d.json' % (HERE, bits)))
        curves_all[bits] = d

    import os
    path = HERE + '/runs_full.tsv' if os.path.exists(HERE + '/runs_full.tsv') else HERE + '/t1875_runs.tsv'
    rows = []
    for l in open(path):
        t = l.rstrip('\n').split('\t')
        if len(t) >= 47:
            rows.append(dict(bits=int(t[0]), ci=int(t[1]), A=int(t[2]), b=int(t[3]),
                             tg=int(t[4]), n=int(t[5]), solved=int(t[6]), kout=int(t[7]),
                             adds=int(t[8]), match=int(t[46])))
        elif len(t) >= 10:
            rows.append(dict(bits=int(t[0]), ci=int(t[1]), A=int(t[2]), b=int(t[3]),
                             tg=int(t[4]), n=int(t[5]), solved=int(t[6]), kout=int(t[7]),
                             adds=int(t[8]), match=int(t[9])))

    problems = []
    # 1. curve certifications
    ncurve_checks = 0
    for bits, d in curves_all.items():
        for ci, c in enumerate(d['curves']):
            p, r, beta, lam = c['p'], c['r'], c['beta'], c['lam']
            Px, Py = c['P']
            if not is_prime(r):
                problems.append('curve %d/%d: r not prime' % (bits, ci))
            if r <= 4 * math.isqrt(p):
                problems.append('curve %d/%d: r <= 4 sqrt p' % (bits, ci))
            if (r - 1) % 3 != 0:
                problems.append('curve %d/%d: 3 does not divide r-1' % (bits, ci))
            if pow(beta, 3, p) != 1 or beta == 1:
                problems.append('curve %d/%d: bad beta' % (bits, ci))
            if (lam * lam + lam + 1) % r != 0:
                problems.append('curve %d/%d: bad lambda' % (bits, ci))
            P = (Px, Py)
            if emul(r, P, p) is not None:
                problems.append('curve %d/%d: [r]P != O' % (bits, ci))
            # correct CM pairing: the endomorphism phi(x,y) = (beta*x, y) must act
            # as [lambda] on the order-r subgroup
            if emul(lam, P, p) != (beta * Px % p, Py % p):
                problems.append('curve %d/%d: phi(P) != [lambda]P' % (bits, ci))
            ncurve_checks += 1

    # 2. every recovered scalar verified by [k]P == Q
    scalar_checks = 0
    for row in rows:
        c = curves_all[row['bits']]['curves'][row['ci']]
        p = c['p']
        P = tuple(c['P'])
        Q = emul(row['n'], P, p)
        if Q is None:
            problems.append('bad target %s ci=%d tg=%d' % (row['bits'], row['ci'], row['tg']))
            continue
        if row['solved']:
            if emul(row['kout'], P, p) != Q:
                problems.append('scalar %s ci=%d A=%d tg=%d: [k]P != Q' %
                                (row['bits'], row['ci'], row['A'], row['tg']))
            scalar_checks += 1
        if row['solved'] and row['match'] != 1:
            problems.append('match flag inconsistent')

    # 3. cross-arm consistency: same target n for A=6 and A=2
    by_key = {}
    for row in rows:
        by_key[(row['bits'], row['ci'], row['tg'], row['A'])] = row
    n_pairs = 0
    for (bits, ci, tg, A), row in by_key.items():
        if A != 6:
            continue
        o = by_key.get((bits, ci, tg, 2))
        if o is None:
            problems.append('missing A=2 partner')
        elif o['n'] != row['n']:
            problems.append('target mismatch across arms')
        else:
            n_pairs += 1

    solved_rows = [r for r in rows if r['solved']]
    out = {
        'rows': len(rows),
        'curves_checked': ncurve_checks,
        'scalars_verified': scalar_checks,
        'solved_rows': len(solved_rows),
        'arm_pairs_checked': n_pairs,
        'all_solved_verified': len(solved_rows) == scalar_checks and scalar_checks > 0,
        'problems': problems[:20],
        'n_problems': len(problems),
        'verify_ok': len(problems) == 0,
    }
    print("RESULT " + json.dumps(out))
    sys.exit(0 if out['verify_ok'] else 1)


if __name__ == '__main__':
    main()
