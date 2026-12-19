#!/usr/bin/env python3
# T-1691: exact phi-decomposition bound (hexagonal fundamental domain) and
# hexagonal vs square BSGS constants for j=0 curves (lam^2+lam+1=0 mod r).
# Stdlib only, deterministic.
import json, math

M = (1 << 64) - 1

def isprime(n):
    if n < 2: return False
    for pp in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % pp == 0: return n == pp
    d = n - 1; s = 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x = pow(a, d, n)
        if x in (1, n-1): continue
        for _ in range(s-1):
            x = x*x % n
            if x == n-1: break
        else: return False
    return True

def q(x, y):
    return x*x - x*y + y*y

def gauss_reduce(b1, b2):
    # Lagrange-Gauss reduction for positive-definite form q
    while True:
        if q(*b1) > q(*b2):
            b1, b2 = b2, b1
        # inner product w.r.t. q: <b1,b2>_q = b1x*b2x - (b1x*b2y+b1y*b2x)/2 + b1y*b2y
        ip = b1[0]*b2[0] - (b1[0]*b2[1] + b1[1]*b2[0]) / 2.0 + b1[1]*b2[1]
        mu = round(ip / q(*b1))
        b2 = (b2[0] - mu*b1[0], b2[1] - mu*b1[1])
        if q(*b2) >= q(*b1):
            if q(*b2) < q(*b1):
                b1, b2 = b2, b1
            return b1, b2

def reduce_basis(r, lam):
    # lattice of (x,y) with x + y*lam == 0 mod r
    b1 = (r, 0)
    b2 = ((-lam) % r, 1)
    return gauss_reduce(b1, b2)

def babai(B1, B2, t):
    # nearest plane style rounding: solve target (n, 0) in basis coords, round, adjust
    det = B1[0]*B2[1] - B1[1]*B2[0]
    c1 = (t[0]*B2[1] - t[1]*B2[0]) / det
    c2 = (B1[0]*t[1] - B1[1]*t[0]) / det
    k1 = round(c1); k2 = round(c2)
    best = None
    for d1 in (-1, 0, 1):
        for d2 in (-1, 0, 1):
            v = (t[0] - ((k1+d1)*B1[0] + (k2+d2)*B2[0]),
                 t[1] - ((k1+d1)*B1[1] + (k2+d2)*B2[1]))
            sc = q(*v)
            if best is None or sc < best[0]:
                best = (sc, v)
    return best[1]

def part1(rmax=2000):
    C = 2.0 / math.sqrt(3.0)
    admissible = []
    worst_ratio = 0.0
    worst_at = None
    per_r_sup = []
    total_fail = 0
    for r in range(7, rmax + 1):
        if r % 3 != 1 or not isprime(r):
            continue
        admissible.append(r)
        # solve lam^2+lam+1 = 0 mod r: lam = omega, pick any root: find via
        # lam = (-1 + sqrt(-3))/2 mod r; sqrt(-3) exists since r = 1 mod 3.
        # find by trial: lam such that lam^2+lam+1 = 0 (two roots, use the first)
        lam = None
        for cand in range(2, min(r, 4000)):
            if (cand*cand + cand + 1) % r == 0:
                lam = cand
                break
        assert lam is not None
        B1, B2 = reduce_basis(r, lam)
        lim = C * math.sqrt(r)
        sup = 0.0
        for n in range(r):
            v = babai(B1, B2, (n, 0))
            assert (v[0] + v[1]*lam - n) % r == 0, ('congruence', r, n)
            m = max(abs(v[0]), abs(v[1]))
            if m > lim:
                total_fail += 1
            if m / math.sqrt(r) > sup:
                sup = m / math.sqrt(r)
            if m / math.sqrt(r) > worst_ratio:
                worst_ratio = m / math.sqrt(r)
                worst_at = (r, n, v)
        per_r_sup.append((r, sup))
    bands = {}
    for lo, hi in ((0, 500), (500, 1000), (1000, 1500), (1500, 2001)):
        vals = [s for (rr, s) in per_r_sup if lo <= rr < hi]
        if vals: bands['%d-%d' % (lo, hi)] = max(vals)
    per_r_sup = [s for (_, s) in per_r_sup]
    return {'admissible_count': len(admissible), 'admissible_max': max(admissible),
            'sup_by_band': bands,
            'bound': C, 'violations': total_fail,
            'worst_ratio': worst_ratio, 'worst_at': worst_at,
            'mean_per_r_sup': sum(per_r_sup)/len(per_r_sup),
            'max_per_r_sup': max(per_r_sup)}

def part2_cost(r, count_mode=True):
    # square BSGS: n = i*m + j, m = ceil(sqrt(r)); baby table m entries, giant <= m+1
    # op count: m baby adds (build table) + ~m giant adds+lookups
    m = math.isqrt(r - 1) + 1
    square_ops = m + m
    square_mem = m
    return square_ops, square_mem, m

def part2_hex(r, lam, B1, B2):
    # hexagonal coordinate-split MITM: baby table m^2 = C*sqrt(r) entries,
    # giant candidates C^2 r / m^2 = C sqrt(r); total ~ (2C) sqrt(r) group adds,
    # C = 2/sqrt(3); plus 2m cost for the two one-dimensional baby tables.
    C = 2.0 / math.sqrt(3.0)
    m = max(1, math.isqrt(int(C * math.isqrt(r))))
    hex_ops = m*m + 2*m + (C*C*r)/(m*m)
    hex_mem = m*m
    return hex_ops, hex_mem, m

def part2_normball(r, lam, B1, B2):
    # norm-ball split: baby over all lattice points with q <= T, giant candidates
    # with q <= T such that every n (q(n) <= r after reduction) is A+B with both
    # q <= T.  Covering-radius argument: T = rho^2*4*? verified empirically by
    # exhaustive check for small r; count points with q <= T.
    # minimal T so that every element of Z/lam with reduced norm <= r is a sum
    # of two elements with reduced norm <= T: T = rho_cov^2 where
    # rho_cov^2 = (2/3)^(3/2) * r ... derive: hexagonal Voronoi cell of lattice
    # of covolume r: area r = (3*sqrt(3)/2) rho^2 -> rho^2 = 2r/(3 sqrt 3).
    rho2 = 2.0 * r / (3.0 * math.sqrt(3.0))
    T = rho2 * 4.0  # n/2 +- e with |e| <= rho -> norm(n/2 +- e) <= (rho/2*?) ...
    return T, rho2

def count_points_norm(T, B1, B2, r, lam):
    # count lattice-COSET representatives: points (x,y) with q<=T, distinct mod r
    # (enumerate box)
    R = int(math.isqrt(int(T))) + 2
    seen = set()
    for x in range(-R, R+1):
        for y in range(-R, R+1):
            if q(x, y) <= T:
                v = ((x + y*lam) % r, 0)
                vv = babai(B1, B2, v)
                # reduced representative norm
                seen.add((vv[0] % (10**9), vv[1] % (10**9)))
    return len(seen)

def main():
    out = {}
    p1 = part1(2000)
    out['part1'] = p1
    out['part1_verdict'] = (p1['violations'] == 0 and p1['worst_ratio'] <= 2.0/math.sqrt(3.0) + 1e-9)
    # large-r cost model table (pure integer counting, deterministic)
    rows = []
    for bits in (20, 32, 48, 64):
        r = (1 << bits) - 1
        while not isprime(r): r -= 1
        sops, smem, m = part2_cost(r)
        lam = 2
        B1, B2 = (1, 0), (0, 1)
        hops, hmem, hm = part2_hex(r, lam, B1, B2)
        rows.append({'bits': bits, 'r': r, 'square_ops': sops, 'square_mem': smem,
                     'hex_ops': hops, 'hex_mem': hmem, 'm_hex': hm,
                     'ratio_hex_over_square': hops / sops})
    out['part2'] = rows
    out['constants'] = {
        'C_bound': 2.0/math.sqrt(3.0),
        'naive_coord_split_ratio': 2.0/math.sqrt(3.0),
        'square_constant': 2.0,
        'hex_constant_coord_split': 2*(2.0/math.sqrt(3.0)),
    }
    print(json.dumps(out))
    json.dump(out, open('results1691.json', 'w'))

main()
