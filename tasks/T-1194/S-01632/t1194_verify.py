#!/usr/bin/env python3
"""Self-contained T-1194 verifier: linear complexity of x([n]P) and normalized EDS.

It embeds 32 certified prime-order curves (16 general, 16 j=0), performs all
arithmetic from scratch with Python integers, and prints a compact JSON verdict.
"""
import json
import math
import sys

CURVES = {"general":[{"p":101,"a":3,"b":17,"r":107,"P":[0,57],"j":36},{"p":241,"a":5,"b":3,"r":257,"P":[0,185],"j":61},{"p":409,"a":7,"b":46,"r":439,"P":[0,359],"j":87},{"p":593,"a":11,"b":17,"r":587,"P":[0,524],"j":118},{"p":761,"a":13,"b":26,"r":743,"P":[1,678],"j":105},{"p":953,"a":17,"b":2,"r":997,"P":[0,492],"j":247},{"p":1129,"a":19,"b":2,"r":1097,"P":[0,723],"j":505},{"p":1321,"a":23,"b":8,"r":1289,"P":[0,1049],"j":818},{"p":1549,"a":29,"b":13,"r":1531,"P":[1,1018],"j":1045},{"p":1741,"a":31,"b":20,"r":1759,"P":[0,1282],"j":1313},{"p":1973,"a":2,"b":1,"r":1993,"P":[0,1972],"j":1907},{"p":2153,"a":37,"b":27,"r":2137,"P":[1,1129],"j":2059},{"p":2381,"a":41,"b":7,"r":2417,"P":[0,1860],"j":1889},{"p":2617,"a":43,"b":5,"r":2621,"P":[1,2610],"j":590},{"p":2797,"a":47,"b":1,"r":2887,"P":[0,2796],"j":2018},{"p":3989,"a":53,"b":10,"r":4051,"P":[1,3981],"j":3796}],"jzero":[{"p":103,"a":0,"b":5,"r":97,"P":[2,61],"j":0},{"p":223,"a":0,"b":5,"r":229,"P":[3,163],"j":0},{"p":367,"a":0,"b":12,"r":337,"P":[1,252],"j":0},{"p":487,"a":0,"b":3,"r":463,"P":[1,485],"j":0},{"p":661,"a":0,"b":2,"r":613,"P":[1,598],"j":0},{"p":829,"a":0,"b":2,"r":823,"P":[1,429],"j":0},{"p":1009,"a":0,"b":11,"r":967,"P":[1,711],"j":0},{"p":1129,"a":0,"b":11,"r":1063,"P":[1,730],"j":0},{"p":1447,"a":0,"b":3,"r":1489,"P":[1,1445],"j":0},{"p":1627,"a":0,"b":3,"r":1597,"P":[1,1625],"j":0},{"p":1783,"a":0,"b":5,"r":1867,"P":[3,1151],"j":0},{"p":2137,"a":0,"b":10,"r":2053,"P":[1,1964],"j":0},{"p":2389,"a":0,"b":11,"r":2293,"P":[1,2340],"j":0},{"p":2659,"a":0,"b":2,"r":2557,"P":[3,2473],"j":0},{"p":2797,"a":0,"b":2,"r":2887,"P":[1,1425],"j":0},{"p":3967,"a":0,"b":6,"r":4093,"P":[1,3260],"j":0}]}

MR_BASES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41)


def is_prime(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41):
        if n == p:
            return True
        if n % p == 0:
            return False
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in MR_BASES:
        x = pow(a % n, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def curve_add(Q, R, a, p):
    if Q is None:
        return R
    if R is None:
        return Q
    x1, y1 = Q
    x2, y2 = R
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        lam = (3 * x1 * x1 + a) * pow(2 * y1 % p, -1, p) % p
    else:
        lam = (y2 - y1) * pow((x2 - x1) % p, -1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return x3, y3


def curve_mul(k, Q, a, p):
    R = None
    while k:
        if k & 1:
            R = curve_add(R, Q, a, p)
        Q = curve_add(Q, Q, a, p)
        k >>= 1
    return R


def count_points(p, a, b):
    squares = {(y * y) % p for y in range(p)}
    total = 1
    for x in range(p):
        rhs = (x * x % p * x + a * x + b) % p
        if rhs == 0:
            total += 1
        elif rhs in squares:
            total += 2
    return total


def bm(seq, p):
    """Berlekamp-Massey: exact linear complexity of the finite prefix."""
    C = [1]
    B = [1]
    L = 0
    m = 1
    bb = 1
    for n in range(len(seq)):
        d = seq[n]
        for i in range(1, L + 1):
            d += C[i] * seq[n - i]
        d %= p
        if d == 0:
            m += 1
            continue
        T = C[:]
        coef = d * pow(bb, p - 2, p) % p
        need = len(B) + m
        if len(C) < need:
            C.extend([0] * (need - len(C)))
        for j, bj in enumerate(B):
            C[j + m] = (C[j + m] - coef * bj) % p
        if 2 * L <= n:
            L = n + 1 - L
            B = T
            bb = d
            m = 1
        else:
            m += 1
    return L


def poly_trim(a):
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return a


def poly_mod(a, b, p):
    a = [x % p for x in a]
    poly_trim(a)
    db = len(b) - 1
    invlc = pow(b[-1], p - 2, p)
    while (len(a) > 1 or a[0] != 0) and len(a) - 1 >= db:
        shift = len(a) - 1 - db
        coef = a[-1] * invlc % p
        if coef:
            for j in range(db + 1):
                a[j + shift] = (a[j + shift] - coef * b[j]) % p
        while len(a) > 1 and a[-1] == 0:
            a.pop()
    return a


def poly_gcd(a, b, p):
    a = list(a)
    b = list(b)
    poly_trim(a)
    poly_trim(b)
    while not (len(b) == 1 and b[0] == 0):
        a, b = b, poly_mod(a, b, p)
    iv = pow(a[-1], p - 2, p)
    return [x * iv % p for x in a]


def ward_pairs(r, count=40):
    state = (r * 6364136223846793005 + 1442695040888963407) & ((1 << 64) - 1)
    for _ in range(count):
        state = (state * 6364136223846793005 + 1442695040888963407) & ((1 << 64) - 1)
        n = 2 + (state >> 17) % min(30, r - 3)
        state = (state * 6364136223846793005 + 1442695040888963407) & ((1 << 64) - 1)
        hi = 2 * r - n - 1
        m = n + state % (hi - n + 1)
        assert n <= m and m + n <= 2 * r - 1 and m + 1 <= 2 * r
        yield m, n


def analyze(curve, group):
    p, a, b, r = curve['p'], curve['a'], curve['b'], curve['r']
    P = (curve['P'][0], curve['P'][1])
    assert is_prime(p) and is_prime(r) and r != p
    assert (P[1] * P[1] - (P[0] ** 3 + a * P[0] + b)) % p == 0
    disc = (4 * pow(a, 3, p) + 27 * pow(b, 2, p)) % p
    assert disc != 0
    j = 1728 * 4 * pow(a, 3, p) * pow(disc, p - 2, p) % p
    if group == 'jzero':
        assert j == 0 and p % 3 == 1 and r % 3 == 1
    else:
        assert j not in (0, 1728)
    assert curve_mul(r, P, a, p) is None
    assert count_points(p, a, b) == r

    # s_n = x([n]P), n=0..2r-1, s_0=0 (and the only zero is n=0 mod r).
    xs = [0] * r
    R = None
    for n in range(1, r):
        R = curve_add(R, P, a, p)
        xs[n] = R[0]
    seq = xs + xs
    Lx_bm = bm(seq, p)
    S = xs[:]
    Tr1 = [p - 1] + [0] * (r - 1) + [1]
    g = poly_gcd(S, Tr1, p)
    Lx_gcd = r - (len(g) - 1)
    assert Lx_bm == Lx_gcd
    if group == 'jzero':
        assert sum(xs) % p == 0
        assert Lx_bm == r - 1
    else:
        assert Lx_bm == r

    # EDS W_n = psi_n(P), W_0=0, W_1=1.  Initialize W_2, W_3, W_4
    # from the x-coordinate identity and propagate the Ward recurrence.
    W = [0] * (2 * r + 1)
    W[1] = 1
    W[2] = 2 * P[1] % p
    W[3] = W[2] * W[2] % p * (P[0] - xs[2]) % p
    W[4] = W[3] * W[3] % p * (P[0] - xs[3]) % p * pow(W[2], p - 2, p) % p
    w2sq = W[2] * W[2] % p
    for k in range(4, r + 3):
        num = (W[k] * W[k - 2] % p * w2sq - W[3] * W[k - 1] * W[k - 1]) % p
        W[k + 1] = num * pow(W[k - 3], p - 2, p) % p
    assert W[r] == 0 and all(W[n] != 0 for n in range(1, r))
    alpha = W[r + 2] * pow(W[2] * W[r + 1] % p, p - 2, p) % p
    c = W[r + 1] * pow(alpha, p - 2, p) % p
    assert c * c % p == pow(alpha, r, p)

    # Continue the EDS to index 2r using the x-coordinate identity,
    # independently of the quoted quasi-period.
    for j in range(r + 3, 2 * r):
        val = (P[0] - xs[j % r]) % p
        W[j + 1] = val * W[j] % p * W[j] % p * pow(W[j - 1], p - 2, p) % p
    assert W[2 * r] == 0

    # Verify the full Ward recurrence on deterministic sample pairs.
    ward_count = 0
    for m, n in ward_pairs(r):
        lhs = W[m + n] * W[m - n] % p
        rhs = (W[m + 1] * W[m - 1] % p * W[n] % p * W[n]
               - W[n + 1] * W[n - 1] % p * W[m] % p * W[m]) % p
        assert lhs == rhs
        ward_count += 1

    # Verify W_{n+r} = c alpha^n W_n for every 0 <= n <= r.
    ap = 1
    for n in range(r + 1):
        assert W[n + r] == c * ap % p * W[n] % p
        ap = ap * alpha % p
    # Check x([n]P) = x(P) - W_{n-1} W_{n+1} / W_n^2 for every n in 1..r-1.
    for n in range(1, r):
        assert (P[0] - W[n - 1] * W[n + 1] % p * pow(W[n] * W[n] % p, p - 2, p)) % p == xs[n]

    # Constant-ratio normalization.  gcd(r,p-1)=1 gives a unique r-th root.
    assert math.gcd(r, p - 1) == 1
    beta = pow(alpha, pow(r, -1, p - 1), p)
    assert pow(beta, r, p) == alpha
    q = pow(beta, p - 2, p)
    T = [0] * (2 * r)
    fac = 1
    qpow = 1
    for n in range(2 * r):
        T[n] = W[n] * fac % p
        fac = fac * qpow % p
        qpow = qpow * q % p
    gamma = T[r + 1] * pow(T[1], p - 2, p) % p
    assert all(T[n + r] == gamma * T[n] % p for n in range(r))
    Lt = bm(T, p)
    assert Lt == r - 1

    return {
        'p': p, 'a': a, 'b': b, 'r': r, 'j': j, 'group': group,
        'Lx_bm': Lx_bm, 'Lx_gcd': Lx_gcd, 'x_deficit': r - Lx_bm,
        'x_sum_zero': (sum(xs) % p == 0),
        'L_tilde': Lt, 'tilde_deficit': r - Lt,
        'ward_checks': ward_count, 'alpha': alpha, 'c': c, 'gamma': gamma,
    }


def main():
    rows = []
    for c in CURVES['general']:
        rows.append(analyze(c, 'general'))
    for c in CURVES['jzero']:
        rows.append(analyze(c, 'jzero'))

    g = [row for row in rows if row['group'] == 'general']
    z = [row for row in rows if row['group'] == 'jzero']
    summary = {
        'ok': True,
        'verdict': 'supports',
        'curves': len(rows),
        'general_curves': len(g),
        'j0_curves': len(z),
        'p_min': min(row['p'] for row in rows),
        'p_max': max(row['p'] for row in rows),
        'x_bm_gcd_agreements': sum(row['Lx_bm'] == row['Lx_gcd'] for row in rows),
        'general_x_L_eq_r': sum(row['Lx_bm'] == row['r'] for row in g),
        'general_x_L_ge_r_minus_2': sum(row['Lx_bm'] >= row['r'] - 2 for row in g),
        'j0_x_L_eq_r_minus_1': sum(row['Lx_bm'] == row['r'] - 1 for row in z),
        'j0_x_L_ge_r_minus_4': sum(row['Lx_bm'] >= row['r'] - 4 for row in z),
        'j0_sum_x_zero': sum(row['x_sum_zero'] for row in z),
        'tilde_L_eq_r_minus_1': sum(row['L_tilde'] == row['r'] - 1 for row in rows),
        'tilde_L_ge_r_minus_3': sum(row['L_tilde'] >= row['r'] - 3 for row in rows),
        'tilde_deficit_min': min(row['tilde_deficit'] for row in rows),
        'tilde_deficit_max': max(row['tilde_deficit'] for row in rows),
        'ward_checks_total': sum(row['ward_checks'] for row in rows),
    }
    if len(sys.argv) == 3 and sys.argv[1] == '--write-details':
        with open(sys.argv[2], 'w') as fh:
            json.dump({'summary': summary, 'curves': rows}, fh, indent=2)
    print(json.dumps(summary, separators=(',', ':')))


if __name__ == '__main__':
    main()
