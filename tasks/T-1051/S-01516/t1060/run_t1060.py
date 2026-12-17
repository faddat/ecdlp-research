"""Standalone pure-Python stdlib runner for T-1060:
Xedni height-growth instrumentation, odd-prime torsion certification, exact mod-p
relation-lattice lambda_1^{inf}(Lambda_p) measurements, exact Fraction verification of
Theorem 1(a) and duplication-formula canonical height bound, and cross-reference to
all 40 (p, s) cells of T-1059 (S-01466).

Zero third-party dependencies (Python stdlib only).
"""
from fractions import Fraction
import json
import math
import random
import time
from pathlib import Path

MONS = [(3, 0), (2, 1), (2, 0), (1, 2), (1, 1), (1, 0), (0, 3), (0, 2), (0, 1), (0, 0)]

# Exact 5 certified prime-order curves of T-1059 (S-01466)
CURVES = [
    {"p": 293, "bits": 9, "a": 1, "b": 4, "r": 311, "G": (1, 42)},
    {"p": 2053, "bits": 12, "a": 1, "b": 3, "r": 2131, "G": (2, 1896)},
    {"p": 16411, "bits": 15, "a": 2, "b": 11, "r": 16339, "G": (3, 16072)},
    {"p": 131101, "bits": 18, "a": 1, "b": 27, "r": 131113, "G": (2, 18908)},
    {"p": 1048573, "bits": 20, "a": 1, "b": 14, "r": 1048193, "G": (1, 1048569)},
]

# Exact search radii B(p, s) and T-1059 (S-01466) recorded census results
B_IDEAL = {2: 12, 3: 8, 4: 4, 5: 3, 6: 2, 7: 2, 8: 2, 9: 2}
CELL_PLAN = {
    (293, 2): (15, 12), (293, 3): (15, 8), (293, 4): (15, 4), (293, 5): (15, 3),
    (293, 6): (15, 2), (293, 7): (15, 1), (293, 8): (15, 1), (293, 9): (15, 1),
    (2053, 2): (15, 12), (2053, 3): (15, 8), (2053, 4): (15, 4), (2053, 5): (15, 2),
    (2053, 6): (15, 2), (2053, 7): (15, 1), (2053, 8): (15, 1), (2053, 9): (15, 1),
    (16411, 2): (15, 12), (16411, 3): (15, 8), (16411, 4): (15, 3), (16411, 5): (15, 2),
    (16411, 6): (15, 1), (16411, 7): (15, 1), (16411, 8): (15, 1), (16411, 9): (15, 1),
    (131101, 2): (15, 12), (131101, 3): (15, 8), (131101, 4): (15, 3), (131101, 5): (15, 2),
    (131101, 6): (15, 1), (131101, 7): (15, 1), (131101, 8): (15, 1), (131101, 9): (15, 1),
    (1048573, 2): (15, 12), (1048573, 3): (15, 8), (1048573, 4): (15, 3), (1048573, 5): (15, 2),
    (1048573, 6): (15, 1), (1048573, 7): (15, 1), (1048573, 8): (15, 1), (1048573, 9): (15, 1),
}

# T-1059 (S-01466) recorded mean_height_bits per (p, s) for exact cross-reference
T1059_MEAN_HEIGHT = {
    (293, 2): 99.5, (293, 3): 136.8, (293, 4): 186.2, (293, 5): 207.6,
    (293, 6): 220.2, (293, 7): 262.2, (293, 8): 266.2, (293, 9): 259.8,
    (2053, 2): 123.0, (2053, 3): 196.0, (2053, 4): 255.1, (2053, 5): 291.3,
    (2053, 6): 305.2, (2053, 7): 349.2, (2053, 8): 359.5, (2053, 9): 357.7,
    (16411, 2): 168.6, (16411, 3): 233.1, (16411, 4): 324.0, (16411, 5): 374.0,
    (16411, 6): 392.2, (16411, 7): 456.8, (16411, 8): 473.0, (16411, 9): 467.0,
    (131101, 2): 206.7, (131101, 3): 293.1, (131101, 4): 383.8, (131101, 5): 446.1,
    (131101, 6): 482.9, (131101, 7): 549.3, (131101, 8): 580.1, (131101, 9): 573.1,
    (1048573, 2): 228.3, (1048573, 3): 354.2, (1048573, 4): 456.2, (1048573, 5): 537.9,
    (1048573, 6): 568.8, (1048573, 7): 647.5, (1048573, 8): 673.8, (1048573, 9): 679.2,
}

# Exact Hermite constants gamma_n for n = 1..8
HERMITE = {
    1: 1.0,
    2: 2.0 / math.sqrt(3.0),
    3: 2.0 ** (1.0 / 3.0),
    4: math.sqrt(2.0),
    5: 2.0 ** (3.0 / 5.0),
    6: (64.0 / 3.0) ** (1.0 / 6.0),
    7: 2.0 ** (6.0 / 7.0),
    8: 2.0,
}

SMALL_ODD_PRIMES = [3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61]
SEED = 202612171059


class DegenerateLift(Exception):
    pass


def is_prime(n: int) -> bool:
    if n < 2:
        return False
    for q in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % q == 0:
            return n == q
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 325, 9375, 28178, 450775, 9780504, 1795265022):
        a %= n
        if not a:
            continue
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def ec_add_fp(P, Q, a, p):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        lam = (3 * x1 * x1 + a) * pow(2 * y1, -1, p) % p
    else:
        lam = (y2 - y1) * pow(x2 - x1, -1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def ec_mul_fp(k, P, a, p):
    if k == 0 or P is None:
        return None
    if k < 0:
        k = -k
        P = (P[0], (-P[1]) % p)
    R = None
    Q = P
    while k:
        if k & 1:
            R = ec_add_fp(R, Q, a, p)
        Q = ec_add_fp(Q, Q, a, p)
        k >>= 1
    return R


def ec_neg_fp(P, p):
    return None if P is None else (P[0], (-P[1]) % p)


def certify_curves():
    for cv in CURVES:
        p, a, b, r, G = cv["p"], cv["a"], cv["b"], cv["r"], cv["G"]
        assert is_prime(p) and is_prime(r) and p.bit_length() == cv["bits"]
        assert (4 * a ** 3 + 27 * b ** 2) % p != 0
        T = math.isqrt(4 * p)
        assert abs(r - (p + 1)) <= T and 2 * r > p + 1 + T
        assert (G[1] * G[1] - (G[0] ** 3 + a * G[0] + b)) % p == 0
        assert ec_mul_fp(r, G, a, p) is None


def poly_add(a, b):
    n = max(len(a), len(b))
    return [(a[i] if i < len(a) else Fraction(0)) + (b[i] if i < len(b) else Fraction(0)) for i in range(n)]


def poly_mul(a, b):
    if not a or not b:
        return []
    out = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                if bj:
                    out[i + j] += ai * bj
    return out


def poly_scale(a, c):
    return [x * c for x in a]


def poly_eval(a, t):
    res = Fraction(0)
    for coeff in reversed(a):
        res = res * t + coeff
    return res


def poly_taylor(a, t0):
    res = [Fraction(0)]
    pw = [Fraction(1)]
    lin = [t0, Fraction(1)]
    for coeff in a:
        res = poly_add(res, poly_scale(pw, coeff))
        pw = poly_mul(pw, lin)
    return res


def exact_nullspace(rows, ncols=10):
    m = [[Fraction(v) for v in row] for row in rows]
    nrows = len(m)
    piv_cols = []
    r = 0
    for col in range(ncols):
        pr = None
        for i in range(r, nrows):
            if m[i][col] != 0:
                pr = i
                break
        if pr is None:
            continue
        m[r], m[pr] = m[pr], m[r]
        inv = Fraction(1, 1) / m[r][col]
        m[r] = [v * inv for v in m[r]]
        for i in range(nrows):
            if i != r and m[i][col] != 0:
                f = m[i][col]
                m[i] = [m[i][j] - f * m[r][j] for j in range(ncols)]
        piv_cols.append(col)
        r += 1
    piv_set = set(piv_cols)
    free_cols = [c for c in range(ncols) if c not in piv_set]
    basis = []
    for fc in free_cols:
        vec = [Fraction(0)] * ncols
        vec[fc] = Fraction(1)
        for row_idx, pc in enumerate(piv_cols):
            vec[pc] = -m[row_idx][fc]
        den = 1
        for v in vec:
            den = math.lcm(den, v.denominator)
        ivec = [int(v * den) for v in vec]
        g = 0
        for iv in ivec:
            g = math.gcd(g, abs(iv))
        if g > 1:
            ivec = [iv // g for iv in ivec]
        basis.append(ivec)
    return basis, len(piv_cols)


def h_bits(x: Fraction) -> float:
    m = max(abs(x.numerator), abs(x.denominator))
    return math.log2(m) if m > 1 else 0.0


def cubic_to_weierstrass_instrumented(cub, lifted, base_idx, p):
    x0, y0 = Fraction(lifted[base_idx][0]), Fraction(lifted[base_idx][1])
    C1 = [Fraction(0)] * 2
    B2 = [Fraction(0)] * 3
    A3 = [Fraction(0)] * 4
    for ci, (i, j) in zip(cub, MONS):
        if ci == 0:
            continue
        cf = Fraction(ci)
        for a in range(i + 1):
            ca = math.comb(i, a) * (x0 ** (i - a))
            for b in range(j + 1):
                deg_l = a + b
                if deg_l == 0:
                    continue
                term = cf * ca * math.comb(j, b) * (y0 ** (j - b))
                if deg_l == 1:
                    C1[b] += term
                elif deg_l == 2:
                    B2[b] += term
                elif deg_l == 3:
                    A3[b] += term
    if C1[1] == 0:
        raise DegenerateLift("vertical tangent")
    t0 = -C1[0] / C1[1]
    b2_t0 = poly_eval(B2, t0)
    a3_t0 = poly_eval(A3, t0)
    if b2_t0 == 0 or a3_t0 == 0:
        raise DegenerateLift("flex or R at infinity")

    D = poly_add(poly_mul(B2, B2), poly_scale(poly_mul(A3, C1), Fraction(-4)))
    while len(D) < 5:
        D.append(Fraction(0))
    tay = poly_taylor(D[:5], t0)
    while len(tay) < 5:
        tay.append(Fraction(0))
    a_val = -b2_t0
    d1, d2, d3, d4 = tay[1], tay[2], tay[3], tay[4]
    beta = d1 / (2 * a_val)
    L = d2 - beta * beta
    c3 = -8 * a_val
    c2 = 4 * L + 4 * beta * beta
    c1 = -4 * beta * d3 + 8 * a_val * d4
    c0 = d3 * d3 - 4 * L * d4
    if c3 == 0:
        raise DegenerateLift("c3 == 0")

    A = c1 * c3 - (c2 * c2) / 3
    B = (2 * c2 * c2 * c2) / 27 - (c1 * c2 * c3) / 3 + c0 * c3 * c3
    disc = 4 * A * A * A + 27 * B * B
    if disc == 0:
        raise DegenerateLift("singular Weierstrass curve")
    if A.denominator % p == 0 or B.denominator % p == 0 or disc.denominator % p == 0 or disc.numerator % p == 0:
        raise DegenerateLift("bad reduction")

    images = []
    for idx, (xi, yi) in enumerate(lifted):
        if idx == base_idx:
            images.append(None)
            continue
        dx = Fraction(xi) - x0
        dy = Fraction(yi) - y0
        if dx == 0:
            raise DegenerateLift("vertical chord")
        t = dy / dx
        if t == t0:
            raise DegenerateLift("tangent chord")
        u = Fraction(1, 1) / (t - t0)
        W = 2 * poly_eval(A3, t) * dx + poly_eval(B2, t)
        w = W * u * u
        z = w - a_val * u * u - beta * u
        v = 2 * (2 * a_val * z - L) * u + (2 * beta * z - d3)
        X = c3 * z + c2 / 3
        Y = c3 * v
        assert Y * Y == X * X * X + A * X + B
        if X.denominator % p == 0 or Y.denominator % p == 0:
            raise DegenerateLift("bad reduction of image")
        images.append((X, Y))

    Delta = -16 * disc
    j_inv = Fraction(-1728) * (4 * A) ** 3 / Delta
    stages = {
        "h_pt": max(math.log2(max(abs(xi), abs(yi), 2)) for xi, yi in lifted),
        "h_F": max(math.log2(max(abs(c), 2)) for c in cub),
        "h_t0": h_bits(t0),
        "h_D": max(h_bits(c) for c in D[:5]),
        "h_A": h_bits(A),
        "h_B": h_bits(B),
        "h_AB": max(h_bits(A), h_bits(B)),
        "h_Delta": h_bits(Delta),
        "h_j": h_bits(j_inv),
        "h_x_list": [h_bits(P[0]) for P in images if P is not None],
    }
    return A, B, images, stages


def xedni_trial(curve, s, rng, krange=3):
    p, a_c, b_c, r, G = curve["p"], curve["a"], curve["b"], curve["r"], curve["G"]
    resamples = 0
    while True:
        ks = rng.sample(range(1, r), s)
        pts_fp = [ec_mul_fp(k, G, a_c, p) for k in ks]
        lifted = [(x + p * rng.randint(0, krange), y + p * rng.randint(0, krange)) for (x, y) in pts_fp]
        rows = [[(x ** i) * (y ** j) for (i, j) in MONS] for (x, y) in lifted]
        basis, rank = exact_nullspace(rows, 10)
        if rank != s:
            resamples += 1
            continue
        for _ in range(40):
            if len(basis) == 1:
                cub = basis[0]
            else:
                weights = [rng.randint(-2, 2) for _ in basis]
                if not any(weights):
                    weights[0] = 1
                cub = [sum(w * vec[j] for w, vec in zip(weights, basis)) for j in range(10)]
                if not any(cub):
                    continue
            for bi in range(s):
                try:
                    A, B, images, stages = cubic_to_weierstrass_instrumented(cub, lifted, bi, p)
                    # Verify exact cubic vanishing and mod-p reduction of lifted points
                    for (xi, yi), (xp, yp) in zip(lifted, pts_fp):
                        assert sum(ci * (xi ** i) * (yi ** j) for ci, (i, j) in zip(cub, MONS)) == 0
                        assert xi % p == xp and yi % p == yp
                    return A, B, images, bi, lifted, cub, stages, resamples
                except DegenerateLift:
                    resamples += 1
                    continue


def count_points_small_prime(A_mod, B_mod, q):
    cnt = 1
    for x in range(q):
        rhs = (x * x * x + A_mod * x + B_mod) % q
        if rhs == 0:
            cnt += 1
        elif pow(rhs, (q - 1) // 2, q) == 1:
            cnt += 2
    return cnt


def torsion_upper_bound(A: Fraction, B: Fraction):
    g = 0
    used = 0
    for q in SMALL_ODD_PRIMES:
        if A.denominator % q == 0 or B.denominator % q == 0:
            continue
        a_q = (A.numerator * pow(A.denominator, -1, q)) % q
        b_q = (B.numerator * pow(B.denominator, -1, q)) % q
        if (4 * a_q * a_q * a_q + 27 * b_q * b_q) % q == 0:
            continue
        nq = count_points_small_prime(a_q, b_q, q)
        g = nq if g == 0 else math.gcd(g, nq)
        used += 1
        if g == 1:
            return 1, used
    return g, used


def point_order_fp(P, a_mod, p):
    if P is None:
        return 1
    max_ord = p + 1 + math.isqrt(4 * p) + 1
    m = math.isqrt(max_ord) + 1
    baby = {None: 0}
    cur = None
    for j in range(1, m):
        cur = ec_add_fp(cur, P, a_mod, p)
        if cur is None:
            return j
        if cur not in baby:
            baby[cur] = j
    step = ec_mul_fp(m, P, a_mod, p)
    neg_step = ec_neg_fp(step, p)
    giant = None
    for i in range(1, m + 2):
        giant = ec_add_fp(giant, neg_step, a_mod, p)
        if giant in baby:
            cand = i * m + baby[giant]
            if cand > 0:
                ord_p = cand
                d = 2
                tmp = ord_p
                while d * d <= tmp:
                    while tmp % d == 0:
                        tmp //= d
                        while ord_p % d == 0 and ec_mul_fp(ord_p // d, P, a_mod, p) is None:
                            ord_p //= d
                    d += 1 if d == 2 else 2
                if tmp > 1 and ord_p % tmp == 0 and ec_mul_fp(ord_p // tmp, P, a_mod, p) is None:
                    ord_p //= tmp
                return ord_p
    raise RuntimeError("BSGS failed")


def lambda1_inf_modp(pts_fp, a_mod, p):
    m = len(pts_fp)
    if m == 1:
        return point_order_fp(pts_fp[0], a_mod, p)
    max_N = p + 1 + math.isqrt(4 * p) + 1
    R_cap = int(math.ceil(max_N ** (1.0 / m))) + 2
    best = R_cap + 1
    mults = []
    for P in pts_fp:
        mp = {0: None}
        cur = None
        for c in range(1, R_cap + 1):
            cur = ec_add_fp(cur, P, a_mod, p)
            mp[c] = cur
            mp[-c] = ec_neg_fp(cur, p)
            if cur is None and c < best:
                best = c
        mults.append(mp)
    R_lim = min(R_cap, best - 1)
    if R_lim < 1:
        return best

    half = m // 2
    left_min = {}

    def enum_left(idx, cur_pt, cur_max):
        if idx == half:
            if cur_max > 0:
                prev = left_min.get(cur_pt)
                if prev is None or cur_max < prev:
                    left_min[cur_pt] = cur_max
            return
        mp = mults[idx]
        for c in range(-R_lim, R_lim + 1):
            nc = max(cur_max, abs(c))
            if nc >= best:
                continue
            enum_left(idx + 1, ec_add_fp(cur_pt, mp[c], a_mod, p), nc)

    enum_left(0, None, 0)
    if None in left_min and left_min[None] < best:
        best = left_min[None]

    def enum_right(idx, cur_pt, cur_max):
        nonlocal best
        if idx == m:
            if cur_max == 0:
                return
            if cur_pt is None and cur_max < best:
                best = cur_max
            target = ec_neg_fp(cur_pt, p)
            lv = left_min.get(target)
            if lv is not None:
                cand = max(cur_max, lv)
                if cand < best:
                    best = cand
            return
        mp = mults[idx]
        for c in range(-R_lim, R_lim + 1):
            nc = max(cur_max, abs(c))
            if nc >= best:
                continue
            enum_right(idx + 1, ec_add_fp(cur_pt, mp[c], a_mod, p), nc)

    enum_right(half, None, 0)
    assert best <= R_cap
    return best


def exact_det_frac(M):
    n = len(M)
    A = [[Fraction(M[i][j]) for j in range(n)] for i in range(n)]
    det = Fraction(1)
    for col in range(n):
        piv = None
        for r in range(col, n):
            if A[r][col] != 0:
                piv = r
                break
        if piv is None:
            return Fraction(0)
        if piv != col:
            A[col], A[piv] = A[piv], A[col]
            det = -det
        pv = A[col][col]
        det *= pv
        for r in range(col + 1, n):
            if A[r][col] != 0:
                f = A[r][col] / pv
                for c in range(col + 1, n):
                    A[r][c] -= f * A[col][c]
    return det


def exact_adj_frac(M):
    n = len(M)
    adj = [[Fraction(0)] * n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            minor = [[M[r][c] for c in range(n) if c != j] for r in range(n) if r != i]
            cof = exact_det_frac(minor)
            if (i + j) % 2 == 1:
                cof = -cof
            adj[j][i] = cof
    return adj


def verify_theorem_1a(n_trials=100, seed=1060):
    rng = random.Random(seed)
    checked = 0
    for trial in range(n_trials):
        k = 2 + (trial % 8)
        U = [[1 if i == j else 0 for j in range(k)] for i in range(k)]
        for _ in range(3 * k):
            i, j = rng.sample(range(k), 2)
            t = rng.choice([-2, -1, 1, 2])
            for r in range(k):
                U[r][i] += t * U[r][j]
        c = [U[r][0] for r in range(k)]
        B = [[rng.randint(-3, 3) for _ in range(k - 1)] for _ in range(k - 1)]
        for i in range(k - 1):
            B[i][i] += (4 if B[i][i] >= 0 else -4)
        Gp = [[sum(B[r][i] * B[r][j] for r in range(k - 1)) for j in range(k - 1)] for i in range(k - 1)]
        reg = exact_det_frac(Gp)
        assert reg > 0
        aug = [[Fraction(U[i][j]) for j in range(k)] + [Fraction(1 if i == j else 0) for j in range(k)] for i in range(k)]
        for col in range(k):
            piv = next(r for r in range(col, k) if aug[r][col] != 0)
            aug[col], aug[piv] = aug[piv], aug[col]
            inv = Fraction(1) / aug[col][col]
            aug[col] = [v * inv for v in aug[col]]
            for r in range(k):
                if r != col and aug[r][col] != 0:
                    f = aug[r][col]
                    aug[r] = [aug[r][j] - f * aug[col][j] for j in range(2 * k)]
        Uinv = [row[k:] for row in aug]
        D = [[Fraction(0)] * k for _ in range(k)]
        for i in range(k - 1):
            for j in range(k - 1):
                D[i + 1][j + 1] = Fraction(Gp[i][j])
        DU = [[sum(D[i][t] * Uinv[t][j] for t in range(k)) for j in range(k)] for i in range(k)]
        G = [[sum(Uinv[t][i] * DU[t][j] for t in range(k)) for j in range(k)] for i in range(k)]
        adjG = exact_adj_frac(G)
        for i in range(k):
            for j in range(k):
                assert adjG[i][j] == reg * c[i] * c[j]
        checked += 1
    return checked


def verify_duplication_height_bound():
    """Verify the elementary duplication-formula inequality:
       h(x(2P)) <= 4*h(x(P)) + 4*mu_bound(A, B) + log2(12)
       and h_hat_bits(P) <= 0.5*h(x(P)) + (1/3)*h(A) + (2/9)*h(B) + log2(12)/6
    on minimal and non-minimal short Weierstrass models over Q.
    """
    def ec_dbl_q(P, A):
        x1, y1 = P
        lam = (3 * x1 * x1 + A) / (2 * y1)
        x3 = lam * lam - 2 * x1
        y3 = lam * (x1 - x3) - y1
        return (x3, y3)

    tests = [
        (Fraction(0), Fraction(-2), (Fraction(3), Fraction(5))),
        (Fraction(0), Fraction(17), (Fraction(-2), Fraction(3))),
        (Fraction(-1792), Fraction(-122880), (Fraction(68), Fraction(264))),
        (Fraction(-1792), Fraction(-122880), (Fraction(160), Fraction(-1920))),
        # Non-minimal scaled model of y^2 = x^3 - 2 with u = 7/3: A' = 0, B' = -2*(7/3)^6
        (Fraction(0), Fraction(-2) * Fraction(7, 3) ** 6, (Fraction(3) * Fraction(7, 3) ** 2, Fraction(5) * Fraction(7, 3) ** 3)),
        # Non-minimal scaled model of y^2 = x^3 - 7x + 10 with P=(1,2), u = 5/2
        (Fraction(-7) * Fraction(5, 2) ** 4, Fraction(10) * Fraction(5, 2) ** 6, (Fraction(1) * Fraction(5, 2) ** 2, Fraction(2) * Fraction(5, 2) ** 3)),
    ]
    checks = 0
    for A, B, P in tests:
        assert P[1] * P[1] == P[0] ** 3 + A * P[0] + B
        hA, hB = h_bits(A), h_bits(B)
        mu_ub = 0.5 * hA + (1.0 / 3.0) * hB
        cur = P
        h0 = h_bits(P[0])
        h_hat_ub = 0.5 * h0 + (2.0 / 3.0) * mu_ub + math.log2(12.0) / 6.0
        for step in range(1, 5):
            nxt = ec_dbl_q(cur, A)
            assert nxt[1] * nxt[1] == nxt[0] ** 3 + A * nxt[0] + B
            hc, hn = h_bits(cur[0]), h_bits(nxt[0])
            assert hn <= 4.0 * hc + 4.0 * mu_ub + math.log2(12.0) + 1e-9
            cur = nxt
            checks += 1
        # Empirical canonical height at 2^4 P
        h_hat_est = h_bits(cur[0]) / (2.0 * (4 ** 4))
        assert h_hat_est <= h_hat_ub + 1e-6
    return checks


def ols_slope_intercept(xs, ys):
    n = len(xs)
    mx = sum(xs) / n
    my = sum(ys) / n
    num = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    den = sum((x - mx) ** 2 for x in xs)
    slope = num / den
    intercept = my - slope * mx
    ss_res = sum((y - (slope * x + intercept)) ** 2 for x, y in zip(xs, ys))
    ss_tot = sum((y - my) ** 2 for y in ys)
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else 1.0
    return slope, intercept, r2


def run_all(save_path=None):
    t0 = time.time()
    certify_curves()
    thm1a_ok = verify_theorem_1a(100)
    dup_checks = verify_duplication_height_bound()

    rng = random.Random(SEED)
    cell_stats = []
    modp_stats = []
    total_lifts = 0
    total_tors_free = 0
    s2to5_lifts = 0
    s2to5_tors_free = 0
    max_t1059_height_diff = 0.0

    for cv in CURVES:
        p = cv["p"]
        log2p = math.log2(p)
        for s in range(2, 10):
            trials, B = CELL_PLAN[(p, s)]
            m = s - 1
            st_lists = {k: [] for k in ["h_pt", "h_F", "h_t0", "h_D", "h_A", "h_B", "h_AB", "h_Delta", "h_j", "h_x_mean", "h_x_max", "h_x_spread", "h_hat_ub"]}
            tors_bounds = []
            lam1_list = []
            theta_p_list = []
            B_below_lam1 = 0

            for _ in range(trials):
                A, B_coef, images, bi, lifted, cub, stages, _ = xedni_trial(cv, s, rng)
                total_lifts += 1
                hx = stages["h_x_list"]
                st_lists["h_pt"].append(stages["h_pt"])
                st_lists["h_F"].append(stages["h_F"])
                st_lists["h_t0"].append(stages["h_t0"])
                st_lists["h_D"].append(stages["h_D"])
                st_lists["h_A"].append(stages["h_A"])
                st_lists["h_B"].append(stages["h_B"])
                st_lists["h_AB"].append(stages["h_AB"])
                st_lists["h_Delta"].append(stages["h_Delta"])
                st_lists["h_j"].append(stages["h_j"])
                st_lists["h_x_mean"].append(sum(hx) / len(hx))
                st_lists["h_x_max"].append(max(hx))
                st_lists["h_x_spread"].append((max(hx) / min(hx)) if (len(hx) >= 2 and min(hx) > 0) else 1.0)
                h_hat_ub = 0.5 * max(hx) + (1.0 / 3.0) * stages["h_A"] + (2.0 / 9.0) * stages["h_B"] + math.log2(12.0) / 6.0
                st_lists["h_hat_ub"].append(h_hat_ub)

                tb, _ = torsion_upper_bound(A, B_coef)
                tors_bounds.append(tb)
                if tb == 1:
                    total_tors_free += 1
                if s <= 5:
                    s2to5_lifts += 1
                    if tb == 1:
                        s2to5_tors_free += 1

                # Exact mod-p relation lattice lambda_1^{inf}(Lambda_p) for ALL 5 primes and s <= 5 (m <= 4)
                if s <= 5:
                    a_mod = (A.numerator * pow(A.denominator, -1, p)) % p
                    pts_fp = [
                        ((P[0].numerator * pow(P[0].denominator, -1, p)) % p,
                         (P[1].numerator * pow(P[1].denominator, -1, p)) % p)
                        for P in images if P is not None
                    ]
                    lam1 = lambda1_inf_modp(pts_fp, a_mod, p)
                    lam1_list.append(lam1)
                    theta_p_list.append(lam1 / (p ** (1.0 / m)))
                    if B < lam1:
                        B_below_lam1 += 1

            mean_hx = round(sum(st_lists["h_x_mean"]) / trials, 2)
            diff_59 = abs(mean_hx - T1059_MEAN_HEIGHT[(p, s)])
            if diff_59 > max_t1059_height_diff:
                max_t1059_height_diff = diff_59

            rec = {
                "p": p,
                "log2p": round(log2p, 4),
                "s": s,
                "m": m,
                "trials": trials,
                "B": B,
                "B_ideal": B_IDEAL[s],
                "reduced": B < B_IDEAL[s],
                "t1059_relations": 0,
                "mean_h_pt": round(sum(st_lists["h_pt"]) / trials, 2),
                "mean_h_F": round(sum(st_lists["h_F"]) / trials, 2),
                "mean_h_t0": round(sum(st_lists["h_t0"]) / trials, 2),
                "mean_h_D": round(sum(st_lists["h_D"]) / trials, 2),
                "mean_h_A": round(sum(st_lists["h_A"]) / trials, 2),
                "mean_h_B": round(sum(st_lists["h_B"]) / trials, 2),
                "mean_h_AB": round(sum(st_lists["h_AB"]) / trials, 2),
                "mean_h_Delta": round(sum(st_lists["h_Delta"]) / trials, 2),
                "mean_h_j": round(sum(st_lists["h_j"]) / trials, 2),
                "mean_h_x": mean_hx,
                "max_h_x": round(max(st_lists["h_x_max"]), 2),
                "mean_h_x_spread": round(sum(st_lists["h_x_spread"]) / trials, 4),
                "max_h_x_spread": round(max(st_lists["h_x_spread"]), 4),
                "mean_h_hat_ub_bits": round(sum(st_lists["h_hat_ub"]) / trials, 2),
                "tors_free_count": sum(1 for x in tors_bounds if x == 1),
                "max_tors_ub": max(tors_bounds),
            }
            if m == 1:
                rec["cert_mode"] = "complete_torsion_mazur"
                rec["h_ratio_thresh_t1"] = None
                rec["h_ratio_thresh_t12"] = None
            else:
                gam = HERMITE[m - 1]
                t1_val = (B ** (2.0 / (m - 1))) / gam
                rec["cert_mode"] = "hermite_nontrivial" if t1_val > 1.0 + 1e-9 else ("hermite_boundary" if abs(t1_val - 1.0) <= 1e-9 else "trivial_box_only")
                rec["h_ratio_thresh_t1"] = round(t1_val, 4)
                rec["h_ratio_thresh_t12"] = round(((B / 12.0) ** (2.0 / (m - 1))) / gam, 4)
            cell_stats.append(rec)

            if lam1_list:
                # Deterministic Theorem 2A packing upper bound for a reference box B_box = 1000
                B_ref = 1000
                min_l = min(lam1_list)
                mean_l = sum(lam1_list) / trials
                denom_ref = (2 * B_ref + 1) ** m - (2 * B + 1) ** m
                pack_worst = ((1.0 + 2.0 * B_ref / min_l) ** m - 1.0) / denom_ref
                pack_mean = ((1.0 + 2.0 * B_ref / mean_l) ** m - 1.0) / denom_ref
                modp_stats.append({
                    "p": p,
                    "s": s,
                    "m": m,
                    "B": B,
                    "trials": trials,
                    "min_lam1": min_l,
                    "mean_lam1": round(mean_l, 2),
                    "max_lam1": max(lam1_list),
                    "min_theta_p": round(min(theta_p_list), 4),
                    "mean_theta_p": round(sum(theta_p_list) / trials, 4),
                    "B_strictly_below_lam1_count": B_below_lam1,
                    "pack_frac_B1000_worst": round(pack_worst, 6),
                    "pack_frac_B1000_mean": round(pack_mean, 6),
                })

    slopes = {}
    for s in range(2, 10):
        rows_s = [r for r in cell_stats if r["s"] == s]
        xs = [r["log2p"] for r in rows_s]
        s_dict = {"s": s, "m": s - 1}
        for field in ["mean_h_F", "mean_h_D", "mean_h_A", "mean_h_B", "mean_h_AB", "mean_h_Delta", "mean_h_x", "mean_h_hat_ub_bits"]:
            ys = [r[field] for r in rows_s]
            sl, ic, r2 = ols_slope_intercept(xs, ys)
            s_dict[field.replace("mean_", "slope_")] = round(sl, 2)
            s_dict[field.replace("mean_", "r2_")] = round(r2, 4)
        s_dict["max_spread_all_p"] = round(max(r["max_h_x_spread"] for r in rows_s), 4)
        s_dict["mean_spread_all_p"] = round(sum(r["mean_h_x_spread"] for r in rows_s) / len(rows_s), 4)
        s_dict["c_k_eq_s"] = round(2.0 / (s * (s - 1)), 6)
        s_dict["c_k_eq_m"] = 1.0 if s == 2 else round(2.0 / ((s - 1) * (s - 2)), 6)
        slopes[str(s)] = s_dict

    out = {
        "seed": SEED,
        "curves_certified": len(CURVES),
        "thm1a_exact_checks": thm1a_ok,
        "duplication_bound_checks": dup_checks,
        "total_cells": len(cell_stats),
        "total_lifts": total_lifts,
        "max_t1059_height_diff_bits": round(max_t1059_height_diff, 4),
        "total_tors_free_certified": total_tors_free,
        "tors_free_fraction": round(total_tors_free / total_lifts, 4),
        "s2to5_tors_free_certified": s2to5_tors_free,
        "s2to5_lifts": s2to5_lifts,
        "modp_cells_measured": len(modp_stats),
        "modp_lifts_measured": sum(r["trials"] for r in modp_stats),
        "slopes_by_s": slopes,
        "modp_lattice_stats": modp_stats,
        "cells": cell_stats,
        "runtime_s": round(time.time() - t0, 2),
    }
    if save_path is not None:
        Path(save_path).write_text(json.dumps(out, indent=1))
    return out


if __name__ == "__main__":
    out_file = Path(__file__).parent / "t1060_results.json"
    res = run_all(out_file)
    print(f"Completed in {res['runtime_s']} s | lifts={res['total_lifts']} | tors_free={res['total_tors_free_certified']}/{res['total_lifts']} (s<=5: {res['s2to5_tors_free_certified']}/{res['s2to5_lifts']}) | max_t1059_diff={res['max_t1059_height_diff_bits']}")
    for r in res["modp_lattice_stats"]:
        if r["p"] == 131101:
            print(f"p={r['p']:6d}, s={r['s']} (m={r['m']}), B={r['B']:2d}: lam1 in [{r['min_lam1']:6d}, {r['max_lam1']:6d}] (mean {r['mean_lam1']:8.1f}), theta in [{r['min_theta_p']:.3f}, mean {r['mean_theta_p']:.3f}], B<lam1: {r['B_strictly_below_lam1_count']}/{r['trials']}, pack_B1000_mean={r['pack_frac_B1000_mean']:.6f}")
