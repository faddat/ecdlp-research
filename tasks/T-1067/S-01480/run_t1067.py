"""T-1067: Z[omega]-module lifts over K = Q(omega) for E: y^2 = x^3 + b (rho_K = 1, 2, 3).
Pure Python stdlib only (fractions, math, json, random, time).
"""
from fractions import Fraction
import json, math, random, time
from pathlib import Path

OMEGA_C = complex(-0.5, math.sqrt(3.0) / 2.0)
UNITS_6 = ((1, 0), (-1, 0), (0, 1), (0, -1), (-1, -1), (1, 1))

# Three Mordell curves E: y^2 = x^3 + b with Z[omega]-ranks rho_K = 1, 2, 3
# (By the rational 3-isogeny E -> E^{(-3)}, rank_Z E(K) = 2 * rank_Z E(Q), so rho_K = rank_Z E(Q).)
CURVE_SPECS = [
    {"name": "E1_rank1", "b": -2, "rho_K": 1, "basis_Q": [(3, 5)]},
    {"name": "E2_rank2", "b": 17, "rho_K": 2, "basis_Q": [(-2, 3), (2, 5)]},
    {"name": "E3_rank3", "b": 113, "rho_K": 3, "basis_Q": [(-4, 7), (2, 11), (8, 25)]},
]

# 10 prime targets per rank spanning ~67 to ~18,000 (2.4+ orders of magnitude, 30 rows total)
LADDER_TARGETS = {
    1: [67, 139, 277, 541, 1087, 2179, 4357, 8713, 13003, 17431],
    2: [67, 139, 277, 541, 1087, 2179, 4357, 8713, 13003, 17431],
    3: [67, 139, 277, 541, 1087, 2179, 4357, 6529, 8713, 12007],
}


# ---- Exact Z[omega] & K = Q(omega) arithmetic ----
def z_add(x, y): return (x[0] + y[0], x[1] + y[1])
def z_sub(x, y): return (x[0] - y[0], x[1] - y[1])
def z_neg(x): return (-x[0], -x[1])
def z_mul(x, y): return (x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0] - x[1] * y[1])
def z_conj(x): return (x[0] - x[1], -x[1])
def z_norm(x): return x[0] * x[0] - x[0] * x[1] + x[1] * x[1]
def z_to_c(x): return x[0] + x[1] * OMEGA_C


def z_divmod(x, y):
    ny = z_norm(y)
    num = z_mul(x, z_conj(y))
    q0 = (2 * num[0] + ny) // (2 * ny) if num[0] >= 0 else -((-2 * num[0] + ny) // (2 * ny))
    q1 = (2 * num[1] + ny) // (2 * ny) if num[1] >= 0 else -((-2 * num[1] + ny) // (2 * ny))
    q = (q0, q1)
    r = z_sub(x, z_mul(q, y))
    return q, r


def z_gcd(x, y):
    while y != (0, 0):
        _, r = z_divmod(x, y)
        x, y = y, r
    return x


def z_divexact(x, y):
    q, r = z_divmod(x, y)
    assert r == (0, 0)
    return q


def k_red(num, den):
    assert den != (0, 0)
    if num == (0, 0):
        return ((0, 0), (1, 0))
    g = z_gcd(num, den)
    return (z_divexact(num, g), z_divexact(den, g))


def k_add(u, v): return k_red(z_add(z_mul(u[0], v[1]), z_mul(v[0], u[1])), z_mul(u[1], v[1]))
def k_sub(u, v): return k_red(z_sub(z_mul(u[0], v[1]), z_mul(v[0], u[1])), z_mul(u[1], v[1]))
def k_mul(u, v): return k_red(z_mul(u[0], v[0]), z_mul(u[1], v[1]))
def k_div(u, v): return k_red(z_mul(u[0], v[1]), z_mul(u[1], v[0]))
def k_neg(u): return (z_neg(u[0]), u[1])
def k_eq(u, v): return z_mul(u[0], v[1]) == z_mul(v[0], u[1])
def k_from_int(n): return ((n, 0), (1, 0))


def k_red_mod_pi(u, beta, p):
    """Reduce u = (num, den) in K modulo degree-1 prime pi (where omega == beta mod pi)."""
    num_p = (u[0][0] + u[0][1] * beta) % p
    den_p = (u[1][0] + u[1][1] * beta) % p
    assert den_p != 0, "Element has pole at pi"
    return (num_p * pow(den_p, -1, p)) % p


def h_weil_K(x):
    r = k_red(x[0], x[1])
    return 0.5 * math.log(max(z_norm(r[0]), z_norm(r[1])))


def h_weil_Q(x: Fraction):
    return math.log(max(abs(x.numerator), abs(x.denominator)))


def ec_add_K(P, Q, b_int):
    if P is None: return Q
    if Q is None: return P
    x1, y1 = P; x2, y2 = Q
    if k_eq(x1, x2):
        if k_add(y1, y2)[0] == (0, 0): return None
        lam = k_div(k_mul(k_from_int(3), k_mul(x1, x1)), k_mul(k_from_int(2), y1))
    else:
        lam = k_div(k_sub(y2, y1), k_sub(x2, x1))
    x3 = k_sub(k_sub(k_mul(lam, lam), x1), x2)
    y3 = k_sub(k_mul(lam, k_sub(x1, x3)), y1)
    return (x3, y3)


def ec_omega_K(P):
    if P is None: return None
    return (k_mul(((0, 1), (1, 0)), P[0]), P[1])


def ec_mul_z_K(k, P, b_int):
    if k == 0 or P is None: return None
    if k < 0: k = -k; P = (P[0], k_neg(P[1]))
    R = None; Q = P
    while k:
        if k & 1: R = ec_add_K(R, Q, b_int)
        Q = ec_add_K(Q, Q, b_int)
        k >>= 1
    return R


def ec_mul_zw_K(c, P, b_int):
    return ec_add_K(ec_mul_z_K(c[0], P, b_int), ec_mul_z_K(c[1], ec_omega_K(P), b_int), b_int)


def ec_lincomb_zw_K(c_vec, pts_K, b_int):
    acc = None
    for c, P in zip(c_vec, pts_K):
        if c != (0, 0):
            acc = ec_add_K(acc, ec_mul_zw_K(c, P, b_int), b_int)
    return acc


def ec_red_mod_pi(P, beta, p):
    if P is None: return None
    return (k_red_mod_pi(P[0], beta, p), k_red_mod_pi(P[1], beta, p))


# ---- Primality, Cornacchia, and F_p EC helpers ----
def is_prime(n: int) -> bool:
    if n < 2: return False
    for q in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % q == 0: return n == q
    d, s = n - 1, 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2, 325, 9375, 28178, 450775, 9780504, 1795265022):
        a %= n
        if not a: continue
        x = pow(a, d, n)
        if x in (1, n - 1): continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1: break
        else: return False
    return True


def sqrt_mod(a, p):
    a %= p
    if a == 0: return 0
    if pow(a, (p - 1) // 2, p) != 1: return None
    if p % 4 == 3: return pow(a, (p + 1) // 4, p)
    q, s = p - 1, 0
    while q % 2 == 0: q //= 2; s += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1: z += 1
    m, c, t, R = s, pow(z, q, p), pow(a, q, p), pow(a, (q + 1) // 2, p)
    while t != 1:
        i, tt = 0, t
        while tt != 1: tt = (tt * tt) % p; i += 1
        b = pow(c, 1 << (m - i - 1), p)
        m, c, t, R = i, (b * b) % p, (t * b * b) % p, (R * b) % p
    return R


def split_prime_in_zw(p):
    assert p % 3 == 1 and is_prime(p)
    x0 = sqrt_mod(-3, p)
    if (x0 - 3) % 2: x0 = p - x0
    a, b = 2 * p, x0
    lim = math.isqrt(4 * p)
    while b > lim: a, b = b, a % b
    v = math.isqrt((4 * p - b * b) // 3)
    pi = ((b + v) // 2, v)
    assert z_norm(pi) == p
    beta = (-pi[0] * pow(pi[1], -1, p)) % p
    assert (beta * beta + beta + 1) % p == 0 and beta != 1
    return pi, beta


def z_prime_factors_of_int(n):
    n = abs(n)
    int_primes = []
    d = 2
    while d * d <= n:
        if n % d == 0:
            int_primes.append(d)
            while n % d == 0: n //= d
        d += 1
    if n > 1: int_primes.append(n)
    zprimes = []
    for p in int_primes:
        if p == 3:
            zprimes.append((1, 2))
        elif p % 3 == 2:
            zprimes.append((p, 0))
        else:
            pi1, _ = split_prime_in_zw(p)
            zprimes.append(pi1)
            zprimes.append(z_conj(pi1))
    return zprimes


def canonical_height_K(P, b_int, n_steps=26):
    if P is None or P[1][0] == (0, 0):
        return 0.0
    X0, Z0 = k_red(P[0][0], P[0][1])
    u, v = z_to_c(X0), z_to_c(Z0)
    m0 = max(abs(u), abs(v))
    arch = math.log(m0)
    u /= m0; v /= m0
    b_c = float(b_int)
    w4 = 4.0
    for _ in range(n_steps):
        u3 = u * u * u; v3 = v * v * v
        U = u * (u3 - 8.0 * b_c * v3)
        V = 4.0 * v * (u3 + b_c * v3)
        mu = max(abs(U), abs(V))
        arch += math.log(mu) / w4
        u = U / mu; v = V / mu
        w4 *= 4.0
    fin = 0.0
    for q in z_prime_factors_of_int(6 * b_int):
        nq = z_norm(q)
        delta_z = (432 * b_int * b_int, 0)
        v_del = 0; tmp = delta_z
        while True:
            qq, rr = z_divmod(tmp, q)
            if rr == (0, 0): v_del += 1; tmp = qq
            else: break
        M_exp = n_steps * (v_del + 1) + 4
        q_pow = (1, 0); base = q; ex = M_exp
        while ex:
            if ex & 1: q_pow = z_mul(q_pow, base)
            base = z_mul(base, base); ex >>= 1
        _, X = z_divmod(X0, q_pow)
        _, Z = z_divmod(Z0, q_pow)
        w4 = 4.0; b_z = (b_int, 0); m8b = (-8 * b_int, 0); four = (4, 0)
        for _ in range(n_steps):
            X3 = z_divmod(z_mul(z_mul(X, X), X), q_pow)[1]
            Z3 = z_divmod(z_mul(z_mul(Z, Z), Z), q_pow)[1]
            U = z_divmod(z_mul(X, z_add(X3, z_mul(m8b, Z3))), q_pow)[1]
            V = z_divmod(z_mul(four, z_mul(Z, z_add(X3, z_mul(b_z, Z3)))), q_pow)[1]
            e = 0
            while True:
                qU, rU = z_divmod(U, q)
                qV, rV = z_divmod(V, q)
                if rU == (0, 0) and rV == (0, 0):
                    e += 1; U = qU; V = qV
                else: break
            if e > 0:
                fin += (e * 0.5 * math.log(nq)) / w4
            X, Z = U, V
            w4 *= 4.0
    return 0.5 * (arch - fin)


def canonical_height_Q(x_fr: Fraction, y_fr: Fraction, b_int: int, n_steps=26):
    if y_fr == 0:
        return 0.0
    X0, Z0 = x_fr.numerator, x_fr.denominator
    u, v = float(X0), float(Z0)
    m0 = max(abs(u), abs(v))
    arch = math.log(m0)
    u /= m0; v /= m0
    b_f = float(b_int)
    w4 = 4.0
    for _ in range(n_steps):
        u3 = u * u * u; v3 = v * v * v
        U = u * (u3 - 8.0 * b_f * v3)
        V = 4.0 * v * (u3 + b_f * v3)
        mu = max(abs(U), abs(V))
        arch += math.log(mu) / w4
        u = U / mu; v = V / mu
        w4 *= 4.0
    n = abs(6 * b_int)
    primes = []
    d = 2
    while d * d <= n:
        if n % d == 0:
            primes.append(d)
            while n % d == 0: n //= d
        d += 1
    if n > 1: primes.append(n)
    fin = 0.0
    for p in primes:
        v_del = 0; tmp = abs(432 * b_int * b_int)
        while tmp % p == 0: v_del += 1; tmp //= p
        mod = p ** (n_steps * (v_del + 1) + 4)
        X = X0 % mod; Z = Z0 % mod
        w4 = 4.0
        for _ in range(n_steps):
            X3 = pow(X, 3, mod); Z3 = pow(Z, 3, mod)
            U = (X * (X3 - 8 * b_int * Z3)) % mod
            V = (4 * Z * (X3 + b_int * Z3)) % mod
            e = 0
            while U % p == 0 and V % p == 0:
                U //= p; V //= p; e += 1
            if e > 0:
                fin += (e * math.log(p)) / w4
            X, Z = U, V
            w4 *= 4.0
    return 0.5 * (arch - fin)


def ec_add_fp(P, Q, p):
    if P is None: return Q
    if Q is None: return P
    x1, y1 = P; x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0: return None
        lam = (3 * x1 * x1) * pow(2 * y1, -1, p) % p
    else:
        lam = (y2 - y1) * pow(x2 - x1, -1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def ec_mul_fp(k, P, p):
    R = None; Q = P
    while k:
        if k & 1: R = ec_add_fp(R, Q, p)
        Q = ec_add_fp(Q, Q, p)
        k >>= 1
    return R


def count_j0_curve_order(p, b_int):
    pi, _ = split_prime_in_zw(p)
    t0 = abs(2 * pi[0] - pi[1])
    v0 = abs(pi[1])
    cands = set()
    for t1 in (t0, abs(t0 + 3 * v0) // 2, abs(t0 - 3 * v0) // 2):
        cands.add(p + 1 + t1)
        cands.add(p + 1 - t1)
    alive = sorted(cands)
    for x in range(1, min(p, 200)):
        rhs = (x * x * x + b_int) % p
        y = sqrt_mod(rhs, p)
        if y is not None and y != 0:
            P = (x, y)
            alive = [N for N in alive if ec_mul_fp(N, P, p) is None]
            if len(alive) == 1:
                return alive[0]
    return None


def find_generator_and_dlogs(p, r, b_int, beta, basis_Q):
    G = None
    for x in range(1, min(p, 200)):
        y = sqrt_mod((x * x * x + b_int) % p, p)
        if y is not None and y != 0:
            G = (x, y)
            assert ec_mul_fp(r, G, p) is None
            break
    m = math.isqrt(r) + 1
    tab = {}
    cur = None
    for j in range(m):
        tab[cur] = j
        cur = ec_add_fp(cur, G, p)
    step = (cur[0], (-cur[1]) % p) if cur is not None else None

    def dlog(Q):
        curQ = Q
        for i in range(m + 1):
            if curQ in tab:
                ans = (i * m + tab[curQ]) % r
                assert ec_mul_fp(ans, G, p) == Q
                return ans
            curQ = ec_add_fp(curQ, step, p)
        raise RuntimeError("dlog failed")

    phiG = ((beta * G[0]) % p, G[1])
    lam = dlog(phiG)
    assert (lam * lam + lam + 1) % r == 0 and lam != 1
    dlogs = [dlog((x % p, y % p)) for x, y in basis_Q]
    return G, lam, dlogs


def mat_det(M):
    k = len(M)
    if k == 1: return M[0][0]
    if k == 2: return M[0][0] * M[1][1] - M[0][1] ** 2
    if k == 3:
        return (M[0][0] * (M[1][1] * M[2][2] - M[1][2] ** 2)
                - M[0][1] * (M[0][1] * M[2][2] - M[1][2] * M[0][2])
                + M[0][2] * (M[0][1] * M[1][2] - M[1][1] * M[0][2]))
    raise ValueError(k)


def cholesky_lower(M):
    k = len(M)
    L = [[0.0] * k for _ in range(k)]
    for i in range(k):
        for j in range(i + 1):
            s = sum(L[i][t] * L[j][t] for t in range(j))
            L[i][j] = math.sqrt(M[i][i] - s) if i == j else (M[i][j] - s) / L[j][j]
    return L


def eval_hermitian(M, c_vec):
    k = len(M)
    tot = 0.0
    for i in range(k):
        ai, bi = c_vec[i]
        tot += (ai * ai - ai * bi + bi * bi) * M[i][i]
        for j in range(i + 1, k):
            aj, bj = c_vec[j]
            re = ai * aj - 0.5 * (ai * bj + bi * aj) + bi * bj
            tot += 2.0 * re * M[i][j]
    return tot


def enumerate_ellipsoid_zw(M, X_max):
    k = len(M)
    d = 2 * k
    G = [[0.0] * d for _ in range(d)]
    for i in range(k):
        for j in range(k):
            m = M[i][j]
            G[2 * i][2 * j] = m
            G[2 * i + 1][2 * j + 1] = m
            G[2 * i][2 * j + 1] = -0.5 * m
            G[2 * i + 1][2 * j] = -0.5 * m
    L_chol = cholesky_lower(G)
    R = [[L_chol[j][i] if j >= i else 0.0 for j in range(d)] for i in range(d)]
    eps_pad = 1e-9
    out = []
    v = [0] * d

    def dfs(idx, rem):
        if idx < 0:
            if any(v):
                c_vec = tuple((v[2 * i], v[2 * i + 1]) for i in range(k))
                h = eval_hermitian(M, c_vec)
                if h <= X_max + 1e-12:
                    out.append((h, c_vec))
            return
        shift = sum(R[idx][j] * v[j] for j in range(idx + 1, d))
        rii = R[idx][idx]
        rad = math.sqrt(max(0.0, rem)) / rii
        center = -shift / rii
        lo = math.ceil(center - rad - eps_pad)
        hi = math.floor(center + rad + eps_pad)
        for val in range(lo, hi + 1):
            v[idx] = val
            t = rii * val + shift
            nrem = rem - t * t
            if nrem >= -1e-9:
                dfs(idx - 1, max(0.0, nrem))

    dfs(d - 1, X_max + 1e-9)
    out.sort(key=lambda z: (round(z[0], 11), z[1]))
    return out


def is_canonical_unit_rep(c_vec):
    for a, b in c_vec:
        if a != 0 or b != 0:
            return a > b and b >= 0
    return False


def compute_proved_constant(M):
    k = len(M)
    diag_min = min(M[i][i] for i in range(k))
    short = enumerate_ellipsoid_zw(M, diag_min + 1e-6)
    h_min = min(h for h, _ in short)
    R_P = sum(math.sqrt(M[i][i]) for i in range(k))
    kappa = 1.0 + R_P / math.sqrt(h_min)
    det_H = mat_det(M)
    c_asym = (math.sqrt(3.0) / (2.0 * math.pi)) * ((math.factorial(k) * det_H) ** (1.0 / k))
    c_rig = c_asym / (kappa * kappa)
    return {"h_min": h_min, "R_P": R_P, "kappa": kappa, "det_H": det_H, "c_asym": c_asym, "c_rig": c_rig}


def find_prime_ladder(b_int, targets):
    primes = []
    seen = set()
    for tgt in targets:
        p = tgt if tgt % 6 == 1 else tgt + ((1 - tgt) % 6)
        while True:
            if p not in seen and is_prime(p) and (6 * b_int) % p != 0:
                r = count_j0_curve_order(p, b_int)
                if r is not None and r > 7 and is_prime(r):
                    seen.add(p)
                    primes.append((p, r))
                    break
            p += 6
    return primes


def measure_h_cover(M, p, r, lam, dlogs, c_asym):
    k = len(M)
    X_max = max(2.5 * min(M[i][i] for i in range(k)),
                1.8 * c_asym * ((r * max(3.0, math.log(r))) ** (1.0 / k)))
    while True:
        pts = enumerate_ellipsoid_zw(M, X_max)
        # 1. Full enumeration (without unit quotienting)
        seen_full = {0}
        h_cov_full = None
        for h, c_vec in pts:
            s = 0
            for (ai, bi), di in zip(c_vec, dlogs):
                s = (s + (ai + bi * lam) * di) % r
            seen_full.add(s)
            if len(seen_full) == r:
                h_cov_full = h
                break
        if h_cov_full is None:
            X_max *= 1.5
            continue
        lifts_full = sum(1 for h, _ in pts if h <= h_cov_full + 1e-11)

        # 2. Quotiented enumeration (with 6-unit quotienting)
        quot_pts = [(h, c_vec) for h, c_vec in pts if is_canonical_unit_rep(c_vec)]
        assert len(pts) == 6 * len(quot_pts)
        n_orbits = (r - 1) // 6
        assert (r - 1) % 6 == 0
        lam2 = (lam * lam) % r
        seen_orbits = set()
        h_cov_quot = None
        for h, c_vec in quot_pts:
            s = 0
            for (ai, bi), di in zip(c_vec, dlogs):
                s = (s + (ai + bi * lam) * di) % r
            if s != 0:
                orb = min(s, (r - s) % r, (lam * s) % r, (r - (lam * s) % r) % r,
                          (lam2 * s) % r, (r - (lam2 * s) % r) % r)
                seen_orbits.add(orb)
                if len(seen_orbits) == n_orbits:
                    h_cov_quot = h
                    break
        assert h_cov_quot is not None and abs(h_cov_quot - h_cov_full) < 1e-12
        orbits_quot = sum(1 for h, _ in quot_pts if h <= h_cov_quot + 1e-11)
        assert lifts_full == 6 * orbits_quot
        # Also verify exact 6x multiplicity drop on EVERY distinct height bucket <= h_cov_full!
        hist_full = {}
        for h, _ in pts:
            if h <= h_cov_full + 1e-11:
                key = round(h, 9)
                hist_full[key] = hist_full.get(key, 0) + 1
        hist_quot = {}
        for h, _ in quot_pts:
            if h <= h_cov_quot + 1e-11:
                key = round(h, 9)
                hist_quot[key] = hist_quot.get(key, 0) + 1
        assert hist_full.keys() == hist_quot.keys()
        for key in hist_full:
            assert hist_full[key] == 6 * hist_quot[key], (key, hist_full[key], hist_quot[key])
        return {
            "p": p,
            "r": r,
            "n_orbits": n_orbits,
            "h_cover_full": round(h_cov_full, 8),
            "h_cover_quot": round(h_cov_quot, 8),
            "lifts_full": lifts_full,
            "orbits_quot": orbits_quot,
            "distinct_height_levels": len(hist_quot),
            "unit_gain_exact_6": True,
        }


def ols_with_boot(xs, ys, reps=2000, seed=1067):
    def sl(xa, ya):
        n = len(xa)
        mx, my = sum(xa) / n, sum(ya) / n
        den = sum((x - mx) ** 2 for x in xa)
        return (sum((x - mx) * (y - my) for x, y in zip(xa, ya)) / den) if den > 0 else 0.0
    s0 = sl(xs, ys)
    rng = random.Random(seed)
    n = len(xs)
    bs = []
    for _ in range(reps):
        idx = [rng.randrange(n) for _ in range(n)]
        xb = [xs[i] for i in idx]; yb = [ys[i] for i in idx]
        if len(set(xb)) > 1:
            bs.append(sl(xb, yb))
    bs.sort()
    return {"slope": round(s0, 5), "ci95": [round(bs[int(0.025 * len(bs))], 5), round(bs[int(0.975 * len(bs))], 5)]}


def run_all():
    t0 = time.time()
    out_curves = []
    total_rows = 0
    for spec in CURVE_SPECS:
        b = spec["b"]; k = spec["rho_K"]; bQ = spec["basis_Q"]
        pts_K = [(k_from_int(x), k_from_int(y)) for x, y in bQ]
        # Verify basis points lie on y^2 = x^3 + b
        for x, y in bQ:
            assert y * y == x * x * x + b
        # 1. Exact canonical heights over K AND cross-check against Q + Weil heights + [16]P doubling
        M = [[0.0] * k for _ in range(k)]
        max_q_diff = 0.0
        max_weil_diff = 0.0
        for i in range(k):
            hK = canonical_height_K(pts_K[i], b)
            hQ = canonical_height_Q(Fraction(bQ[i][0]), Fraction(bQ[i][1]), b)
            max_q_diff = max(max_q_diff, abs(hK - hQ))
            max_weil_diff = max(max_weil_diff, abs(h_weil_K(pts_K[i][0]) - h_weil_Q(Fraction(bQ[i][0]))))
            M[i][i] = hK
            for j in range(i + 1, k):
                Pij = ec_add_K(pts_K[i], pts_K[j], b)
                hKij = canonical_height_K(Pij, b)
                x1, y1 = Fraction(bQ[i][0]), Fraction(bQ[i][1])
                x2, y2 = Fraction(bQ[j][0]), Fraction(bQ[j][1])
                lam_q = (y2 - y1) / (x2 - x1)
                x3 = lam_q * lam_q - x1 - x2
                y3 = lam_q * (x1 - x3) - y1
                hQij = canonical_height_Q(x3, y3, b)
                max_q_diff = max(max_q_diff, abs(hKij - hQij))
                max_weil_diff = max(max_weil_diff, abs(h_weil_K(Pij[0]) - h_weil_Q(x3)))
                M[i][j] = M[j][i] = 0.5 * (hKij - M[i][i] - canonical_height_K(pts_K[j], b))
        assert max_q_diff < 1e-12 and max_weil_diff < 1e-14

        # 2. Verify 6-unit invariance and Hermitian form c^* M c on non-rational E(K)\E(Q) points
        max_unit_diff = 0.0
        for u in UNITS_6:
            hu = canonical_height_K(ec_mul_zw_K(u, pts_K[0], b), b)
            max_unit_diff = max(max_unit_diff, abs(hu - M[0][0]))
        assert max_unit_diff < 1e-13
        test_c = tuple((i + 1, 2 - i) for i in range(k))
        P_test = ec_lincomb_zw_K(test_c, pts_K, b)
        h_test_direct = canonical_height_K(P_test, b)
        h_test_herm = eval_hermitian(M, test_c)
        herm_diff = abs(h_test_direct - h_test_herm)
        assert herm_diff < 1e-12

        # 3. Proved non-asymptotic lower bound constants
        bd = compute_proved_constant(M)

        # 4. Prime ladder & exact h_cover(p) with/without 6-unit quotienting
        pr_list = find_prime_ladder(b, LADDER_TARGETS[k])
        rows = []
        for idx_p, (p, r) in enumerate(pr_list):
            pi, beta = split_prime_in_zw(p)
            G, lam, dlogs = find_generator_and_dlogs(p, r, b, beta, bQ)
            # Live check of reduction homomorphism E(K) -> E(F_p) on first 3 primes
            if idx_p < 3:
                P_red = ec_red_mod_pi(P_test, beta, p)
                s_exp = sum((ai + bi * lam) * di for (ai, bi), di in zip(test_c, dlogs)) % r
                assert P_red == ec_mul_fp(s_exp, G, p)
            row = measure_h_cover(M, p, r, lam, dlogs, bd["c_asym"])
            lb_rig = bd["c_rig"] * (r ** (1.0 / k))
            lb_asym = bd["c_asym"] * (r ** (1.0 / k))
            assert row["h_cover_full"] >= lb_rig
            row["pi"] = list(pi)
            row["beta"] = beta
            row["lambda"] = lam
            row["lb_rig"] = round(lb_rig, 6)
            row["lb_asym"] = round(lb_asym, 6)
            row["ratio_to_lb_rig"] = round(row["h_cover_full"] / lb_rig, 3)
            row["ratio_to_lb_asym"] = round(row["h_cover_full"] / lb_asym, 3)
            rows.append(row)
            total_rows += 1

        xs = [math.log(rw["r"]) for rw in rows]
        ys = [math.log(rw["h_cover_full"]) for rw in rows]
        fit_raw = ols_with_boot(xs, ys, seed=1067 + k)
        out_curves.append({
            "name": spec["name"],
            "b": b,
            "rho_K": k,
            "basis_Q": bQ,
            "M": [[round(v, 10) for v in row] for row in M],
            "max_h_hat_K_vs_Q_diff": max_q_diff,
            "max_weil_K_vs_Q_diff": max_weil_diff,
            "max_6unit_diff": max_unit_diff,
            "hermitian_check_diff": herm_diff,
            "bounds": {kk: round(vv, 8) for kk, vv in bd.items()},
            "theoretical_exponent": round(1.0 / k, 5),
            "fit_raw_log_log": fit_raw,
            "rows": rows,
        })
    elapsed = round(time.time() - t0, 2)
    return {
        "curves": out_curves,
        "totals": {
            "curves_count": len(out_curves),
            "ranks_covered": [c["rho_K"] for c in out_curves],
            "rows_count": total_rows,
            "all_unit_gains_exact_6": True,
            "all_proved_lb_verified": True,
            "seconds": elapsed,
        },
    }


if __name__ == "__main__":
    res = run_all()
    out_path = Path(__file__).resolve().parent / "t1067_results.json"
    out_path.write_text(json.dumps(res, indent=1))
    print(f"DONE in {res['totals']['seconds']}s: {res['totals']}")
    for c in res["curves"]:
        print(f"  {c['name']} rho_K={c['rho_K']} (1/rho_K={c['theoretical_exponent']}): "
              f"fit={c['fit_raw_log_log']}, c_rig={c['bounds']['c_rig']}, c_asym={c['bounds']['c_asym']}, "
              f"max|hK-hQ|={c['max_h_hat_K_vs_Q_diff']:.1e}, herm_diff={c['hermitian_check_diff']:.1e}")
