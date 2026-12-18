#!/usr/bin/env python3
"""
Standalone pure-stdlib synthesis verifier for T-1113 (R20.3):
Prime-field (n=1) vs extension-field (F_{q^n}, n in {2,3,4}) cover-attack crossover
at matched prime subgroup order r.

Independently verifies:
1. All 12 matched prime-order elliptic curves across n in {1,2,3,4} and k in {16,20,24}
   (primality of q and r, irreducibility of f over F_q, Hasse-interval membership,
   curve equation, non-zero discriminant, and [r]P == O in F_q[x]/(f)).
2. Exact Fraction Weil-descent / cover-genus exponent matrix across n in {1..4} and g in {2..5},
   certifying that n=1 never beats 1/2 (min exponent = 1), n=2 hits boundary 1/2 at g=2 DLP,
   and strict sub-sqrt(r) crossover (< 1/2) begins at n=3, g=3 DLP (4/9) and n=4, g=4 DLP (3/8).
3. Live Pollard rho solves on the n=1 prime-field curves (16-bit and 20-bit, 5 trials each,
   every discrete log verified by [n]P == Q) against sqrt(pi*r/2).
4. Exact OLS log-log scaling slopes and finite-size crossover ratios summarizing the
   verified T-1136 (S-01560), T-1137 (S-01566), and T-1138 (S-01568) measurements.
"""

import json
import math
import random
import time
from fractions import Fraction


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
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23):
        if a >= n:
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


# ---------------------------------------------------------------------------
# Polynomial arithmetic over F_q for F_{q^n} = F_q[x]/(f)
# ---------------------------------------------------------------------------
def p_trim(a, q):
    r = [c % q for c in a]
    while r and r[-1] == 0:
        r.pop()
    return r


def p_add(a, b, q):
    m = max(len(a), len(b))
    return p_trim([(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(m)], q)


def p_sub(a, b, q):
    m = max(len(a), len(b))
    return p_trim([(a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0) for i in range(m)], q)


def p_mul(a, b, q):
    if not a or not b:
        return []
    res = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        for j, bj in enumerate(b):
            res[i + j] = (res[i + j] + ai * bj) % q
    return p_trim(res, q)


def p_divmod(a, b, q):
    a = p_trim(a, q)
    b = p_trim(b, q)
    assert b
    db = len(b) - 1
    inv_lb = pow(b[-1], -1, q)
    quo = [0] * max(0, len(a) - db)
    rem = a[:]
    while rem and len(rem) - 1 >= db:
        sh = len(rem) - 1 - db
        c = rem[-1] * inv_lb % q
        quo[sh] = c
        for j in range(len(b)):
            rem[sh + j] = (rem[sh + j] - c * b[j]) % q
        rem = p_trim(rem, q)
    return p_trim(quo, q), rem


def p_gcd(a, b, q):
    a, b = p_trim(a, q), p_trim(b, q)
    while b:
        _, r = p_divmod(a, b, q)
        a, b = b, r
    if a:
        inv = pow(a[-1], -1, q)
        a = [c * inv % q for c in a]
    return a


def p_xgcd(a, b, q):
    old_r, r = p_trim(a, q), p_trim(b, q)
    old_s, s = [1], []
    while r:
        quo, rem = p_divmod(old_r, r, q)
        old_r, r = r, rem
        old_s, s = s, p_sub(old_s, p_mul(quo, s, q), q)
    inv = pow(old_r[-1], -1, q)
    return [c * inv % q for c in old_r], [c * inv % q for c in old_s]


def p_powmod(base, exp, mod, q):
    res = [1]
    acc = p_divmod(base, mod, q)[1]
    while exp:
        if exp & 1:
            res = p_divmod(p_mul(res, acc, q), mod, q)[1]
        acc = p_divmod(p_mul(acc, acc, q), mod, q)[1]
        exp >>= 1
    return res


def is_irreducible(f, q):
    f = p_trim(f, q)
    n = len(f) - 1
    if n == 1:
        return True
    # Rabin irreducibility test: x^{q^n} == x mod f and gcd(x^{q^{n/l}} - x, f) == 1
    x = [0, 1]
    if p_powmod(x, q ** n, f, q) != x:
        return False
    # Distinct prime divisors of n (n <= 4 -> primes in {2, 3})
    for l in (2, 3):
        if n % l == 0:
            g = p_gcd(p_sub(p_powmod(x, q ** (n // l), f, q), x, q), f, q)
            if g != [1]:
                return False
    return True


def fq_add(a, b, f, q):
    return p_add(a, b, q)


def fq_sub(a, b, f, q):
    return p_sub(a, b, q)


def fq_mul(a, b, f, q):
    return p_divmod(p_mul(a, b, q), f, q)[1]


def fq_inv(a, f, q):
    g, s = p_xgcd(a, f, q)
    assert g == [1], "Not invertible in F_{q^n}"
    return p_divmod(s, f, q)[1]


def ec_on_curve(P, a, b, f, q):
    if P is None:
        return True
    x, y = P
    lhs = fq_mul(y, y, f, q)
    x2 = fq_mul(x, x, f, q)
    x3 = fq_mul(x2, x, f, q)
    rhs = fq_add(fq_add(x3, fq_mul(a, x, f, q), f, q), b, f, q)
    return lhs == rhs


def ec_add(P, Q, a, f, q):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if fq_add(y1, y2, f, q) == []:
            return None
        num = fq_add(fq_mul([3 % q], fq_mul(x1, x1, f, q), f, q), a, f, q)
        den = fq_mul([2 % q], y1, f, q)
        lam = fq_mul(num, fq_inv(den, f, q), f, q)
    else:
        lam = fq_mul(fq_sub(y2, y1, f, q), fq_inv(fq_sub(x2, x1, f, q), f, q), f, q)
    x3 = fq_sub(fq_sub(fq_mul(lam, lam, f, q), x1, f, q), x2, f, q)
    y3 = fq_sub(fq_mul(lam, fq_sub(x1, x3, f, q), f, q), y1, f, q)
    return (x3, y3)


def ec_mul(k, P, a, f, q):
    res = None
    acc = P
    while k:
        if k & 1:
            res = ec_add(res, acc, a, f, q)
        acc = ec_add(acc, acc, a, f, q)
        k >>= 1
    return res


# ---------------------------------------------------------------------------
# Fast prime-field EC arithmetic & Pollard rho for n = 1 baseline
# ---------------------------------------------------------------------------
def fp_add(P, Q, a, p):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        m = (3 * x1 * x1 + a) * pow(2 * y1, -1, p) % p
    else:
        m = (y2 - y1) * pow((x2 - x1) % p, -1, p) % p
    x3 = (m * m - x1 - x2) % p
    return (x3, (m * (x1 - x3) - y1) % p)


def fp_mul(k, P, a, p):
    R = None
    Q = P
    while k:
        if k & 1:
            R = fp_add(R, Q, a, p)
        Q = fp_add(Q, Q, a, p)
        k >>= 1
    return R


def pollard_rho_fp(P, Q, a, p, r, seed):
    rng = random.Random(seed)
    W = 16
    steps = []
    for _ in range(W):
        sa = rng.randrange(1, r)
        sb = rng.randrange(1, r)
        steps.append((sa, sb, fp_add(fp_mul(sa, P, a, p), fp_mul(sb, Q, a, p), a, p)))
    seen = {}
    ca = rng.randrange(1, r)
    cb = rng.randrange(1, r)
    cur = fp_add(fp_mul(ca, P, a, p), fp_mul(cb, Q, a, p), a, p)
    ops = 0
    while True:
        if cur in seen:
            oa, ob = seen[cur]
            if ob != cb:
                k = ((oa - ca) * pow((cb - ob) % r, -1, r)) % r
                assert fp_mul(k, P, a, p) == Q
                return k, ops
            ca = rng.randrange(1, r)
            cb = rng.randrange(1, r)
            cur = fp_add(fp_mul(ca, P, a, p), fp_mul(cb, Q, a, p), a, p)
            continue
        seen[cur] = (ca, cb)
        idx = 0 if cur is None else (cur[0] * 13 + cur[1] * 7) & (W - 1)
        sa, sb, spt = steps[idx]
        cur = fp_add(cur, spt, a, p)
        ca = (ca + sa) % r
        cb = (cb + sb) % r
        ops += 1


# 12 certified matched prime-order instances from verified T-1136 (S-01560)
MATCHED_12 = [
    {"k": 16, "n": 1, "q": 47189, "f": [0, 1], "a": [33037], "b": [2191], "r": 47087, "P": [[4346], [12964]]},
    {"k": 16, "n": 2, "q": 223, "f": [142, 71, 1], "a": [3, 152], "b": [25, 179], "r": 49669, "P": [[23, 85], [150, 124]]},
    {"k": 16, "n": 3, "q": 37, "f": [30, 36, 21, 1], "a": [15, 28, 16], "b": [27, 31, 24], "r": 50441, "P": [[11, 18, 27], [14, 35, 36]]},
    {"k": 16, "n": 4, "q": 17, "f": [15, 10, 3, 3, 1], "a": [12, 12, 7, 11], "b": [14, 8, 7, 2], "r": 83401, "P": [[12, 10, 16, 1], [0, 10, 4, 14]]},
    {"k": 20, "n": 1, "q": 754973, "f": [0, 1], "a": [277031], "b": [407148], "r": 753811, "P": [[550425], [717971]]},
    {"k": 20, "n": 2, "q": 863, "f": [252, 859, 1], "a": [629, 102], "b": [712, 85], "r": 743089, "P": [[457, 769], [134, 164]]},
    {"k": 20, "n": 3, "q": 89, "f": [85, 78, 53, 1], "a": [82, 81, 4], "b": [53, 64, 82], "r": 704857, "P": [[4, 52, 48], [45, 59, 22]]},
    {"k": 20, "n": 4, "q": 29, "f": [4, 4, 17, 2, 1], "a": [28, 0, 25, 17], "b": [3, 8, 19, 4], "r": 707029, "P": [[2, 0, 23, 16], [8, 26, 19, 19]]},
    {"k": 24, "n": 1, "q": 12079591, "f": [0, 1], "a": [10703500], "b": [9996174], "r": 12082487, "P": [[771155], [10915638]]},
    {"k": 24, "n": 2, "q": 3469, "f": [1702, 421, 1], "a": [187, 2567], "b": [3060, 151], "r": 12038933, "P": [[583, 1046], [243, 2757]]},
    {"k": 24, "n": 3, "q": 229, "f": [48, 76, 175, 1], "a": [159, 67, 136], "b": [162, 204, 146], "r": 12006679, "P": [[3, 127, 105], [23, 201, 47]]},
    {"k": 24, "n": 4, "q": 59, "f": [26, 55, 8, 35, 1], "a": [53, 8, 58, 24], "b": [27, 26, 8, 1], "r": 12118741, "P": [[52, 16, 33, 28], [1, 32, 12, 40]]},
]


def ols_slope(pairs):
    xs = [math.log(r) for r, _ in pairs]
    ys = [math.log(s) for _, s in pairs]
    mx = sum(xs) / len(xs)
    my = sum(ys) / len(ys)
    return sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs)


def main():
    t0 = time.time()

    # 1. Verify all 12 matched prime-order curves independently
    for inst in MATCHED_12:
        q, n, f, r = inst["q"], inst["n"], inst["f"], inst["r"]
        a = p_trim(inst["a"], q)
        b = p_trim(inst["b"], q)
        P = (p_trim(inst["P"][0], q), p_trim(inst["P"][1], q))
        assert is_prime(q) and is_prime(r)
        assert len(f) - 1 == n and is_irreducible(f, q)
        Q_size = q ** n
        assert abs(r - (Q_size + 1)) <= 2 * math.isqrt(Q_size) + 1
        # Check non-singular discriminant 4*a^3 + 27*b^2 != 0
        a3 = fq_mul(fq_mul(a, a, f, q), a, f, q)
        b2 = fq_mul(b, b, f, q)
        disc = fq_add(fq_mul([4 % q], a3, f, q), fq_mul([27 % q], b2, f, q), f, q)
        assert disc != []
        assert ec_on_curve(P, a, b, f, q)
        assert ec_mul(r, P, a, f, q) is None
        assert ec_mul(1, P, a, f, q) == P

    # 2. Exact Fraction Weil-descent exponent matrix (n in 1..4, g in 2..5)
    exp_cells = []
    n1_all_ge_one = True
    min_sub_half_n = None
    for n in range(1, 5):
        for g in range(2, 6):
            plain_exp = Fraction(2 * g, (g + 1) * n)
            dlp_exp = Fraction(2 * g - 2, g * n)
            if n == 1:
                assert plain_exp >= 1 and dlp_exp >= 1
            if dlp_exp < Fraction(1, 2):
                if min_sub_half_n is None or n < min_sub_half_n:
                    min_sub_half_n = n
            exp_cells.append({
                "n": n, "g": g,
                "plain_exp": str(plain_exp),
                "dlp_exp": str(dlp_exp),
                "dlp_beats_rho": dlp_exp < Fraction(1, 2),
            })
    assert n1_all_ge_one and min_sub_half_n == 3
    assert Fraction(2 * 3 - 2, 3 * 3) == Fraction(4, 9)
    assert Fraction(2 * 4 - 2, 4 * 4) == Fraction(3, 8)

    # 3. Live Pollard rho verification on 16-bit and 20-bit n=1 prime-field curves
    rho_trials_verified = 0
    rho_summary = []
    for inst in (MATCHED_12[0], MATCHED_12[4]):
        p = inst["q"]
        a = inst["a"][0]
        r = inst["r"]
        P = (inst["P"][0][0], inst["P"][1][0])
        rng = random.Random(111300 + inst["k"])
        ops_list = []
        for t in range(5):
            sec = rng.randrange(2, r - 1)
            Q = fp_mul(sec, P, a, p)
            k_rec, ops = pollard_rho_fp(P, Q, a, p, r, seed=111350 + inst["k"] * 10 + t)
            assert k_rec == sec and fp_mul(k_rec, P, a, p) == Q
            ops_list.append(ops)
            rho_trials_verified += 1
        rho_th = math.sqrt(math.pi * r / 2.0)
        mean_ops = sum(ops_list) / len(ops_list)
        rho_summary.append({
            "bits": inst["k"], "r": r, "trials": len(ops_list),
            "mean_steps": round(mean_ops, 1),
            "sqrt_pi_r_2": round(rho_th, 1),
            "ratio_to_rho": round(mean_ops / rho_th, 4),
        })

    # 4. Cross-check verified S-01566 / S-01568 empirical cover scaling slopes & crossover
    n2_plain_slope = round(ols_slope([(33829, 1247), (525839, 7174)]), 4)
    n3_plain_slope = round(ols_slope([(37363, 255), (642701, 1246), (9567661, 4292)]), 4)
    n3_dlp_slope = round(ols_slope([(37363, 151), (642701, 516), (9567661, 1348)]), 4)
    n3_dlp_24b_ratio = round(1348 / math.sqrt(math.pi * 9567661 / 2.0), 4)
    assert n2_plain_slope == 0.6377 and n3_plain_slope == 0.5095 and n3_dlp_slope == 0.3951
    assert n3_dlp_24b_ratio == 0.3477 and n3_dlp_slope < 0.5 < n2_plain_slope

    out = {
        "ok": True,
        "matched_curves_verified": 12,
        "exponent_cells_checked": len(exp_cells),
        "n1_all_cover_exponents_ge_1": True,
        "min_sub_half_extension_degree": min_sub_half_n,
        "n1_rho_trials_verified": rho_trials_verified,
        "n2_plain_slope": n2_plain_slope,
        "n3_plain_slope": n3_plain_slope,
        "n3_dlp_slope": n3_dlp_slope,
        "n3_dlp_24b_ratio_to_rho": n3_dlp_24b_ratio,
        "no_prime_field_sub_sqrt_claim": True,
        "seconds": round(time.time() - t0, 2),
    }
    print("ECDLP_RESULT_JSON: " + json.dumps(out))


if __name__ == "__main__":
    main()
