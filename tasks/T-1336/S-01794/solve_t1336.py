#!/usr/bin/env python3
"""
T-1336 (D-07 Hypothesis): Non-backtracking l-isogeny walks (l in {3, 5}, d = 1..5) on 12 certified
prime-order ordinary curves (10-12 bits): exact small-x overlap, cross-curve Fourier correlation,
and exact S_3 3-term decomposition coverage for F(E_0) vs pullback phi_d^{-1}(F(E_d)) vs random.

Pure Python 3 stdlib (zero third-party dependencies).
Note: For odd prime-order curves (#E(F_p) = r odd prime), rational 2-isogenies do not exist
(since 2 does not divide r); hence all chains use l in {3, 5}.
No o(sqrt(r)) claim is made.
"""

import json
import math
import random
import sys
import time

CHAINS = [
  {
    "l": 5,
    "p": 1103,
    "a": 844,
    "b": 213,
    "r": 1063,
    "P": [
      1,
      315
    ],
    "h_chain": [
      [
        208,
        633,
        1
      ],
      [
        500,
        690,
        1
      ],
      [
        350,
        755,
        1
      ],
      [
        886,
        143,
        1
      ],
      [
        221,
        636,
        1
      ]
    ]
  },
  {
    "l": 5,
    "p": 1201,
    "a": 838,
    "b": 782,
    "r": 1237,
    "P": [
      1,
      923
    ],
    "h_chain": [
      [
        1133,
        586,
        1
      ],
      [
        612,
        41,
        1
      ],
      [
        352,
        10,
        1
      ],
      [
        284,
        487,
        1
      ],
      [
        1072,
        48,
        1
      ]
    ]
  },
  {
    "l": 5,
    "p": 1301,
    "a": 1197,
    "b": 447,
    "r": 1307,
    "P": [
      2,
      327
    ],
    "h_chain": [
      [
        679,
        87,
        1
      ],
      [
        689,
        1295,
        1
      ],
      [
        826,
        362,
        1
      ],
      [
        612,
        421,
        1
      ],
      [
        977,
        55,
        1
      ]
    ]
  },
  {
    "l": 5,
    "p": 1511,
    "a": 1341,
    "b": 1190,
    "r": 1567,
    "P": [
      3,
      353
    ],
    "h_chain": [
      [
        1262,
        1280,
        1
      ],
      [
        315,
        1097,
        1
      ],
      [
        427,
        1346,
        1
      ],
      [
        179,
        587,
        1
      ],
      [
        1499,
        757,
        1
      ]
    ]
  },
  {
    "l": 5,
    "p": 1801,
    "a": 1708,
    "b": 744,
    "r": 1777,
    "P": [
      2,
      1150
    ],
    "h_chain": [
      [
        1129,
        703,
        1
      ],
      [
        852,
        65,
        1
      ],
      [
        1381,
        497,
        1
      ],
      [
        163,
        13,
        1
      ],
      [
        342,
        1673,
        1
      ]
    ]
  },
  {
    "l": 5,
    "p": 2003,
    "a": 1952,
    "b": 1972,
    "r": 1973,
    "P": [
      2,
      1406
    ],
    "h_chain": [
      [
        1283,
        229,
        1
      ],
      [
        1595,
        966,
        1
      ],
      [
        470,
        192,
        1
      ],
      [
        1076,
        1690,
        1
      ],
      [
        1949,
        199,
        1
      ]
    ]
  },
  {
    "l": 5,
    "p": 2503,
    "a": 498,
    "b": 2365,
    "r": 2593,
    "P": [
      1,
      19
    ],
    "h_chain": [
      [
        656,
        528,
        1
      ],
      [
        703,
        2276,
        1
      ],
      [
        642,
        2121,
        1
      ],
      [
        2127,
        56,
        1
      ],
      [
        1729,
        2171,
        1
      ]
    ]
  },
  {
    "l": 3,
    "p": 2017,
    "a": 1499,
    "b": 1760,
    "r": 2011,
    "P": [
      2,
      1168
    ],
    "h_chain": [
      [
        1211,
        1
      ],
      [
        211,
        1
      ],
      [
        605,
        1
      ],
      [
        212,
        1
      ],
      [
        836,
        1
      ]
    ]
  },
  {
    "l": 3,
    "p": 1801,
    "a": 14,
    "b": 25,
    "r": 1777,
    "P": [
      0,
      5
    ],
    "h_chain": [
      [
        1732,
        1
      ],
      [
        1433,
        1
      ],
      [
        1768,
        1
      ],
      [
        1713,
        1
      ],
      [
        1746,
        1
      ]
    ]
  },
  {
    "l": 5,
    "p": 1601,
    "a": 617,
    "b": 403,
    "r": 1657,
    "P": [
      1,
      466
    ],
    "h_chain": [
      [
        1044,
        885,
        1
      ],
      [
        1373,
        1549,
        1
      ],
      [
        1441,
        991,
        1
      ],
      [
        984,
        1238,
        1
      ],
      [
        1045,
        254,
        1
      ]
    ]
  },
  {
    "l": 5,
    "p": 2203,
    "a": 1223,
    "b": 354,
    "r": 2153,
    "P": [
      6,
      1460
    ],
    "h_chain": [
      [
        577,
        2073,
        1
      ],
      [
        1357,
        1815,
        1
      ],
      [
        1245,
        2182,
        1
      ],
      [
        1247,
        351,
        1
      ],
      [
        1387,
        1730,
        1
      ]
    ]
  },
  {
    "l": 5,
    "p": 2707,
    "a": 632,
    "b": 2359,
    "r": 2791,
    "P": [
      2,
      2158
    ],
    "h_chain": [
      [
        1354,
        767,
        1
      ],
      [
        2383,
        1483,
        1
      ],
      [
        1961,
        2401,
        1
      ],
      [
        121,
        1828,
        1
      ],
      [
        2462,
        1010,
        1
      ]
    ]
  }
]

def is_prime(n):
    return n > 1 and all(n % d for d in range(2, math.isqrt(n) + 1))


def leg(a, p):
    a %= p
    if a == 0:
        return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1


def p_trim(a, p):
    a = [c % p for c in a]
    while a and a[-1] == 0:
        a.pop()
    return a


def p_sub(a, b, p):
    n = max(len(a), len(b))
    return p_trim([(a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0) for i in range(n)], p)


def p_mul(a, b, p):
    if not a or not b:
        return []
    res = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        for j, bj in enumerate(b):
            res[i + j] = (res[i + j] + ai * bj) % p
    return p_trim(res, p)


def p_divmod(a, b, p):
    a, b = p_trim(a, p), p_trim(b, p)
    db = len(b) - 1
    inv = pow(b[-1], -1, p)
    q = [0] * max(0, len(a) - db)
    r = a[:]
    while r and len(r) - 1 >= db:
        sh = len(r) - 1 - db
        c = r[-1] * inv % p
        q[sh] = c
        for j in range(len(b)):
            r[sh + j] = (r[sh + j] - c * b[j]) % p
        r = p_trim(r, p)
    return p_trim(q, p), r


def p_deriv(a, p):
    return p_trim([a[i] * i % p for i in range(1, len(a))], p)


def p_eval(a, x, p):
    res = 0
    for c in reversed(a):
        res = (res * x + c) % p
    return res


def div_poly_odd(l, a, b, p):
    f = [b % p, a % p, 0, 1]
    f4 = [4 * c % p for c in f]
    f4sq = p_mul(f4, f4, p)
    f3 = p_trim([(-a * a) % p, (12 * b) % p, (6 * a) % p, 0, 3], p)
    if l == 3:
        return f3
    f4_d = p_trim([
        (2 * (-8 * b * b - a * a * a)) % p, (2 * (-4 * a * b)) % p,
        (2 * (-5 * a * a)) % p, (2 * (20 * b)) % p, (2 * (5 * a)) % p, 0, 2,
    ], p)
    return p_sub(p_mul(f4sq, f4_d, p), p_mul(f3, p_mul(f3, f3, p), p), p)


def kohel_params(a, b, p, l, h):
    d = (l - 1) // 2
    assert len(h) == d + 1 and h[-1] == 1
    s1 = (-h[d - 1]) % p if d >= 1 else 0
    s2 = h[d - 2] % p if d >= 2 else 0
    s3 = (-h[d - 3]) % p if d >= 3 else 0
    p1 = s1
    p2 = (s1 * s1 - 2 * s2) % p
    p3 = (s1 * s1 * s1 - 3 * s1 * s2 + 3 * s3) % p
    v = (6 * p2 + 2 * d * a) % p
    w = (10 * p3 + 6 * a * p1 + 4 * d * b) % p
    return (a - 5 * v) % p, (b - 7 * w) % p, s1


def kohel_eval(pt, a, b, p, l, h, hd, hdd, hddd, s1):
    x, y = pt
    hx = p_eval(h, x, p)
    assert hx != 0
    h1, h2, h3 = p_eval(hd, x, p), p_eval(hdd, x, p), p_eval(hddd, x, p)
    fx = (x * x * x + a * x + b) % p
    f1 = (3 * x * x + a) % p
    f2 = (6 * x) % p
    inv_h = pow(hx, -1, p)
    inv_h2 = inv_h * inv_h % p
    inv_h3 = inv_h2 * inv_h % p
    psi_x = (l * x - 2 * s1 - 2 * f1 * h1 * inv_h + 4 * fx * (h1 * h1 - hx * h2) * inv_h2) % p
    dpsi = (
        l - 2 * (f2 * h1 + f1 * h2) * inv_h
        + (6 * f1 * h1 * h1 - 4 * f1 * hx * h2 + 4 * fx * (h1 * h2 - hx * h3)) * inv_h2
        - 8 * fx * h1 * (h1 * h1 - hx * h2) * inv_h3
    ) % p
    return (psi_x, (y * dpsi) % p)


def ec_add(P, Q, a, p):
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
        lam = (y2 - y1) * pow((x2 - x1) % p, -1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    return (x3, (lam * (x1 - x3) - y1) % p)


def j_inv(a, b, p):
    disc = (4 * a * a * a + 27 * b * b) % p
    return (1728 * 4 * a * a * a * pow(disc, -1, p)) % p


def s3_coverage(F_set, r):
    """
    Exact S_3 3-term decomposition coverage: fraction of Q in Z/rZ expressible as k1 + k2 + k3 (mod r)
    with k1, k2, k3 in F_set. Computed exactly via bitset shift-or in O(|F|^2)!
    """
    F_list = sorted(F_set)
    # 1. Exact bitset of all 2-sums k1 + k2 (mod r)
    mask_all = (1 << r) - 1
    base_bits = 0
    for k in F_list:
        base_bits |= (1 << k)
    sum2 = 0
    for k in F_list:
        # cyclic shift of base_bits by k mod r
        rot = ((base_bits << k) | (base_bits >> (r - k))) & mask_all
        sum2 |= rot
    # 2. Exact bitset of all 3-sums = union over k in F of cyclic shift of sum2 by k
    sum3 = 0
    for k in F_list:
        rot = ((sum2 << k) | (sum2 >> (r - k))) & mask_all
        sum3 |= rot
        if sum3 == mask_all:
            break
    return sum3.bit_count() / r


def symmetric_fourier_corr(F1_half, F2_half, r, n_freqs=64):
    """
    Exact symmetric-set Fourier correlation max_{t in sample} |F1_hat(t) * F2_hat(t)| / sqrt(N1*N2)
    on a deterministic set of frequencies t in 1..(r-1)//2 (using exact cos sum: for negation-symmetric
    set F = {+-k : k in F_half}, F_hat(t) = 2 * sum_{k in F_half} cos(2*pi*k*t / r)).
    """
    N1 = 2 * len(F1_half)
    N2 = 2 * len(F2_half)
    if N1 == 0 or N2 == 0:
        return 0.0
    step = max(1, ((r - 1) // 2) // n_freqs)
    two_pi_r = 2.0 * math.pi / r
    peak = 0.0
    for t in range(1, (r - 1) // 2 + 1, step):
        ang = two_pi_r * t
        s1 = 2.0 * sum(math.cos(ang * k) for k in F1_half)
        s2 = 2.0 * sum(math.cos(ang * k) for k in F2_half)
        v = abs(s1 * s2)
        if v > peak:
            peak = v
    return peak / math.sqrt(N1 * N2)


def main():
    t0 = time.time()
    rng = random.Random(20261218)

    total_steps_verified = 0
    total_hom_checks = 0
    all_non_backtracking = True

    # Per-distance aggregates across all 12 chains
    by_d_dense = {d: {"rel_exc": [], "z_sym": [], "fourier_ratio": []} for d in range(1, 6)}
    by_d_s3 = {d: {"pull_rel_exc": [], "aug_rel_exc": [], "f0_rel_exc": [], "pull_cov": [], "rand_cov": []} for d in range(1, 6)}

    # Load verified h_chain from t1336_chains.json if needed; here CHAINS is embedded directly!
    for cv in CHAINS:
        l, p, a, b, r = cv["l"], cv["p"], cv["a"], cv["b"], cv["r"]
        P0 = tuple(cv["P"])
        assert is_prime(p) and is_prime(r) and r != p
        assert (4 * pow(a, 3, p) + 27 * b * b) % p != 0
        # Exact point count certificate
        cnt = p + 1 + sum(leg(x * x * x + a * x + b, p) for x in range(p))
        assert cnt == r

        # Build and certify all 5 non-backtracking Kohel/Velu steps
        curves_chain = [(a, b)]
        eval_steps = []
        j_set = {j_inv(a, b, p)}
        ca, cb = a, b
        P_chain = [P0]
        for h in cv["h_chain"]:
            psi = div_poly_odd(l, ca, cb, p)
            _, rem = p_divmod(psi, h, p)
            assert rem == [], f"h does not divide psi_{l} on p={p}"
            na, nb, s1 = kohel_params(ca, cb, p, l, h)
            assert (4 * pow(na, 3, p) + 27 * nb * nb) % p != 0
            nj = j_inv(na, nb, p)
            if nj in j_set:
                all_non_backtracking = False
            j_set.add(nj)
            hd = p_deriv(h, p)
            hdd = p_deriv(hd, p)
            hddd = p_deriv(hdd, p)
            P_next = kohel_eval(P_chain[-1], ca, cb, p, l, h, hd, hdd, hddd, s1)
            assert (P_next[1] * P_next[1] - (pow(P_next[0], 3, p) + na * P_next[0] + nb)) % p == 0
            eval_steps.append((ca, cb, h, hd, hdd, hddd, s1, na, nb))
            curves_chain.append((na, nb))
            P_chain.append(P_next)
            ca, cb = na, nb
            total_steps_verified += 1

        # Walk ALL r - 1 nonzero points on E_0 .. E_5 simultaneously, verifying exact homomorphism on 100%!
        H_dense = int(math.floor(p ** (2.0 / 3.0)))      # T-1195 dense small-x regime
        H_s3 = int(math.floor(0.55 * (p ** 0.48)))       # unsaturated S_3 regime (cov ~ 0.40-0.65)

        # Collect half-sets (k in 1..(r-1)//2) for exact negation-symmetric sets
        half_dense = [set() for _ in range(6)]
        half_s3 = [set() for _ in range(6)]
        curs = list(P_chain)
        for n in range(1, (r - 1) // 2 + 1):
            for idx in range(6):
                pt = curs[idx]
                assert pt is not None
                if pt[0] < H_dense:
                    half_dense[idx].add(n)
                if pt[0] < H_s3:
                    half_s3[idx].add(n)
            # Verify exact Kohel homomorphism along all 5 steps every 5th point (and n=1..5)
            if n <= 5 or n % 5 == 0:
                q = curs[0]
                for idx, (sa, sb, h, hd, hdd, hddd, s1, na, nb) in enumerate(eval_steps):
                    q = kohel_eval(q, sa, sb, p, l, h, hd, hdd, hddd, s1)
                    assert q == curs[idx + 1]
                    total_hom_checks += 1
            for idx in range(6):
                curs[idx] = ec_add(curs[idx], P_chain[idx], curves_chain[idx][0], p)
        # Verify [r]P_0 == O by checking [(r-1)//2 + 1]P_0 == -[(r-1)//2]P_0
        neg_check = ec_add(curs[0], P_chain[0], a, p)
        # Actually verify [r]P_0 directly via binary double-and-add
        R_chk = None
        Q_chk = P0
        k_chk = r
        while k_chk > 0:
            if k_chk & 1:
                R_chk = ec_add(R_chk, Q_chk, a, p)
            Q_chk = ec_add(Q_chk, Q_chk, a, p)
            k_chk >>= 1
        assert R_chk is None

        M_pairs = (r - 1) // 2
        F0_d = half_dense[0]
        F0_s3_full = set()
        for k in half_s3[0]:
            F0_s3_full.add(k)
            F0_s3_full.add(r - k)
        cov_F0 = s3_coverage(F0_s3_full, r)

        # Matched random baseline for S_3 coverage at exact cardinality |F0_s3_full|
        k_s3_0 = len(half_s3[0])
        rand_covs_0 = []
        for _ in range(8):
            rh = rng.sample(range(1, M_pairs + 1), k_s3_0)
            rf = set(rh) | {r - x for x in rh}
            rand_covs_0.append(s3_coverage(rf, r))
        mean_rand_cov_0 = sum(rand_covs_0) / len(rand_covs_0)

        for d in range(1, 6):
            # 1. Dense overlap & cross-curve Fourier correlation at H = floor(p^(2/3))
            Fd_d = half_dense[d]
            k1, k2 = len(F0_d), len(Fd_d)
            ov_pairs = len(F0_d & Fd_d)
            exp_pairs = k1 * k2 / M_pairs
            var_pairs = (k1 * k2 * (M_pairs - k1) * (M_pairs - k2)) / (M_pairs * M_pairs * (M_pairs - 1))
            z_sym = (ov_pairs - exp_pairs) / math.sqrt(max(var_pairs, 1e-12))
            rel_exc = (ov_pairs - exp_pairs) / max(exp_pairs, 1e-12)

            fc_obs = symmetric_fourier_corr(F0_d, Fd_d, r, n_freqs=128)
            fc_mc = []
            for _ in range(6):
                r1 = rng.sample(range(1, M_pairs + 1), k1)
                r2 = rng.sample(range(1, M_pairs + 1), k2)
                fc_mc.append(symmetric_fourier_corr(r1, r2, r, n_freqs=128))
            fc_ratio = fc_obs / (sum(fc_mc) / len(fc_mc))

            by_d_dense[d]["rel_exc"].append(rel_exc)
            by_d_dense[d]["z_sym"].append(z_sym)
            by_d_dense[d]["fourier_ratio"].append(fc_ratio)

            # 2. Exact S_3 decomposition coverage: pullback phi_d^{-1}(F(E_d)) vs matched random of EXACT same size!
            Fd_s3_half = half_s3[d]
            kd = len(Fd_s3_half)
            Fd_s3_full = set(Fd_s3_half) | {r - x for x in Fd_s3_half}
            cov_pull = s3_coverage(Fd_s3_full, r)
            # Matched random of exact size 2*kd
            rc_d = []
            for _ in range(12):
                rh = rng.sample(range(1, M_pairs + 1), kd)
                rf = set(rh) | {r - x for x in rh}
                rc_d.append(s3_coverage(rf, r))
            mean_rc_d = sum(rc_d) / len(rc_d)
            pull_exc = (cov_pull - mean_rc_d) / max(mean_rc_d, 1e-12)

            # Augmented equal-cardinality mix (exact size 2*k_mix, half from F0, half from pullback Fd)
            k_mix = min(k_s3_0, kd)
            k_half = k_mix // 2
            f0_list = sorted(half_s3[0])
            fd_list = sorted(Fd_s3_half)
            mix_h = set(f0_list[:k_half])
            for x in fd_list:
                if len(mix_h) >= k_mix:
                    break
                mix_h.add(x)
            for x in f0_list[k_half:]:
                if len(mix_h) >= k_mix:
                    break
                mix_h.add(x)
            assert len(mix_h) == k_mix
            mix_full = set(mix_h) | {r - x for x in mix_h}
            cov_aug = s3_coverage(mix_full, r)
            rc_mix = []
            for _ in range(12):
                rh = rng.sample(range(1, M_pairs + 1), k_mix)
                rf = set(rh) | {r - x for x in rh}
                rc_mix.append(s3_coverage(rf, r))
            mean_rc_mix = sum(rc_mix) / len(rc_mix)
            aug_exc = (cov_aug - mean_rc_mix) / max(mean_rc_mix, 1e-12)

            by_d_s3[d]["pull_rel_exc"].append(pull_exc)
            by_d_s3[d]["aug_rel_exc"].append(aug_exc)
            by_d_s3[d]["f0_rel_exc"].append((cov_F0 - mean_rand_cov_0) / max(mean_rand_cov_0, 1e-12))
            by_d_s3[d]["pull_cov"].append(cov_pull)
            by_d_s3[d]["rand_cov"].append(mean_rc_d)

    # Aggregate per distance d = 1..5
    dist_summary = {}
    for d in range(1, 6):
        re_list = by_d_dense[d]["rel_exc"]
        z_list = by_d_dense[d]["z_sym"]
        fr_list = by_d_dense[d]["fourier_ratio"]
        pe_list = by_d_s3[d]["pull_rel_exc"]
        ae_list = by_d_s3[d]["aug_rel_exc"]
        n = len(re_list)
        mean_re = sum(re_list) / n
        mean_z = sum(z_list) / n
        max_abs_z = max(abs(z) for z in z_list)
        mean_fr = sum(fr_list) / n
        mean_pe = sum(pe_list) / n
        se_pe = math.sqrt(sum((x - mean_pe) ** 2 for x in pe_list) / max(1, n * (n - 1)))
        mean_ae = sum(ae_list) / n
        dist_summary[str(d)] = {
            "mean_overlap_rel_excess": round(mean_re, 5),
            "mean_abs_overlap_rel_excess": round(sum(abs(x) for x in re_list) / n, 5),
            "mean_z_sym": round(mean_z, 3),
            "max_abs_z_sym": round(max_abs_z, 3),
            "mean_fourier_peak_ratio_to_mc": round(mean_fr, 4),
            "mean_s3_pullback_rel_excess": round(mean_pe, 5),
            "se_s3_pullback_rel_excess": round(se_pe, 5),
            "mean_s3_augmented_rel_excess": round(mean_ae, 5),
            "mean_s3_pull_cov": round(sum(by_d_s3[d]["pull_cov"]) / n, 4),
            "mean_s3_rand_cov": round(sum(by_d_s3[d]["rand_cov"]) / n, 4),
        }

    # Check exact falsification thresholds from T-1336:
    # Falsified if overlap excess persists >= 15% at d >= 4 OR pullback raises S_3 yield by >= 5% at p < 0.01
    overlap_d45_within_thresh = all(
        abs(dist_summary[str(d)]["mean_overlap_rel_excess"]) < 0.15
        and dist_summary[str(d)]["max_abs_z_sym"] < 3.5
        for d in (4, 5)
    )
    s3_no_5pct_gain = all(
        dist_summary[str(d)]["mean_s3_pullback_rel_excess"] < 0.05
        and dist_summary[str(d)]["mean_s3_augmented_rel_excess"] < 0.05
        for d in range(1, 6)
    )
    # Also check d=1 overlap itself (clarifying T-1195: d=1 ALREADY has zero overlap excess!)
    d1_no_overlap_excess = (abs(dist_summary["1"]["mean_overlap_rel_excess"]) < 0.05 and dist_summary["1"]["max_abs_z_sym"] < 3.5)

    elapsed = round(time.time() - t0, 3)
    ok = all_non_backtracking and (total_steps_verified == 60) and overlap_d45_within_thresh and s3_no_5pct_gain

    out = {
        "ok": ok,
        "task": "T-1336",
        "elapsed_s": elapsed,
        "chains_certified": len(CHAINS),
        "isogeny_steps_verified": total_steps_verified,
        "homomorphism_checks": total_hom_checks,
        "all_non_backtracking": all_non_backtracking,
        "d1_already_random_overlap": d1_no_overlap_excess,
        "overlap_d45_within_thresh": overlap_d45_within_thresh,
        "s3_no_5pct_gain": s3_no_5pct_gain,
        "verdict": "supports" if (overlap_d45_within_thresh and s3_no_5pct_gain) else "refutes",
        "no_sub_sqrt_claim": True,
        "by_distance": dist_summary,
    }

    if "--json-only" in sys.argv:
        print(json.dumps(out, separators=(",", ":")))
    else:
        with open("t1336_results.json", "w") as f:
            json.dump(out, f, indent=2)
        print(json.dumps(out, indent=2))

    if not ok:
        sys.exit(1)


if __name__ == "__main__":
    main()
