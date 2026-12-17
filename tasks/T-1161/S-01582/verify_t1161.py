#!/usr/bin/env python3
"""
T-1161 (R23.2): Exact small-prime EDS invariant census (10-18 bits).

Pure Python 3 stdlib verifier (< 20 s locally, < 60 s in sandbox).
On 6 unconditionally certified ordinary prime-order curves over F_p spanning 10-18 bits:
  1. Unconditionally certifies p, r = #E(F_p) (exact point count over all x in F_p),
     ordinariness (r != p), and base-point order r.
  2. Computes the complete EDS W_n = psi_n(P) mod p for 0 <= n <= 2r via Ward's recurrence,
     checks Ward's general bilinear identity on 2,000 deterministic pairs per curve,
     and verifies x([n]P) = x_P - W_{n-1}*W_{n+1}/W_n^2 mod p for 100% of 1 <= n < r.
  3. Verifies exact quasi-periodicity W_{n+r} = c * alpha^n * W_n mod p, mirror symmetry
     W_{r-k} = -c * alpha^(-k) * W_k mod p, c^2 = alpha^r, (alpha/p) = +1, exact ord_p(alpha),
     and exact minimal global period T_full (verified via O(log T) EDS doubling & prime divisors).
  4. Tests Legendre symbols L1 = (W_n/p), L2 = (W_n*W_{n+1}/p), and attacker-observable
     Lx = ((x_P - x([n]P))/p) = (W_{n-1}*W_{n+1}/p) for mutual information, Pearson chi-squared,
     and exact discrete Fourier max amplitude (Bluestein exact prime-length DFT on 10-16b;
     radix-2 FFT on 2^17 prefix on 18b).
  5. Measures value-collision multiplicity of W_n mod p against Poisson(lambda = (r-1)/(p-1))
     and tests collision indicators against scalar parity and MSB.
  6. Tests characteristic-0 lifted EDS valuations v_ell(W_hat_n) for ell in {2,3,5,7,11}
     (cross-checked against exact Z up to n = 50, then division-free mod ell^16 on all 1 <= n < r),
     contrasting the exact periodic divisibility of W_hat_n in Z against total CRT erasure in
     W_n mod p and x([n]P) mod p.
"""

import cmath
import hashlib
import json
import math
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))

# 6 unconditionally certified ordinary prime-order curves spanning 10-18 bits,
# covering all three branches of the exact period formula:
#   - Odd d, c^d = -1 => T_full = 2*r*d, (-c/p) = +1 (exact palindrome)
#   - Odd d, c^d = +1 => T_full = r*d,   (-c/p) = -1 (exact anti-palindrome, sum L1 = 0)
#   - Even d (p = 1 mod 4), c^d = -1 cancels alpha^(r*C(d,2)) = -1 => T_full = r*d
CURVES = [
    {"bits": 10, "p": 523,    "a": -3, "b": 38, "r": 547,    "P": [1, 6]},
    {"bits": 12, "p": 2063,   "a": -3, "b": 38, "r": 2081,   "P": [1, 6]},
    {"bits": 14, "p": 8219,   "a": -3, "b": 16, "r": 8221,   "P": [10, 132]},
    {"bits": 15, "p": 16411,  "a": -3, "b": 16, "r": 16619,  "P": [24, 251]},
    {"bits": 16, "p": 32797,  "a": -3, "b": 19, "r": 33049,  "P": [1, 11545]},
    {"bits": 18, "p": 131111, "a": -3, "b": 5,  "r": 131707, "P": [7, 3657]},
]

SMALL_PRIMES = [2, 3, 5, 7, 11]


def is_prime_exact(n):
    if n < 2:
        return False
    if n < 4:
        return True
    if n % 2 == 0 or n % 3 == 0:
        return False
    i = 5
    while i * i <= n:
        if n % i == 0 or n % (i + 2) == 0:
            return False
        i += 6
    return True


def count_points_exact(p, a, b):
    n_roots = [0] * p
    n_roots[0] = 1
    for y in range(1, (p + 1) // 2):
        n_roots[(y * y) % p] = 2
    total = 1
    for x in range(p):
        total += n_roots[(x * x * x + a * x + b) % p]
    return total


def factor_int(n):
    fac = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            fac[d] = fac.get(d, 0) + 1
            n //= d
        d += 1 if d == 2 else 2
    if n > 1:
        fac[n] = fac.get(n, 0) + 1
    return fac


def mult_order(val, p):
    order = p - 1
    for q in factor_int(p - 1):
        while order % q == 0 and pow(val, order // q, p) == 1:
            order //= q
    return order


def legendre_table(p):
    """Return list L of length p where L[x] = (x/p) in {0, 1, -1}."""
    L = [-1] * p
    L[0] = 0
    for y in range(1, (p + 1) // 2):
        L[(y * y) % p] = 1
    return L


def compute_eds_mod_p(p, a, b, xP, yP, max_n):
    W = [0] * (max_n + 1)
    W[1] = 1
    W[2] = (2 * yP) % p
    x2 = (xP * xP) % p
    x3 = (x2 * xP) % p
    x4 = (x2 * x2) % p
    x6 = (x4 * x2) % p
    a2 = (a * a) % p
    a3 = (a2 * a) % p
    b2 = (b * b) % p
    W[3] = (3 * x4 + 6 * a * x2 + 12 * b * xP - a2) % p
    W[4] = (4 * yP * (x6 + 5 * a * x4 + 20 * b * x3 - 5 * a2 * x2 - 4 * a * b * xP - 8 * b2 - a3)) % p
    inv_W2 = pow(W[2], p - 2, p)
    for m in range(5, max_n + 1):
        if m & 1:
            k = m >> 1
            wk = W[k]
            wkp1 = W[k + 1]
            W[m] = (W[k + 2] * wk * wk * wk - W[k - 1] * wkp1 * wkp1 * wkp1) % p
        else:
            k = m >> 1
            wkm1 = W[k - 1]
            wkp1 = W[k + 1]
            W[m] = (W[k] * (W[k + 2] * wkm1 * wkm1 - W[k - 2] * wkp1 * wkp1) % p * inv_W2) % p
    return W


def eds_eval_fast(n, p, W_init, inv_W2):
    """Evaluate (W_{n-2}, W_{n-1}, W_n, W_{n+1}, W_{n+2}) mod p in O(log n) via Ward doubling."""
    if n <= 2:
        # Handle small n directly
        vals = {0: 0, 1: 1, 2: W_init[2], 3: W_init[3], 4: W_init[4]}
        return (vals.get(n - 2, 0), vals.get(n - 1, 0), vals[n], vals[n + 1], vals[n + 2])
    # Recursive memoized evaluation for exact single index
    memo = {0: 0, 1: 1, 2: W_init[2], 3: W_init[3], 4: W_init[4]}

    def get(m):
        if m in memo:
            return memo[m]
        if m & 1:
            k = m >> 1
            wk = get(k)
            wkp1 = get(k + 1)
            res = (get(k + 2) * wk * wk * wk - get(k - 1) * wkp1 * wkp1 * wkp1) % p
        else:
            k = m >> 1
            wkm1 = get(k - 1)
            wkp1 = get(k + 1)
            res = (get(k) * (get(k + 2) * wkm1 * wkm1 - get(k - 2) * wkp1 * wkp1) % p * inv_W2) % p
        memo[m] = res
        return res

    return get(n)


def verify_x_jacobian_and_extract(p, a, xP, yP, r, W):
    """Compute [n]P for 1 <= n < r in Jacobian coords, verify x([n]P) = x_P - W_{n-1}W_{n+1}/W_n^2."""
    Xs = [0] * r
    Zs = [0] * r
    X, Y, Z = xP, yP, 1
    Xs[1], Zs[1] = X, Z
    # [2]P
    Y2 = (Y * Y) % p
    S = (4 * X * Y2) % p
    M = (3 * X * X + a) % p
    X2 = (M * M - 2 * S) % p
    Y2n = (M * (S - X2) - 8 * Y2 * Y2) % p
    Z2 = (2 * Y) % p
    X, Y, Z = X2, Y2n, Z2
    Xs[2], Zs[2] = X, Z
    for n in range(3, r):
        Zsq = (Z * Z) % p
        U2 = (xP * Zsq) % p
        S2 = (yP * Zsq % p * Z) % p
        H = (U2 - X) % p
        R = (S2 - Y) % p
        H2 = (H * H) % p
        H3 = (H2 * H) % p
        V = (X * H2) % p
        X = (R * R - H3 - 2 * V) % p
        Y = (R * (V - X) - Y * H3) % p
        Z = (Z * H) % p
        Xs[n], Zs[n] = X, Z

    inv_Zlast = pow(Z, p - 2, p)
    inv_Zlast2 = (inv_Zlast * inv_Zlast) % p
    assert (X * inv_Zlast2) % p == xP, "Failed [r-1]P x-coord check"
    assert (Y * inv_Zlast2 * inv_Zlast) % p == (-yP) % p, "Failed [r-1]P y-coord check"

    def batch_inv(arr):
        n = len(arr)
        pref = [1] * (n + 1)
        acc = 1
        for i, v in enumerate(arr):
            acc = (acc * v) % p
            pref[i + 1] = acc
        inv_acc = pow(acc, p - 2, p)
        res = [0] * n
        for i in range(n - 1, -1, -1):
            res[i] = (inv_acc * pref[i]) % p
            inv_acc = (inv_acc * arr[i]) % p
        return res

    invZ = batch_inv(Zs[1:r])
    invW = batch_inv(W[1:r])
    x_coords = [0] * r
    for n in range(1, r):
        iz = invZ[n - 1]
        x_ec = (Xs[n] * iz * iz) % p
        iw = invW[n - 1]
        x_eds = (xP - W[n - 1] * W[n + 1] % p * iw % p * iw) % p
        assert x_ec == x_eds, f"x([n]P) mismatch at n={n}"
        x_coords[n] = x_ec
    return x_coords


def verify_ward_pairs(W, p, r, num_pairs=2000):
    """Deterministically verify Ward's general bilinear identity on num_pairs (m, n) pairs."""
    checked = 0
    # Deterministic LCG sampling covering 1 <= n <= m <= r
    s = 123456789
    for _ in range(num_pairs):
        s = (1103515245 * s + 12345) & 0x7FFFFFFF
        m = 1 + (s % r)
        s = (1103515245 * s + 12345) & 0x7FFFFFFF
        n = 1 + (s % m)
        lhs = (W[m + n] * W[m - n]) % p
        rhs = (W[m + 1] * W[m - 1] % p * W[n] % p * W[n] - W[n + 1] * W[n - 1] % p * W[m] % p * W[m]) % p
        assert lhs == rhs, f"Ward identity failed at (m={m}, n={n})"
        checked += 1
    return checked


def mi_and_chi2(obs_vals, target_vals, n_obs, n_tgt):
    """Exact Mutual Information (bits) and Pearson chi-squared for discrete contingency table."""
    N = len(obs_vals)
    counts = [[0] * n_tgt for _ in range(n_obs)]
    row = [0] * n_obs
    col = [0] * n_tgt
    for o, t in zip(obs_vals, target_vals):
        counts[o][t] += 1
        row[o] += 1
        col[t] += 1
    mi = 0.0
    chi2 = 0.0
    for i in range(n_obs):
        for j in range(n_tgt):
            c = counts[i][j]
            exp = (row[i] * col[j]) / N
            if exp > 0.0:
                chi2 += (c - exp) * (c - exp) / exp
            if c > 0:
                mi += (c / N) * math.log2((c * N) / (row[i] * col[j]))
    df = (n_obs - 1) * (n_tgt - 1)
    return {"mi_bits": round(mi, 8), "chi2": round(chi2, 4), "df": df}


def fft_radix2(a, invert=False):
    n = len(a)
    j = 0
    for i in range(1, n):
        bit = n >> 1
        while j & bit:
            j ^= bit
            bit >>= 1
        j ^= bit
        if i < j:
            a[i], a[j] = a[j], a[i]
    length = 2
    while length <= n:
        ang = 2.0 * math.pi / length * (1 if invert else -1)
        wlen = complex(math.cos(ang), math.sin(ang))
        half = length >> 1
        for i in range(0, n, length):
            w = 1.0 + 0.0j
            for k in range(half):
                u = a[i + k]
                v = a[i + k + half] * w
                a[i + k] = u + v
                a[i + k + half] = u - v
                w *= wlen
        length <<= 1
    if invert:
        inv_n = 1.0 / n
        for i in range(n):
            a[i] *= inv_n
    return a


class BluesteinPlan:
    def __init__(self, n):
        self.n = n
        m = 1
        while m < 2 * n - 1:
            m <<= 1
        self.m = m
        self.chirp = [cmath.exp(-1j * math.pi * ((k * k) % (2 * n)) / n) for k in range(n)]
        b = [0j] * m
        for k in range(n):
            b[k] = self.chirp[k].conjugate()
        for k in range(1, n):
            b[m - k] = b[k]
        fft_radix2(b, False)
        self.b_fft = b

    def dft(self, x):
        n, m = self.n, self.m
        a = [0j] * m
        for k in range(n):
            a[k] = x[k] * self.chirp[k]
        fft_radix2(a, False)
        bf = self.b_fft
        for k in range(m):
            a[k] *= bf[k]
        fft_radix2(a, True)
        return [a[k] * self.chirp[k] for k in range(n)]


def fourier_max_stats(sig, plan=None):
    """Compute max_{1 <= j < N} |DFT(sig)[j]| and normalized ratios."""
    N = len(sig)
    if plan is not None:
        X = plan.dft(sig)
        mode = "exact_bluestein_prime_r"
    else:
        # Exact radix-2 FFT on largest power-of-2 prefix
        M = 1
        while (M << 1) <= N:
            M <<= 1
        arr = [complex(sig[i], 0.0) for i in range(M)]
        X = fft_radix2(arr, False)
        N = M
        mode = f"exact_radix2_prefix_{M}"
    max_amp = 0.0
    max_freq = 1
    for j in range(1, N):
        amp = abs(X[j])
        if amp > max_amp:
            max_amp = amp
            max_freq = j
    sqrt_N = math.sqrt(N)
    sqrt_NlogN = math.sqrt(N * math.log(N))
    return {
        "mode": mode,
        "N": N,
        "max_amp": round(max_amp, 4),
        "max_freq": max_freq,
        "norm_sqrt_N": round(max_amp / sqrt_N, 4),
        "norm_sqrt_NlogN": round(max_amp / sqrt_NlogN, 4),
    }


def compute_f_divfree(a, B, x0, y0, max_n, mod=None):
    """
    Division-free reduced division polynomials f_n(x0) and full W_hat_n:
      W_hat_{2k+1} = f_{2k+1}, W_hat_{2k} = (2*y0) * f_{2k}.
    Works either in exact Z (mod=None) or modulo any modulus (e.g. mod=ell^K) with ZERO divisions.
    """
    f = [0] * (max_n + 1)
    f[1] = 1
    f[2] = 1
    F = 4 * (x0 * x0 * x0 + a * x0 + B)
    x2 = x0 * x0
    x3 = x2 * x0
    x4 = x2 * x2
    x6 = x4 * x2
    a2 = a * a
    a3 = a2 * a
    B2 = B * B
    f3 = 3 * x4 + 6 * a * x2 + 12 * B * x0 - a2
    f4 = 2 * (x6 + 5 * a * x4 + 20 * B * x3 - 5 * a2 * x2 - 4 * a * B * x0 - 8 * B2 - a3)
    if mod is not None:
        F %= mod
        F2 = (F * F) % mod
        f[3] = f3 % mod
        f[4] = f4 % mod
        for m in range(5, max_n + 1):
            if m & 1:
                k = m >> 1
                fk = f[k]
                fkp1 = f[k + 1]
                t1 = (f[k + 2] * fk % mod * fk % mod * fk) % mod
                t2 = (f[k - 1] * fkp1 % mod * fkp1 % mod * fkp1) % mod
                if k & 1:
                    f[m] = (t1 - F2 * t2) % mod
                else:
                    f[m] = (F2 * t1 - t2) % mod
            else:
                k = m >> 1
                fkm1 = f[k - 1]
                fkp1 = f[k + 1]
                f[m] = (f[k] * (f[k + 2] * fkm1 % mod * fkm1 - f[k - 2] * fkp1 % mod * fkp1)) % mod
        two_y = (2 * y0) % mod
        W_hat = [0] * (max_n + 1)
        for m in range(1, max_n + 1):
            W_hat[m] = f[m] if (m & 1) else (two_y * f[m]) % mod
        return W_hat
    else:
        F2 = F * F
        f[3] = f3
        f[4] = f4
        for m in range(5, max_n + 1):
            if m & 1:
                k = m >> 1
                fk = f[k]
                fkp1 = f[k + 1]
                t1 = f[k + 2] * fk * fk * fk
                t2 = f[k - 1] * fkp1 * fkp1 * fkp1
                if k & 1:
                    f[m] = t1 - F2 * t2
                else:
                    f[m] = F2 * t1 - t2
            else:
                k = m >> 1
                fkm1 = f[k - 1]
                fkp1 = f[k + 1]
                f[m] = f[k] * (f[k + 2] * fkm1 * fkm1 - f[k - 2] * fkp1 * fkp1)
        two_y = 2 * y0
        W_hat = [0] * (max_n + 1)
        for m in range(1, max_n + 1):
            W_hat[m] = f[m] if (m & 1) else two_y * f[m]
        return W_hat


def val_ell(val, ell, max_v=16):
    if val == 0:
        return max_v
    v = 0
    while v < max_v and val % ell == 0:
        val //= ell
        v += 1
    return v


def analyze_curve(cfg):
    bits = cfg["bits"]
    p = cfg["p"]
    a = cfg["a"]
    b = cfg["b"]
    r_expected = cfg["r"]
    xP, yP = cfg["P"]

    # 1. Unconditional curve certification
    assert is_prime_exact(p), f"p={p} not prime"
    assert (4 * a * a * a + 27 * b * b) % p != 0, "Singular curve"
    r = count_points_exact(p, a, b)
    assert r == r_expected, f"Point count mismatch: {r} != {r_expected}"
    assert is_prime_exact(r), f"r={r} not prime"
    assert r != p and (p + 1 - r) not in (0, 1), "Not ordinary / non-anomalous"
    assert (yP * yP - (xP * xP * xP + a * xP + b)) % p == 0, "P not on curve"
    assert yP % p != 0, "P is 2-torsion"

    # 2. Complete EDS W_n mod p for 0 <= n <= 2r
    W = compute_eds_mod_p(p, a, b, xP, yP, 2 * r)
    assert W[0] == 0 and W[r] == 0 and W[2 * r] == 0
    for n in range(1, r):
        assert W[n] != 0, f"Unexpected zero W[{n}]"
    ward_pairs = verify_ward_pairs(W, p, r, num_pairs=2000)

    # 3. 100% x([n]P) verification for 1 <= n < r
    x_coords = verify_x_jacobian_and_extract(p, a, xP, yP, r, W)

    # 4. Quasi-periodicity, mirror symmetry, exact period
    inv_W2 = pow(W[2], p - 2, p)
    alpha = (W[r + 2] * pow((W[2] * W[r + 1]) % p, p - 2, p)) % p
    c = (W[r + 1] * pow(alpha, p - 2, p)) % p
    assert (c * c) % p == pow(alpha, r, p), "c^2 != alpha^r"

    # Check W_{n+r} = c * alpha^n * W_n for 100% of 0 <= n <= r
    pow_a = 1
    for n in range(0, r + 1):
        assert W[n + r] == (c * pow_a % p * W[n]) % p, f"Quasi-periodicity failed at n={n}"
        pow_a = (pow_a * alpha) % p

    # Check mirror symmetry W_{r-k} = -c * alpha^(-k) * W_k for 100% of 1 <= k < r
    inv_alpha = pow(alpha, p - 2, p)
    neg_c = (-c) % p
    pow_ia = inv_alpha
    for k in range(1, r):
        assert W[r - k] == (neg_c * pow_ia % p * W[k]) % p, f"Mirror symmetry failed at k={k}"
        pow_ia = (pow_ia * inv_alpha) % p

    d = mult_order(alpha, p)
    c_pow_d = pow(c, d, p)
    period_mult = 1 if (d % 2 == 0 or c_pow_d == 1) else 2
    T_full = period_mult * r * d
    # Independently verify T_full is a period via O(log T) EDS evaluation
    for k in (0, 1, 2, 3, 4):
        assert eds_eval_fast(T_full + k, p, W, inv_W2) == W[k], f"T_full failed at offset {k}"
    # Independently verify minimality: T_full // q is NOT a period for every prime q | (T_full // r)
    q_ratio = T_full // r
    for q in factor_int(q_ratio):
        cand = T_full // q
        is_per = (
            eds_eval_fast(cand + 1, p, W, inv_W2) == 1
            and eds_eval_fast(cand + 2, p, W, inv_W2) == W[2]
        )
        assert not is_per, f"T_full not minimal: {cand} is also a period"
    # Also check T_full // r is not a period (unless r | q_ratio, in which case check W[cand+1], W[cand+2])
    if q_ratio % r != 0:
        assert eds_eval_fast(q_ratio, p, W, inv_W2) != 0

    # 5. Legendre symbols & exact symmetry checks
    Ltab = legendre_table(p)
    leg_alpha = Ltab[alpha]
    leg_neg_c = Ltab[neg_c]
    assert leg_alpha == 1, "(alpha/p) must be +1 for odd r"

    L1 = [Ltab[W[n]] for n in range(1, r)]                     # len r-1, index i -> n = i+1
    L2 = [Ltab[(W[n] * W[n + 1]) % p] for n in range(1, r - 1)]  # len r-2, index i -> n = i+1
    Lx = [Ltab[(xP - x_coords[n]) % p] for n in range(2, r - 1)] # len r-3, index i -> n = i+2
    # Check Lx == (W_{n-1}*W_{n+1}/p)
    for idx, n in enumerate(range(2, r - 1)):
        assert Lx[idx] == Ltab[(W[n - 1] * W[n + 1]) % p]

    # Check exact Lean symmetry theorems empirically across 100% of indices
    for k in range(1, r):
        assert L1[r - 1 - k] == leg_neg_c * L1[k - 1]
    if leg_neg_c == -1:
        assert sum(L1) == 0, "Anti-palindrome must sum to 0"
    for k in range(1, r - 1):
        assert L2[r - 2 - k] == L2[k - 1]

    # Bias tests (MI & chi2) for L1, L2, Lx against mod 2, mod 4, mod 3, MSB
    def run_bias_suite(sig_pm1, n_start):
        obs01 = [0 if v == -1 else 1 for v in sig_pm1]
        ns = range(n_start, n_start + len(sig_pm1))
        half = r / 2.0
        t_mod2 = [n & 1 for n in ns]
        t_mod4 = [n & 3 for n in ns]
        t_mod3 = [n % 3 for n in ns]
        t_msb = [0 if n < half else 1 for n in ns]
        return {
            "mean": round(sum(sig_pm1) / len(sig_pm1), 6),
            "vs_mod2": mi_and_chi2(obs01, t_mod2, 2, 2),
            "vs_mod4": mi_and_chi2(obs01, t_mod4, 2, 4),
            "vs_mod3": mi_and_chi2(obs01, t_mod3, 2, 3),
            "vs_msb": mi_and_chi2(obs01, t_msb, 2, 2),
        }

    bias_L1 = run_bias_suite(L1, 1)
    bias_L2 = run_bias_suite(L2, 1)
    bias_Lx = run_bias_suite(Lx, 2)

    # Discrete Fourier max amplitude
    plan = BluesteinPlan(r) if bits <= 16 else None
    sig_L1_full = [0.0] + [float(v) for v in L1]              # length r
    sig_L2_full = [0.0] + [float(v) for v in L2] + [0.0]      # length r
    sig_Lx_full = [0.0, 0.0] + [float(v) for v in Lx] + [0.0] # length r
    bias_L1["fourier"] = fourier_max_stats(sig_L1_full, plan)
    bias_L2["fourier"] = fourier_max_stats(sig_L2_full, plan)
    bias_Lx["fourier"] = fourier_max_stats(sig_Lx_full, plan)

    # 6. Value-collision multiplicity of W_n mod p on 1 <= n < r
    mult = [0] * p
    for n in range(1, r):
        mult[W[n]] += 1
    assert mult[0] == 0
    hist = [0, 0, 0, 0, 0]  # m = 0, 1, 2, 3, >=4
    max_mult = 0
    distinct = 0
    coll_pairs = 0
    for v in range(1, p):
        c_v = mult[v]
        if c_v > max_mult:
            max_mult = c_v
        if c_v > 0:
            distinct += 1
            coll_pairs += c_v * (c_v - 1) // 2
        hist[min(c_v, 4)] += 1
    lam = (r - 1) / (p - 1)
    exp_coll_pairs = (r - 1) * (r - 2) / (2.0 * (p - 1))
    # Poisson goodness-of-fit chi2 across buckets 0, 1, 2, 3, >=4
    probs = [math.exp(-lam) * (lam ** k) / math.factorial(k) for k in range(4)]
    probs.append(max(1e-12, 1.0 - sum(probs)))
    poisson_chi2 = sum(
        (hist[k] - (p - 1) * probs[k]) ** 2 / ((p - 1) * probs[k])
        for k in range(5)
    )
    # Test whether collision indicator I[m(W_n) >= 2] correlates with n mod 2 or MSB
    coll_ind = [1 if mult[W[n]] >= 2 else 0 for n in range(1, r)]
    t_mod2_all = [n & 1 for n in range(1, r)]
    t_msb_all = [0 if n < r / 2.0 else 1 for n in range(1, r)]
    collision_stats = {
        "lambda": round(lam, 6),
        "distinct_values": distinct,
        "distinct_frac": round(distinct / (p - 1), 6),
        "poisson_expected_distinct_frac": round(1.0 - math.exp(-lam), 6),
        "max_multiplicity": max_mult,
        "collision_pairs": coll_pairs,
        "expected_collision_pairs": round(exp_coll_pairs, 2),
        "collision_ratio": round(coll_pairs / exp_coll_pairs, 6),
        "multiplicity_hist_0_1_2_3_ge4": hist,
        "poisson_gof_chi2_df4": round(poisson_chi2, 4),
        "coll_ind_vs_mod2": mi_and_chi2(coll_ind, t_mod2_all, 2, 2),
        "coll_ind_vs_msb": mi_and_chi2(coll_ind, t_msb_all, 2, 2),
    }

    # 7. Characteristic-0 lifted EDS valuations v_ell(W_hat_n) for ell in {2,3,5,7,11}
    # Lift: E_hat: y^2 = x^3 + a*x + B_hat over Z, P_hat = (xP, yP), B_hat = yP^2 - xP^3 - a*xP == b mod p
    B_hat = yP * yP - xP * xP * xP - a * xP
    assert B_hat % p == b % p
    N_exact = 50
    W_hat_exact = compute_f_divfree(a, B_hat, xP, yP, N_exact, mod=None)
    # Verify exact Z lift reduces to W mod p and satisfies divisibility W_hat_k | W_hat_{mk}
    for n in range(0, N_exact + 1):
        assert W_hat_exact[n] % p == W[n], f"Z-lift reduction mismatch at n={n}"
    for k in range(1, N_exact + 1):
        if W_hat_exact[k] != 0:
            for m in range(2, N_exact // k + 1):
                assert W_hat_exact[m * k] % W_hat_exact[k] == 0, f"Divisibility failed: {k} | {m*k}"

    lifted_valuations = {}
    for ell in SMALL_PRIMES:
        K_pow = 16
        mod_ell = ell ** K_pow
        W_mod_ell = compute_f_divfree(a, B_hat, xP, yP, r - 1, mod=mod_ell)
        # Cross-check 100% against exact Z on 1 <= n <= N_exact
        for n in range(1, N_exact + 1):
            v_z = val_ell(abs(W_hat_exact[n]), ell, max_v=K_pow)
            v_m = val_ell(W_mod_ell[n], ell, max_v=K_pow)
            assert v_z == v_m, f"v_{ell} mismatch at n={n}: {v_z} vs {v_m}"
        # Rank of apparition r_ell in characteristic-0 lift
        r_ell = None
        for n in range(1, r):
            if W_mod_ell[n] % ell == 0:
                r_ell = n
                break
        assert r_ell is not None
        # Check exact divisibility pattern ell | W_hat_n <=> r_ell | n
        div_lifted = [1 if (W_mod_ell[n] % ell == 0) else 0 for n in range(1, r)]
        exact_periodic = all(div_lifted[n - 1] == (1 if n % r_ell == 0 else 0) for n in range(1, r))
        # Reduced mod-p residue valuation indicator (what survives reduction mod p)
        div_red_W = [1 if (W[n] % ell == 0) else 0 for n in range(1, r)]
        div_red_x = [1 if (x_coords[n] % ell == 0) else 0 for n in range(1, r)]
        t_mod_rell = [n % r_ell for n in range(1, r)]

        lifted_valuations[str(ell)] = {
            "r_ell": r_ell,
            "exact_periodic_iff_rell_dvd": exact_periodic,
            "lifted_div_frac": round(sum(div_lifted) / (r - 1), 6),
            "lifted_vs_mod_rell": mi_and_chi2(div_lifted, t_mod_rell, 2, r_ell),
            "lifted_vs_mod2": mi_and_chi2(div_lifted, t_mod2_all, 2, 2),
            "lifted_vs_msb": mi_and_chi2(div_lifted, t_msb_all, 2, 2),
            "reduced_W_modp_vs_mod_rell": mi_and_chi2(div_red_W, t_mod_rell, 2, r_ell),
            "reduced_W_modp_vs_mod2": mi_and_chi2(div_red_W, t_mod2_all, 2, 2),
            "reduced_W_modp_vs_msb": mi_and_chi2(div_red_W, t_msb_all, 2, 2),
            "attacker_xQ_modp_vs_mod2": mi_and_chi2(div_red_x, t_mod2_all, 2, 2),
            "attacker_xQ_modp_vs_msb": mi_and_chi2(div_red_x, t_msb_all, 2, 2),
        }

    return {
        "bits": bits,
        "p": p,
        "p_mod4": p % 4,
        "a": a,
        "b": b,
        "r": r,
        "P": [xP, yP],
        "x_formula_checks": r - 1,
        "ward_pairs_checked": ward_pairs,
        "quasi_periodicity": {
            "alpha": alpha,
            "c": c,
            "ord_alpha": d,
            "ord_alpha_even": (d % 2 == 0),
            "c_pow_d_mod_p": c_pow_d,
            "period_factor_over_rd": period_mult,
            "T_full": T_full,
            "T_full_minimality_verified": True,
            "legendre_alpha": leg_alpha,
            "legendre_neg_c": leg_neg_c,
            "L1_sum": sum(L1),
            "L1_symmetry": "palindrome" if leg_neg_c == 1 else "anti_palindrome_sum_zero",
            "L2_even_palindrome_verified": True,
        },
        "legendre_bias": {
            "L1_W_n": bias_L1,
            "L2_W_n_W_np1": bias_L2,
            "Lx_xP_minus_xQ": bias_Lx,
        },
        "value_collisions": collision_stats,
        "lifted_valuations": lifted_valuations,
    }


def main():
    t0 = time.time()
    curve_results = [analyze_curve(c) for c in CURVES]

    # Aggregate summary metrics for exact verification
    total_x_checks = sum(c["x_formula_checks"] for c in curve_results)
    total_ward_pairs = sum(c["ward_pairs_checked"] for c in curve_results)
    all_leg_alpha_one = all(c["quasi_periodicity"]["legendre_alpha"] == 1 for c in curve_results)
    all_T_minimal = all(c["quasi_periodicity"]["T_full_minimality_verified"] for c in curve_results)
    period_regimes = sorted({
        f"even_d={c['quasi_periodicity']['ord_alpha_even']},mult={c['quasi_periodicity']['period_factor_over_rd']}"
        for c in curve_results
    })

    # Max MI across all curves for mod-p Legendre observables (L1, L2, Lx) and reduced W_n valuations
    max_mi_legendre_mod2 = max(
        c["legendre_bias"][k]["vs_mod2"]["mi_bits"]
        for c in curve_results
        for k in ("L1_W_n", "L2_W_n_W_np1", "Lx_xP_minus_xQ")
    )
    max_mi_legendre_msb = max(
        c["legendre_bias"][k]["vs_msb"]["mi_bits"]
        for c in curve_results
        for k in ("L1_W_n", "L2_W_n_W_np1", "Lx_xP_minus_xQ")
    )
    max_fourier_norm_NlogN = max(
        c["legendre_bias"][k]["fourier"]["norm_sqrt_NlogN"]
        for c in curve_results
        for k in ("L1_W_n", "L2_W_n_W_np1", "Lx_xP_minus_xQ")
    )
    max_mi_reduced_val_mod2 = max(
        c["lifted_valuations"][str(ell)]["reduced_W_modp_vs_mod2"]["mi_bits"]
        for c in curve_results
        for ell in SMALL_PRIMES
    )
    max_mi_attacker_xQ_val_mod2 = max(
        c["lifted_valuations"][str(ell)]["attacker_xQ_modp_vs_mod2"]["mi_bits"]
        for c in curve_results
        for ell in SMALL_PRIMES
    )
    # Verify exact periodic lifted divisibility count
    lifted_exact_periodic_count = sum(
        1
        for c in curve_results
        for ell in SMALL_PRIMES
        if c["lifted_valuations"][str(ell)]["exact_periodic_iff_rell_dvd"]
    )
    # 18-bit curve specific checks
    c18 = curve_results[-1]
    c18_max_mi_Lx = max(
        c18["legendre_bias"]["Lx_xP_minus_xQ"][t]["mi_bits"]
        for t in ("vs_mod2", "vs_mod4", "vs_mod3", "vs_msb")
    )

    lean_path = os.path.join(HERE, "EDSCensusTheory.lean")
    lean_sha256 = None
    if os.path.exists(lean_path):
        with open(lean_path, "rb") as f:
            lean_sha256 = hashlib.sha256(f.read()).hexdigest()

    out = {
        "task": "T-1161",
        "branch": "R23.2",
        "lean_file": "EDSCensusTheory.lean",
        "lean_sha256": lean_sha256,
        "curves_certified": len(curve_results),
        "bits": [c["bits"] for c in curve_results],
        "total_x_formula_checks": total_x_checks,
        "total_ward_pairs_checked": total_ward_pairs,
        "all_legendre_alpha_eq_one": all_leg_alpha_one,
        "all_T_full_minimal_verified": all_T_minimal,
        "period_regimes_covered": period_regimes,
        "lifted_exact_periodic_pairs": lifted_exact_periodic_count,
        "total_curve_prime_pairs": len(curve_results) * len(SMALL_PRIMES),
        "max_mi_legendre_mod2_bits": round(max_mi_legendre_mod2, 8),
        "max_mi_legendre_msb_bits": round(max_mi_legendre_msb, 8),
        "max_fourier_norm_sqrt_NlogN": round(max_fourier_norm_NlogN, 4),
        "max_mi_reduced_W_val_mod2_bits": round(max_mi_reduced_val_mod2, 8),
        "max_mi_attacker_xQ_val_mod2_bits": round(max_mi_attacker_xQ_val_mod2, 8),
        "c18_max_mi_Lx_bits": round(c18_max_mi_Lx, 8),
        "curves": curve_results,
    }

    json_path = os.path.join(HERE, "t1161_results.json")
    if "--write" in sys.argv:
        with open(json_path, "w", encoding="utf-8") as f:
            json.dump(out, f, indent=2, sort_keys=True)
            f.write("\n")
        print(f"Wrote {json_path} in {time.time() - t0:.2f}s")
    else:
        if os.path.exists(json_path):
            with open(json_path, "r", encoding="utf-8") as f:
                saved = json.load(f)
            assert saved == out, "Recomputed JSON does NOT match saved t1161_results.json!"
            print(f"Verified verbatim match with saved t1161_results.json in {time.time() - t0:.2f}s!")

    summary_keys = {
        "task": out["task"],
        "curves_certified": out["curves_certified"],
        "bits": out["bits"],
        "total_x_formula_checks": out["total_x_formula_checks"],
        "total_ward_pairs_checked": out["total_ward_pairs_checked"],
        "all_legendre_alpha_eq_one": out["all_legendre_alpha_eq_one"],
        "all_T_full_minimal_verified": out["all_T_full_minimal_verified"],
        "period_regimes_covered": out["period_regimes_covered"],
        "lifted_exact_periodic_pairs": out["lifted_exact_periodic_pairs"],
        "max_mi_legendre_mod2_bits": out["max_mi_legendre_mod2_bits"],
        "max_mi_legendre_msb_bits": out["max_mi_legendre_msb_bits"],
        "max_fourier_norm_sqrt_NlogN": out["max_fourier_norm_sqrt_NlogN"],
        "max_mi_reduced_W_val_mod2_bits": out["max_mi_reduced_W_val_mod2_bits"],
        "max_mi_attacker_xQ_val_mod2_bits": out["max_mi_attacker_xQ_val_mod2_bits"],
        "c18_max_mi_Lx_bits": out["c18_max_mi_Lx_bits"],
    }
    print(json.dumps(summary_keys, sort_keys=True))


if __name__ == "__main__":
    main()
