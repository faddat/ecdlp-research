#!/usr/bin/env python3
"""
T-1391 (D-02 Hypothesis): Cubic-residue character sequences chi_3(x([n]P)) on j=0 curves.
Tests exact complex DFT peaks (Bluestein Chirp-Z FFT + Parseval check) and exact
Berlekamp-Massey linear complexity over F_3 (bit-packed + recurrence verification)
across 14 certified prime-order j=0 curves (10-14 bits; 7 p=1 mod 9, 7 p=4,7 mod 9)
against matched random G_6-invariant / omega-equivariant controls.
Pure Python stdlib, deterministic, fast (< 25 s).
"""
import cmath
import json
import math
import time

CURVES = [
    {"bits": 10, "p": 541,  "b": 2,  "r": 571,  "P": (1, 484)},
    {"bits": 10, "p": 571,  "b": 2,  "r": 541,  "P": (3, 464)},
    {"bits": 11, "p": 1063, "b": 3,  "r": 1129, "P": (1, 2)},
    {"bits": 11, "p": 1033, "b": 5,  "r": 1087, "P": (1, 218)},
    {"bits": 11, "p": 1279, "b": 3,  "r": 1237, "P": (1, 2)},
    {"bits": 11, "p": 1039, "b": 6,  "r": 1033, "P": (1, 79)},
    {"bits": 12, "p": 2053, "b": 2,  "r": 2137, "P": (1, 111)},
    {"bits": 12, "p": 2293, "b": 6,  "r": 2389, "P": (1, 931)},
    {"bits": 12, "p": 2089, "b": 7,  "r": 2143, "P": (1, 777)},
    {"bits": 12, "p": 2137, "b": 10, "r": 2053, "P": (1, 1964)},
    {"bits": 13, "p": 4159, "b": 3,  "r": 4243, "P": (1, 2)},
    {"bits": 13, "p": 4129, "b": 29, "r": 4153, "P": (1, 613)},
    {"bits": 14, "p": 8209, "b": 7,  "r": 8293, "P": (1, 5503)},
    {"bits": 14, "p": 8293, "b": 2,  "r": 8209, "P": (1, 4865)},
]

OMEGA = cmath.exp(2j * math.pi / 3.0)
OMEGA_POW = (1.0 + 0.0j, OMEGA, OMEGA.conjugate())

class SplitMix64:
    def __init__(self, seed: int):
        self.state = seed & 0xFFFFFFFFFFFFFFFF

    def next_u64(self) -> int:
        self.state = (self.state + 0x9E3779B97F4A7C15) & 0xFFFFFFFFFFFFFFFF
        z = self.state
        z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & 0xFFFFFFFFFFFFFFFF
        z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & 0xFFFFFFFFFFFFFFFF
        return z ^ (z >> 31)

    def randbelow(self, n: int) -> int:
        lim = (1 << 64) - ((1 << 64) % n)
        while True:
            v = self.next_u64()
            if v < lim:
                return v % n

def is_prime(n: int) -> bool:
    if n < 2:
        return False
    for q in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n == q:
            return True
        if n % q == 0:
            return False
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if a >= n:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True

def ec_add(P, Q, p):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        lam = (3 * x1 * x1) * pow((2 * y1) % p, -1, p) % p
    else:
        lam = (y2 - y1) * pow((x2 - x1) % p, -1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)

def ec_mul(k, P, p):
    R = None
    Q = P
    while k > 0:
        if k & 1:
            R = ec_add(R, Q, p)
        Q = ec_add(Q, Q, p)
        k >>= 1
    return R

def find_cube_root_unity(mod: int) -> int:
    assert mod % 3 == 1
    g = 2
    while True:
        w = pow(g, (mod - 1) // 3, mod)
        if w != 1:
            assert pow(w, 3, mod) == 1
            return w
        g += 1

# ---------- Exact Radix-2 Cooley-Tukey FFT & Bluestein Chirp-Z Prime DFT ----------
def fft_radix2(a, invert=False):
    n = len(a)
    a = list(a)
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
    sign = 1.0 if invert else -1.0
    while length <= n:
        ang = sign * 2.0 * math.pi / length
        wlen = complex(math.cos(ang), math.sin(ang))
        half = length >> 1
        for i in range(0, n, length):
            w = 1.0 + 0.0j
            for k in range(i, i + half):
                u = a[k]
                v = a[k + half] * w
                a[k] = u + v
                a[k + half] = u - v
                w *= wlen
        length <<= 1
    if invert:
        inv_n = 1.0 / n
        return [x * inv_n for x in a]
    return a

class BluesteinDFT:
    """Exact prime-length-r DFT: X[xi] = sum_{n=0}^{r-1} x[n] * exp(2*pi*i*xi*n/r)."""
    def __init__(self, r: int):
        self.r = r
        m = 1
        while m < 2 * r - 1:
            m <<= 1
        self.m = m
        # chirp[k] = exp(+i*pi*k^2 / r)
        # Note: exp(2*pi*i*xi*n/r) = chirp[xi] * chirp[n] * conj(chirp[xi - n])
        self.chirp = [cmath.exp(1j * math.pi * ((k * k) % (2 * r)) / r) for k in range(r)]
        b = [0j] * m
        b[0] = 1.0 + 0.0j
        for k in range(1, r):
            v = self.chirp[k].conjugate()
            b[k] = v
            b[m - k] = v
        self.B = fft_radix2(b, invert=False)

    def dft(self, x):
        r, m = self.r, self.m
        a = [0j] * m
        ch = self.chirp
        for n in range(r):
            a[n] = x[n] * ch[n]
        A = fft_radix2(a, invert=False)
        C = [A[k] * self.B[k] for k in range(m)]
        c = fft_radix2(C, invert=True)
        return [c[k] * ch[k] for k in range(r)]

# ---------- Exact Bit-Packed F_3 Berlekamp-Massey ----------
def f3_sub_shift(c0, c1, b0, b1, m, coeff):
    """Return (c0, c1) - coeff * (b0 << m, b1 << m) over F_3 where coeff in {1, 2}."""
    s0 = b0 << m
    s1 = b1 << m
    if coeff == 1:
        # subtracting (s0, s1) == adding (s1, s0)
        a0, a1 = s1, s0
    else:
        # subtracting 2*(s0, s1) == adding (s0, s1)
        a0, a1 = s0, s1
    # Exact F_3 tritwise addition: (c0,c1) + (a0,a1)
    # 0=(0,0), 1=(1,0), 2=(0,1)
    # res=1 when: (0+1) or (1+0) or (2+2)
    # res=2 when: (0+2) or (2+0) or (1+1)
    cz = ~(c0 | c1)
    az = ~(a0 | a1)
    r0 = (cz & a0) | (c0 & az) | (c1 & a1)
    r1 = (cz & a1) | (c1 & az) | (c0 & a0)
    return r0, r1

def bm_f3_bitpacked(seq):
    """
    Exact Berlekamp-Massey over F_3 using Python int bit-packing.
    Returns (L, C_coeffs) where C_coeffs[0]=1 and sum_{j=0}^L C[j]*seq[n-j] = 0 (mod 3).
    """
    N = len(seq)
    c0, c1 = 1, 0  # C(D) = 1
    b0, b1 = 1, 0  # B(D) = 1
    L = 0
    m = 1
    b_val = 1  # previous discrepancy in {1, 2}
    # Maintain reversed prefix s_rev where bit j holds seq[n - j]
    s0 = 0
    s1 = 0
    for n in range(N):
        v = seq[n]
        s0 = (s0 << 1) | (1 if v == 1 else 0)
        s1 = (s1 << 1) | (1 if v == 2 else 0)
        # Discrepancy d = sum_{j=0}^L C[j] * seq[n - j] mod 3
        pos = (c0 & s0) | (c1 & s1)
        neg = (c0 & s1) | (c1 & s0)
        d = (pos.bit_count() - neg.bit_count()) % 3
        if d == 0:
            m += 1
        else:
            t0, t1 = c0, c1
            # coeff = d * b_val^{-1} mod 3; since b_val in {1,2}, b_val^{-1} == b_val!
            coeff = (d * b_val) % 3
            c0, c1 = f3_sub_shift(c0, c1, b0, b1, m, coeff)
            if 2 * L <= n:
                L = n + 1 - L
                b0, b1 = t0, t1
                b_val = d
                m = 1
            else:
                m += 1
    coeffs = [1 if ((c0 >> j) & 1) else (2 if ((c1 >> j) & 1) else 0) for j in range(L + 1)]
    return L, coeffs

def bm_f3_naive(seq):
    """Reference naive O(N^2) Berlekamp-Massey over F_3 for cross-check on small N."""
    N = len(seq)
    C = [1] + [0] * N
    B = [1] + [0] * N
    L, m, b_val = 0, 1, 1
    for n in range(N):
        d = sum(C[j] * seq[n - j] for j in range(L + 1)) % 3
        if d == 0:
            m += 1
        else:
            T = list(C)
            coeff = (d * b_val) % 3
            for j in range(N - m + 1):
                if B[j]:
                    C[j + m] = (C[j + m] - coeff * B[j]) % 3
            if 2 * L <= n:
                L = n + 1 - L
                B = T
                b_val = d
                m = 1
            else:
                m += 1
    return L, C[:L + 1]

def verify_period_recurrence_f3(period_seq, L, coeffs):
    """Verify sum_{j=0}^L coeffs[j]*seq[(n-j) % r] == 0 mod 3 for ALL n in [0, r-1]."""
    r = len(period_seq)
    # Bit-packed verification in O(r) bit ops!
    c0 = sum((1 << j) for j, v in enumerate(coeffs) if v == 1)
    c1 = sum((1 << j) for j, v in enumerate(coeffs) if v == 2)
    dbl = period_seq + period_seq
    # Build reversed window incrementally
    s0 = 0
    s1 = 0
    mask = (1 << (L + 1)) - 1
    for n in range(len(dbl)):
        v = dbl[n]
        s0 = ((s0 << 1) | (1 if v == 1 else 0)) & mask
        s1 = ((s1 << 1) | (1 if v == 2 else 0)) & mask
        if n >= L:
            pos = (c0 & s0) | (c1 & s1)
            neg = (c0 & s1) | (c1 & s0)
            if (pos.bit_count() - neg.bit_count()) % 3 != 0:
                return False
    return True

def build_g6_orbits(r, lam):
    """Partition {1, ..., r-1} into disjoint G_6 = <+-1, lam> orbits of size 6."""
    seen = bytearray(r)
    orbits = []
    lam2 = (lam * lam) % r
    for n in range(1, r):
        if seen[n]:
            continue
        # Store as [(+n, -n), (+lam*n, -lam*n), (+lam^2*n, -lam^2*n)]
        a0 = n
        a1 = (lam * n) % r
        a2 = (lam2 * n) % r
        orb = ((a0, r - a0), (a1, r - a1), (a2, r - a2))
        for u, v in orb:
            seen[u] = 1
            seen[v] = 1
        orbits.append(orb)
    assert len(orbits) * 6 == r - 1
    return orbits

def main():
    t0 = time.time()
    # 0. Self-test bit-packed F_3 BM against naive BM on random length-90 sequence
    rng_test = SplitMix64(0x1391CAFE)
    test_seq = [rng_test.randbelow(3) for _ in range(90)]
    L_bp, C_bp = bm_f3_bitpacked(test_seq)
    L_nv, C_nv = bm_f3_naive(test_seq)
    assert L_bp == L_nv and C_bp == C_nv, "Bit-packed BM mismatch with naive BM!"

    N_DFT_CONTROLS = 20
    N_BM_CONTROLS = 5

    results = []
    mod9_1_count = 0
    mod9_47_count = 0
    equivariance_100pct = True
    dft_check_10bit_err = 0.0
    max_parseval_rel_err = 0.0
    all_bm_above_90pct = True
    all_bm_recurrences_ok = True
    dft_ratios = []
    bm_ratios_mod9_1 = []
    bm_ratios_mod9_47 = []

    for idx, c in enumerate(CURVES):
        bits, p, b, r, P = c["bits"], c["p"], c["b"], c["r"], c["P"]
        # 1. Certify curve
        assert is_prime(p) and is_prime(r) and p % 3 == 1 and r != p
        assert abs(p + 1 - r) <= int(2 * math.isqrt(p)) + 1
        assert (P[1] * P[1] - (pow(P[0], 3, p) + b)) % p == 0
        assert ec_mul(r, P, p) is None
        if p % 9 == 1:
            mod9_1_count += 1
        else:
            assert p % 9 in (4, 7)
            mod9_47_count += 1

        # 2. Find cube root of unity beta mod p and matching lambda mod r with phi(P) = [lambda]P
        beta = find_cube_root_unity(p)
        lam_cand = find_cube_root_unity(r)
        phi_P = ((beta * P[0]) % p, P[1])
        if ec_mul(lam_cand, P, p) == phi_P:
            lam = lam_cand
        else:
            lam = (lam_cand * lam_cand) % r
            assert ec_mul(lam, P, p) == phi_P

        # Map cubic character values in F_p^* -> {0, 1, 2} corresponding to {1, omega, omega^2}
        omega_fp = beta  # cube root of unity in F_p^*
        omega_fp2 = (beta * beta) % p
        chi_map = {1: 0, omega_fp: 1, omega_fp2: 2}
        chi_beta = pow(beta, (p - 1) // 3, p)
        delta_c = chi_map[chi_beta]  # 0 iff 9 | (p-1), else 1 or 2
        if p % 9 == 1:
            assert delta_c == 0
        else:
            assert delta_c in (1, 2)

        # 3. Walk all [n]P for n = 1..r-1
        chi_complex = [0.0j] * r
        c_seq = [0] * r
        zero_x_indices = []
        cur = P
        exp3 = (p - 1) // 3
        for n in range(1, r):
            x = cur[0]
            if x == 0:
                chi_complex[n] = 0.0j
                c_seq[n] = 0
                zero_x_indices.append(n)
            else:
                val = pow(x, exp3, p)
                e = chi_map[val]
                chi_complex[n] = OMEGA_POW[e]
                c_seq[n] = e
            cur = ec_add(cur, P, p)
        assert cur is None  # confirms order r!

        # 4. Verify exact equivariance on 100% of nonzero-x points
        nonzero_checked = 0
        for n in range(1, r):
            if chi_complex[n] == 0.0j:
                continue
            nonzero_checked += 1
            n_lam = (lam * n) % r
            if c_seq[n_lam] != (c_seq[n] + delta_c) % 3:
                equivariance_100pct = False
            if c_seq[r - n] != c_seq[n]:
                equivariance_100pct = False
        assert equivariance_100pct

        # 5. Exact complex DFT via Bluestein Chirp-Z FFT + Parseval check
        bluestein = BluesteinDFT(r)
        spec = bluestein.dft(chi_complex)
        # Cross-check Bluestein against naive DFT on first 10-bit curve
        if idx == 0:
            for xi in (1, 2, 17, r // 2, r - 1):
                naive = sum(chi_complex[n] * cmath.exp(2j * math.pi * xi * n / r) for n in range(r))
                dft_check_10bit_err = max(dft_check_10bit_err, abs(spec[xi] - naive))
            assert dft_check_10bit_err < 1e-9

        energy_time = r * sum(abs(v) ** 2 for v in chi_complex)
        energy_freq = sum(abs(v) ** 2 for v in spec)
        parseval_rel_err = abs(energy_freq - energy_time) / energy_time
        max_parseval_rel_err = max(max_parseval_rel_err, parseval_rel_err)
        assert parseval_rel_err < 1e-10

        ec_peak = max(abs(spec[xi]) for xi in range(1, r))
        ec_peak_norm = ec_peak / math.sqrt(r * math.log(r))

        # 6. Matched random G_6-invariant/equivariant controls for DFT & BM
        orbits = build_g6_orbits(r, lam)
        zero_x_set = set(zero_x_indices)
        rng = SplitMix64(0x139100 + idx)

        ctrl_peaks = []
        ctrl_bms = []
        for k in range(N_DFT_CONTROLS):
            rc = [0.0j] * r
            rseq = [0] * r
            for orb in orbits:
                # If orbit contains x=0 points (both +-n), keep them 0 to match exact support
                if orb[0][0] in zero_x_set:
                    continue
                e0 = rng.randbelow(3)
                for step, (u, v) in enumerate(orb):
                    ev = (e0 + step * delta_c) % 3
                    w = OMEGA_POW[ev]
                    rc[u] = w
                    rc[v] = w
                    rseq[u] = ev
                    rseq[v] = ev
            cspec = bluestein.dft(rc)
            ctrl_peaks.append(max(abs(cspec[xi]) for xi in range(1, r)))
            if k < N_BM_CONTROLS:
                Lk, _ = bm_f3_bitpacked(rseq + rseq)
                ctrl_bms.append(Lk)

        ctrl_peaks_sorted = sorted(ctrl_peaks)
        ctrl_med = 0.5 * (ctrl_peaks_sorted[N_DFT_CONTROLS // 2 - 1] + ctrl_peaks_sorted[N_DFT_CONTROLS // 2])
        ctrl_mean = sum(ctrl_peaks) / N_DFT_CONTROLS
        ctrl_sd = math.sqrt(sum((v - ctrl_mean) ** 2 for v in ctrl_peaks) / (N_DFT_CONTROLS - 1))
        dft_ratio = ec_peak / ctrl_med
        dft_z = (ec_peak - ctrl_mean) / ctrl_sd if ctrl_sd > 0 else 0.0
        dft_ratios.append(dft_ratio)

        # 7. Exact F_3 Berlekamp-Massey linear complexity on period-r sequence c_seq
        L_ec, C_ec = bm_f3_bitpacked(c_seq + c_seq)
        rec_ok = verify_period_recurrence_f3(c_seq, L_ec, C_ec)
        if not rec_ok:
            all_bm_recurrences_ok = False
        bm_ratio = L_ec / r
        if bm_ratio < 0.90:
            all_bm_above_90pct = False
        if p % 9 == 1:
            bm_ratios_mod9_1.append(bm_ratio)
        else:
            bm_ratios_mod9_47.append(bm_ratio)

        ctrl_bm_med = sorted(ctrl_bms)[len(ctrl_bms) // 2]

        results.append({
            "bits": bits,
            "p": p,
            "p_mod_9": p % 9,
            "b": b,
            "r": r,
            "delta_c": delta_c,
            "zero_x_count": len(zero_x_indices),
            "nonzero_equiv_checked": nonzero_checked,
            "ec_dft_peak": round(ec_peak, 4),
            "ctrl_dft_med": round(ctrl_med, 4),
            "dft_ratio_ec_over_ctrl": round(dft_ratio, 4),
            "dft_z_score": round(dft_z, 3),
            "ec_peak_over_sqrt_r_log_r": round(ec_peak_norm, 4),
            "L_f3_ec": L_ec,
            "L_f3_over_r": round(bm_ratio, 5),
            "L_f3_ctrl_med": ctrl_bm_med,
            "L_f3_ctrl_min": min(ctrl_bms),
            "recurrence_verified": rec_ok,
        })

    mean_dft_ratio = sum(dft_ratios) / len(dft_ratios)
    max_abs_dft_dev = max(abs(x - 1.0) for x in dft_ratios)
    min_bm_ratio = min(r_["L_f3_over_r"] for r_ in results)
    elapsed = round(time.time() - t0, 3)

    # Check formal hypothesis criteria:
    # (i) DFT peak matches matched random G_6-invariant/equivariant controls within 15%
    # (ii) F_3 Berlekamp-Massey linear complexity exceeds 0.90 * r for both p=1 mod 9 and p=4,7 mod 9
    verdict = "supports" if (equivariance_100pct and all_bm_above_90pct and mean_dft_ratio < 1.15 and max_abs_dft_dev < 0.20) else "refutes"

    out = {
        "ok": bool(equivariance_100pct and all_bm_recurrences_ok and max_parseval_rel_err < 1e-10),
        "task": "T-1391",
        "verdict": verdict,
        "elapsed_s": elapsed,
        "curves_certified": len(results),
        "curves_p_mod9_eq_1": mod9_1_count,
        "curves_p_mod9_in_47": mod9_47_count,
        "equivariance_100pct_verified": equivariance_100pct,
        "bluestein_vs_naive_max_err": float(f"{dft_check_10bit_err:.3e}"),
        "max_parseval_rel_err": float(f"{max_parseval_rel_err:.3e}"),
        "mean_dft_ratio_ec_over_ctrl": round(mean_dft_ratio, 4),
        "max_dft_ratio_ec_over_ctrl": round(max(dft_ratios), 4),
        "min_dft_ratio_ec_over_ctrl": round(min(dft_ratios), 4),
        "min_L_f3_over_r": round(min_bm_ratio, 5),
        "mean_L_f3_over_r_mod9_1": round(sum(bm_ratios_mod9_1) / len(bm_ratios_mod9_1), 5),
        "mean_L_f3_over_r_mod9_47": round(sum(bm_ratios_mod9_47) / len(bm_ratios_mod9_47), 5),
        "all_bm_above_0_90_r": all_bm_above_90pct,
        "all_bm_recurrences_verified": all_bm_recurrences_ok,
        "no_asymptotic_claim": True,
        "curves": results,
    }
    print(json.dumps(out, separators=(",", ":")))

if __name__ == "__main__":
    main()
