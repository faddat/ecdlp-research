#!/usr/bin/env python3
"""
Pure-Python 3 stdlib verifier for T-1171:
Computes exact Abelian Cayley & G_2-symmetrized Fourier spectra, Parseval sums,
Welch/Alon-Boppana floors, Dirichlet simultaneous-pigeonhole fixed-M witnesses,
exact L^2 / TV mixing times across M in {3, 4, 8, 16, 32, 64} on prime orders r,
and exact exhaustive random-table second-moment verification on small (r, M).
"""
import cmath
import json
import math
import random
import statistics
import time


def centered_dist(x, r):
    v = x % r
    return min(v, r - v)


def cayley_spectrum(S, r):
    """Return exact list of eigenvalues lambda_k(S) for k = 0..r-1."""
    M = len(S)
    inv_M = 1.0 / M
    two_pi_over_r = 2.0 * math.pi / r
    # Precompute e^{2*pi*i*m/r} for m = 0..r-1
    roots = [complex(math.cos(two_pi_over_r * m), math.sin(two_pi_over_r * m)) for m in range(r)]
    eigs = []
    for k in range(r):
        acc = 0j
        for s in S:
            acc += roots[(k * s) % r]
        eigs.append(acc * inv_M)
    return eigs


def find_dirichlet_witness(S, r, L):
    """Construct exact Dirichlet pigeonhole frequency k in {1..r-1} with
    all centered_dist(k * s, r) <= r // L whenever L^M < r."""
    M = len(S)
    assert L >= 1 and (L ** M) < r
    seen = {}
    for i in range(L ** M + 1):
        key = tuple((((i * s) % r) * L) // r for s in S)
        if key in seen:
            k = i - seen[key]
            assert 1 <= k < r
            max_d = max(centered_dist(k * s, r) for s in S)
            assert max_d <= r // L
            return k, max_d
        seen[key] = i
    raise RuntimeError("Pigeonhole invariant violated")


def exact_l2_mixing_time(eigs, r, eps=0.25):
    """Exact smallest t >= 0 such that ||P_S^t(0, .) - U||_2 * sqrt(r) <= 2*eps
    (which implies TV(P_S^t, U) <= eps by Cauchy-Schwarz), computed via exact Plancherel sum."""
    mags2 = [abs(z) ** 2 for z in eigs[1:]]
    thresh = (2.0 * eps) ** 2
    t = 0
    cur = [1.0] * len(mags2)
    while sum(cur) > thresh and t < 50000:
        t += 1
        cur = [a * b for a, b in zip(cur, mags2)]
    return t


def main():
    t0 = time.perf_counter()
    rng = random.Random(20261171)

    # 1. Exact exhaustive random-table second-moment verification:
    #    sum_{S in (Z/rZ)^M} |lambda_k(S)|^2 == r^M / M for every k != 0
    exhaustive_moment_checks = []
    for r, M in ((5, 3), (7, 3), (5, 4)):
        two_pi_over_r = 2.0 * math.pi / r
        roots = [complex(math.cos(two_pi_over_r * m), math.sin(two_pi_over_r * m)) for m in range(r)]
        # Enumerate all r^M tuples
        total_by_k = [0.0] * r
        n_tables = r ** M
        for idx in range(n_tables):
            tmp = idx
            S = []
            for _ in range(M):
                S.append(tmp % r)
                tmp //= r
            for k in range(1, r):
                acc = 0j
                for s in S:
                    acc += roots[(k * s) % r]
                total_by_k[k] += (abs(acc) / M) ** 2
        expected = (r ** M) / M
        max_err = max(abs(total_by_k[k] - expected) for k in range(1, r))
        assert max_err < 1e-9
        exhaustive_moment_checks.append({
            "r": r,
            "M": M,
            "tables_enumerated": n_tables,
            "expected_sum": round(expected, 6),
            "expected_mean_1_over_M": round(1.0 / M, 6),
            "max_abs_err": round(max_err, 12),
        })

    # 2. Exact Cayley & G_2-symmetrized spectral sweep across primes r and table sizes M
    primes = [257, 1009, 4093]
    M_values = [3, 4, 8, 16, 32, 64]
    trials_per_cell = 5

    sweep_records = []
    parseval_max_err = 0.0
    plancherel_max_err = 0.0
    welch_all_satisfied = True
    dirichlet_checks_passed = 0

    for r in primes:
        for M in M_values:
            lam_stars = []
            mu_stars = []
            tmix_l2_list = []
            tmix_sym_list = []
            welch_floor = math.sqrt((r - M) / (M * (r - 1)))

            # Largest L >= 1 with L^M < r (for Dirichlet witness when L >= 2)
            L_max = int(round((r - 1) ** (1.0 / M)))
            while (L_max + 1) ** M < r:
                L_max += 1
            while L_max ** M >= r:
                L_max -= 1
            dirichlet_lb = 1.0 - 2.0 * ((math.pi / L_max) ** 2) if L_max >= 2 else None

            for tr in range(trials_per_cell):
                # Distinct random step table S of size M in Z/rZ \ {0}
                S = rng.sample(range(1, r), M)
                eigs = cayley_spectrum(S, r)

                # Verify exact Parseval identity: sum |lambda_k|^2 == r / M (distinct S => collision count = M)
                pars = sum(abs(z) ** 2 for z in eigs)
                err = abs(pars - r / M)
                parseval_max_err = max(parseval_max_err, err)
                assert err < 1e-8

                # Verify Welch / Alon-Boppana floor
                lam_star = max(abs(z) for z in eigs[1:])
                mu_star = max(abs(z.real) for z in eigs[1:])
                if lam_star + 1e-12 < welch_floor:
                    welch_all_satisfied = False
                assert lam_star + 1e-12 >= welch_floor
                assert mu_star <= lam_star + 1e-12
                lam_stars.append(lam_star)
                mu_stars.append(mu_star)

                # Verify exact Plancherel identity at t = 2 on r = 257 (direct convolution vs Fourier)
                if r == 257 and tr == 0:
                    dist = [0.0] * r
                    dist[0] = 1.0
                    for _ in range(2):
                        nxt = [0.0] * r
                        for x in range(r):
                            if dist[x] != 0.0:
                                val = dist[x] / M
                                for s in S:
                                    nxt[(x + s) % r] += val
                        dist = nxt
                    l2_direct = sum((p - 1.0 / r) ** 2 for p in dist)
                    l2_fourier = sum(abs(z) ** 4 for z in eigs[1:]) / r
                    pl_err = abs(l2_direct - l2_fourier)
                    plancherel_max_err = max(plancherel_max_err, pl_err)
                    assert pl_err < 1e-12
                    tv_val = 0.5 * sum(abs(p - 1.0 / r) for p in dist)
                    assert 4.0 * tv_val * tv_val <= r * l2_direct + 1e-12

                # Verify Dirichlet simultaneous-pigeonhole witness when L_max >= 2
                if L_max >= 2 and tr == 0:
                    k_wit, max_d = find_dirichlet_witness(S, r, L_max)
                    re_k = eigs[k_wit].real
                    abs_k = abs(eigs[k_wit])
                    assert re_k + 1e-12 >= dirichlet_lb
                    assert abs_k + 1e-12 >= dirichlet_lb
                    dirichlet_checks_passed += 1

                tmix_l2_list.append(exact_l2_mixing_time(eigs, r, eps=0.25))
                tmix_sym_list.append(exact_l2_mixing_time([complex(z.real, 0.0) for z in eigs], r, eps=0.25))

            sweep_records.append({
                "r": r,
                "M": M,
                "welch_floor_sqrt": round(welch_floor, 5),
                "mean_lambda_star": round(statistics.mean(lam_stars), 5),
                "mean_G2_mu_star": round(statistics.mean(mu_stars), 5),
                "mean_l2_mix_time": round(statistics.mean(tmix_l2_list), 2),
                "mean_G2_l2_mix_time": round(statistics.mean(tmix_sym_list), 2),
                "dirichlet_L_max": L_max,
                "dirichlet_cos_lower_bound": round(dirichlet_lb, 5) if dirichlet_lb is not None else None,
            })

    elapsed = round(time.perf_counter() - t0, 4)

    # Pull headline stats for r = 4093
    r4093 = {rec["M"]: rec for rec in sweep_records if rec["r"] == 4093}
    summary = {
        "ok": True,
        "exhaustive_moment_cells_verified": len(exhaustive_moment_checks),
        "primes_tested": primes,
        "M_values_tested": M_values,
        "parseval_max_err_lt_1e8": parseval_max_err < 1e-8,
        "plancherel_max_err_lt_1e12": plancherel_max_err < 1e-12,
        "welch_floor_all_satisfied": welch_all_satisfied,
        "dirichlet_witness_checks_passed": dirichlet_checks_passed,
        "r4093_M3_mean_lambda_star": r4093[3]["mean_lambda_star"],
        "r4093_M3_mean_l2_mix": r4093[3]["mean_l2_mix_time"],
        "r4093_M32_mean_lambda_star": r4093[32]["mean_lambda_star"],
        "r4093_M32_mean_l2_mix": r4093[32]["mean_l2_mix_time"],
        "r4093_M64_mean_lambda_star": r4093[64]["mean_lambda_star"],
        "r4093_M64_mean_l2_mix": r4093[64]["mean_l2_mix_time"],
    }

    full_out = {
        "summary": summary,
        "exhaustive_random_table_moments": exhaustive_moment_checks,
        "spectral_sweep": sweep_records,
        "parseval_max_err": parseval_max_err,
        "plancherel_max_err": plancherel_max_err,
        "elapsed_s": elapsed,
    }
    with open("t1171_results.json", "w", encoding="utf-8") as f:
        json.dump(full_out, f, indent=2)
    print(json.dumps(summary, separators=(",", ":")))


if __name__ == "__main__":
    main()
