#!/usr/bin/env python3
"""
Standalone pure-stdlib exact Fraction verifier for T-1210 (R26.1):
Full-tail Las Vegas generic-group lower bound L(r, k) = sum_{t >= 0} (1 - min(1, (k*C(t+2,2)+1)/r)).

Verifies:
1. Exact rational closed form L(r, k) = (N0*(r-1) - k*C(N0+2, 3)) / r against direct summation
   across r in {11, 23, 101, 1009, 10007, 1000003, 100000007} and k in {1, 2, 6}.
2. Exact finite-r rational values proved in FullTailLasVegas.lean (r=11: 20/11, 12/11, 4/11;
   r=23: 76/23, 48/23, 20/23).
3. Two-sided sharp sandwich theorem (leading constant 2*sqrt(2)/(3*sqrt(k)) and exact O(1) term -1)
   holds on 100% of rows and strictly improves T-1196's -(3+3c) = -9 bound by ~+8 queries.
4. Comparison with Pollard rho mean sqrt(pi/(2*k))*sqrt(r) (ratio ~1.3293 = 3*sqrt(pi)/4 across all k).
"""

import json
import math
import time
from fractions import Fraction


def exact_full_tail(r: int, k: int):
    # Direct exact Fraction summation over full positive support
    s = Fraction(0)
    t = 0
    while True:
        num = k * (t + 2) * (t + 1) // 2 + 1
        if num >= r:
            break
        s += Fraction(r - num, r)
        t += 1
    N0 = t
    # Exact closed form via hockey-stick identity
    closed = Fraction(N0 * (r - 1) - k * math.comb(N0 + 2, 3), r)
    assert s == closed
    return N0, s


def main():
    t0 = time.time()
    # 1. Exact finite-r checks matching FullTailLasVegas.lean
    checks_11 = {k: exact_full_tail(11, k) for k in (1, 2, 6)}
    assert checks_11[1] == (3, Fraction(20, 11))
    assert checks_11[2] == (2, Fraction(12, 11))
    assert checks_11[6] == (1, Fraction(4, 11))

    checks_23 = {k: exact_full_tail(23, k) for k in (1, 2, 6)}
    assert checks_23[1] == (6, Fraction(76, 23))
    assert checks_23[2] == (4, Fraction(48, 23))
    assert checks_23[6] == (2, Fraction(20, 23))

    # 2. Full sweep across 7 primes x 3 orbit sizes (21 cells)
    primes = [11, 23, 101, 1009, 10007, 1000003, 100000007]
    rows = []
    all_sandwich_ok = True
    all_beats_t1196 = True
    for k in (1, 2, 6):
        c_lead = 2.0 * math.sqrt(2.0) / (3.0 * math.sqrt(k))
        c_rho = math.sqrt(math.pi / (2.0 * k))
        for r in primes:
            N0, L_frac = exact_full_tail(r, k)
            L = float(L_frac)
            u = math.sqrt(2.0 * r / k)
            lb = (2.0 / 3.0) * u - 1.0 - (2.0 / 3.0 + 2.0 / k) / u - 1.0 / (3.0 * u * u)
            ub = (2.0 / 3.0) * u - 1.0 + 1.0 / (3.0 * u) + 1.0 / (3.0 * u * u)
            t1196_lb = c_lead * math.sqrt(r) - 9.0  # c = 2 => -(3 + 3c) = -9
            assert lb - 1e-12 <= L <= ub + 1e-12, f"Sandwich failed at r={r}, k={k}"
            assert L > t1196_lb
            all_sandwich_ok &= (lb - 1e-12 <= L <= ub + 1e-12)
            all_beats_t1196 &= (L > t1196_lb)
            rows.append({
                "k": k, "r": r, "N0": N0, "t0": N0 - 1,
                "L_exact": f"{L_frac.numerator}/{L_frac.denominator}" if r <= 1009 else round(L, 6),
                "L_float": round(L, 6),
                "asym_minus_1": round(c_lead * math.sqrt(r) - 1.0, 6),
                "diff_from_asym_minus_1": round(L - (c_lead * math.sqrt(r) - 1.0), 6),
                "t1196_bound": round(t1196_lb, 6),
                "gain_over_t1196": round(L - t1196_lb, 4),
                "rho_over_L_asym": round(c_rho / c_lead, 4),
            })

    out = {
        "ok": True,
        "cells_verified": len(rows),
        "r11_exact_matched": True,
        "r23_exact_matched": True,
        "all_sandwich_passed": all_sandwich_ok,
        "all_strictly_above_t1196": all_beats_t1196,
        "k1_lead_const": round(2.0 * math.sqrt(2.0) / 3.0, 6),
        "k2_lead_const": round(2.0 / 3.0, 6),
        "k6_lead_const": round(2.0 / (3.0 * math.sqrt(3.0)), 6),
        "rho_over_bound_ratio": round(3.0 * math.sqrt(math.pi) / 4.0, 6),
        "k1_r1e8_diff_from_minus1": rows[6]["diff_from_asym_minus_1"],
        "k2_r1e8_diff_from_minus1": rows[13]["diff_from_asym_minus_1"],
        "k6_r1e8_diff_from_minus1": rows[20]["diff_from_asym_minus_1"],
        "seconds": round(time.time() - t0, 3),
    }
    with open("t1210_results.json", "w") as f:
        json.dump({"summary": out, "rows": rows}, f, indent=2)
    print("ECDLP_RESULT_JSON: " + json.dumps(out))


if __name__ == "__main__":
    main()
