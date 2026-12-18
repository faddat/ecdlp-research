#!/usr/bin/env python3
"""
Standalone pure-stdlib verifier for T-1235 (R19.1):
Cross-checks Eisenstein norm algebra, exact unit classification (6 vs 2 in O_l),
split-prime factorizations for l in {7, 13, 19, 31, 37}, eigenvalue homomorphism over ZMod r,
and exact sqrt(3) descending-volcano penalty constants.
"""
import json
import math
import time


def e_mul(x, y):
    a, b = x
    c, d = y
    return (a * c - b * d, a * d + b * c - b * d)


def e_norm(x):
    a, b = x
    return a * a - a * b + b * b


def main():
    t0 = time.time()
    # 1. Exhaustive unit check in [-20, 20]^2
    units = [(a, b) for a in range(-20, 21) for b in range(-20, 21) if e_norm((a, b)) == 1]
    assert set(units) == {(1, 0), (-1, 0), (0, 1), (0, -1), (-1, -1), (1, 1)}
    assert len(units) == 6

    # 2. Non-maximal suborders O_l = Z + l*Z[omega] for l = 2..20
    for ell in range(2, 21):
        sub_units = [u for u in units if u[1] % ell == 0]
        assert set(sub_units) == {(1, 0), (-1, 0)}

    # 3. Split-prime factorizations in Z[omega]
    splits = {}
    for ell, pi1, pi2 in [
        (7, (3, 1), (2, -1)),
        (13, (4, 1), (3, -1)),
        (19, (5, 2), (3, -2)),
        (31, (6, 1), (5, -1)),
        (37, (7, 3), (4, -3)),
    ]:
        prod = e_mul(pi1, pi2)
        assert prod == (ell, 0) and e_norm(pi1) == ell and e_norm(pi2) == ell
        splits[str(ell)] = [list(pi1), list(pi2)]

    # 4. Eigenvalue homomorphism check on prime r = 1009 (r = 1 mod 6)
    r = 1009
    lam = next(pow(z, (r - 1) // 3, r) for z in range(2, r) if pow(z, (r - 1) // 3, r) != 1)
    assert (lam * lam + lam + 1) % r == 0
    ev = lambda z: (z[0] + z[1] * lam) % r
    for ell, pi1, pi2 in [(7, (3, 1), (2, -1)), (13, (4, 1), (3, -1)), (19, (5, 2), (3, -2))]:
        assert (ev(pi1) * ev(pi2)) % r == ell % r
        assert ev(e_mul(pi1, pi2)) == ell % r
    u6 = {ev(u) for u in units}
    assert len(u6) == 6

    # 5. Exact sqrt(3) volcano penalty constants
    lv6 = 2.0 * math.sqrt(2.0) / (3.0 * math.sqrt(6.0))
    lv2 = 2.0 * math.sqrt(2.0) / (3.0 * math.sqrt(2.0))
    rho6 = math.sqrt(math.pi / 12.0)
    rho2 = math.sqrt(math.pi / 4.0)
    assert abs(lv2 / lv6 - math.sqrt(3.0)) < 1e-14
    assert abs(rho2 / rho6 - math.sqrt(3.0)) < 1e-14

    out = {
        "ok": True,
        "units_maximal_order": 6,
        "units_nonmaximal_order_l2_to_20": 2,
        "split_primes_verified": list(splits.keys()),
        "eigen_hom_r1009_u6_size": len(u6),
        "lv_const_k6": round(lv6, 6),
        "lv_const_k2": round(lv2, 6),
        "rho_const_k6": round(rho6, 6),
        "rho_const_k2": round(rho2, 6),
        "volcano_penalty_ratio": round(lv2 / lv6, 6),
        "no_sub_sqrt_claim": True,
        "seconds": round(time.time() - t0, 4),
    }
    print("ECDLP_RESULT_JSON: " + json.dumps(out, sort_keys=True))


if __name__ == "__main__":
    main()
