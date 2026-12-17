"""Reproduce the transfer count and the fixed-threshold extremal cases."""

import json
from fractions import Fraction

from conic_binary_even_supports import binary_distribution
from conic_binary_stabilizer_check import exhaustive
from conic_binary_stabilizer_distribution import stabilizer_distribution
from conic_covariance_sign_certificate import verify_sign_table
from conic_general_center_moments import moment_totals
from conic_deletion_covariance import asymptotic_leading, exact_moments
from conic_moment_direct_oracle import compare_general_solver
from general_moment_asymptotic import exact_boundary, leading
from involution_union_graph import direct_histogram, predicted_histogram


def main():
    stats = compare_general_solver()
    assert stats["checked_field_size_threshold_quadruples"] == 6377
    for q in (2, 3, 4, 5, 7, 8, 9, 11, 13):
        assert direct_histogram(q) == predicted_histogram(q)
    for q in (7, 8, 9, 11, 13, 16, 25, 32):
        for r in range(1, min(6, (q + 1) // 2) + 1):
            n = 2 * r
            supports, _, _, ordered = moment_totals(q, [n], r)[n]
            assert exact_boundary(q, r) == Fraction(ordered, supports)
            if n < q + 1:
                supports_odd, _, _, ordered_odd = moment_totals(q, [n + 1], r)[n + 1]
                _, joint, _ = exact_moments(q, r)
                assert joint * (n + 1) * n == Fraction(ordered_odd, supports_odd) - (n + 1) * exact_boundary(q, r)
    assert leading(101, 7, 3) == (-2, 10290)
    assert leading(64, 7, 3) == (-2, 9660)
    assert leading(2**9, 10, 5) is None
    assert leading(2**10, 10, 5)[0] == -6
    assert asymptotic_leading(2**12, 4) == (-4, -2625)
    assert asymptotic_leading(2**12, 5) == (-5, 11340)
    assert verify_sign_table()["small_field_checks"] == 109
    assert binary_distribution(16, 4) == {0: 12240, 1: 10200, 3: 1360, 7: 510}
    assert binary_distribution(16, 5) == {0: 6800, 1: 12240, 5: 408}
    for m in (1, 2, 3, 4):
        q = 2**m
        expected = exhaustive(m)
        assert all(stabilizer_distribution(q, n) == expected[n] for n in range(q + 2))
    print(json.dumps({"ok": True, "direct_comparisons": 6377,
                      "odd_n7_r3_leading": 10290, "even_n7_r3_leading": 9660}))


if __name__ == "__main__":
    main()
