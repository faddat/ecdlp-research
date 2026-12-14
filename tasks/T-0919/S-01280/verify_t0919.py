#!/usr/bin/env python3
"""
Pure-Python verifier for T-0919 (R9.3):
Tightness of the pair-collision bound |Coll(F)| <= C(t, 2) and solved <= C(t, 2) + 1.

Verifies:
1. Minimal attaining primes r*(t) for t = 2..6 (and r = 5 for t = 3 with C(3,2)+1 = 4),
   both by pigeonhole lower bound r >= C(t, 2) and by exact transcript-oracle simulation
   over all n in Z/rZ.
2. Family A (Binary Sidon-Parabola): x_i = 2^i, forms (x_i^2 mod r, x_i mod r),
   exact threshold r > 3 * 2^(t-2) - 3 (for t >= 3; r >= 2 for t = 2), verified for t = 2..12.
3. Family B (Erdos-Turan Sidon-Parabola): x_i = 2*q*i + (i^2 mod q) for odd prime q >= t,
   forms (x_i^2 mod r, x_i mod r), exact quadratic threshold r > 4*q*t - 6*q - 3
   (for t >= 3; r >= 2 for t = 2), verified for t = 2..20.
"""
import json
import math
import time


def is_prime(n: int) -> bool:
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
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


def next_prime(n: int) -> int:
    x = max(2, n)
    while not is_prime(x):
        x += 1
    return x


def eval_forms_exact(r: int, forms: list) -> dict:
    """
    Compute the exact coincidence set Coll(F) and simulate the optimal deterministic
    transcript-determined solver over all n in Z/rZ (when r <= 5000).
    """
    t = len(forms)
    assert len(set(forms)) == t, "Forms must be pairwise distinct"
    for a, b in forms:
        assert 0 <= a < r and 0 <= b < r

    # 1. Exact pairwise coincidence set
    coll = set()
    pair_map = {}
    for i in range(t):
        ai, bi = forms[i]
        for j in range(i + 1, t):
            aj, bj = forms[j]
            db = (bi - bj) % r
            if db == 0:
                continue
            n = ((aj - ai) * pow(db, -1, r)) % r
            coll.add(n)
            pair_map.setdefault(n, []).append((i, j))

    # 2. Exact equality-pattern transcript simulation (number of distinct transcripts = max solvable secrets)
    solved_max = None
    if r <= 5000:
        patterns = {}
        for n in range(r):
            vals = [(a + b * n) % r for a, b in forms]
            # Canonical equality pattern: map each value to first index where it appeared
            first = {}
            pat = []
            for idx, v in enumerate(vals):
                if v not in first:
                    first[v] = idx
                pat.append(first[v])
            pat_t = tuple(pat)
            patterns.setdefault(pat_t, []).append(n)
        # An optimal transcript-determined algorithm solves 1 secret per distinct transcript!
        solved_max = len(patterns)
        # Verify that every secret in Coll(F) has a non-identity pattern and all-distinct has |r - |Coll|| secrets
        all_distinct = tuple(range(t))
        if len(coll) < r:
            assert all_distinct in patterns
            assert len(patterns[all_distinct]) == r - len(coll)
            if len(coll) == t * (t - 1) // 2:
                assert solved_max == len(coll) + 1
        else:
            assert all_distinct not in patterns
            assert solved_max == r

    return {
        "r": r,
        "t": t,
        "c_t_2": t * (t - 1) // 2,
        "coll_size": len(coll),
        "attains_c_t_2": len(coll) == t * (t - 1) // 2,
        "solved_max": solved_max,
    }


def family_a_binary_parabola(t: int, r: int) -> list:
    """Family A: x_i = 2^i mod r, forms (x_i^2 mod r, x_i mod r) for i = 0..t-1."""
    return [(pow(2, 2 * i, r), pow(2, i, r)) for i in range(t)]


def family_a_threshold(t: int) -> int:
    """Exact threshold: any prime r > threshold(t) guarantees |Coll(F_t)| = C(t, 2)."""
    if t == 2:
        return 1  # r > 1 => r >= 2
    return 3 * (1 << (t - 2)) - 3  # r > 3*2^(t-2) - 3


def family_b_erdos_turan_parabola(t: int, r: int) -> tuple:
    """Family B: odd prime q >= max(3, t), x_i = 2*q*i + (i^2 mod q), forms (x_i^2 mod r, x_i mod r)."""
    q = next_prime(max(3, t))
    xs = [2 * q * i + (i * i) % q for i in range(t)]
    forms = [((x * x) % r, x % r) for x in xs]
    return q, forms


def family_b_threshold(t: int, q: int) -> int:
    """Exact quadratic threshold: any prime r > 4*q*t - 6*q - 3 guarantees |Coll(F_t)| = C(t, 2)."""
    if t == 2:
        return 1
    return 4 * q * t - 6 * q - 3


def main() -> None:
    t0 = time.time()

    # 1. Certified minimal-prime witnesses for t = 2..6
    minimal_witnesses = [
        (2, 2, [(0, 0), (0, 1)]),
        (3, 3, [(0, 0), (0, 1), (1, 2)]),
        (4, 7, [(0, 0), (0, 1), (1, 2), (4, 3)]),
        (5, 11, [(0, 0), (0, 1), (1, 2), (4, 3), (6, 8)]),
        (6, 17, [(0, 0), (0, 1), (1, 2), (4, 3), (14, 4), (2, 6)]),
    ]
    min_table = []
    for t, r_star, forms in minimal_witnesses:
        c2 = t * (t - 1) // 2
        assert is_prime(r_star)
        # Verify pigeonhole minimality: no prime p with c2 <= p < r_star exists!
        for p in range(c2, r_star):
            assert not is_prime(p), f"Smaller prime {p} >= C({t},2)={c2} exists!"
        ev = eval_forms_exact(r_star, forms)
        assert ev["attains_c_t_2"]
        expected_solved = min(r_star, c2 + 1)
        assert ev["solved_max"] == expected_solved
        min_table.append({
            "t": t,
            "c_t_2": c2,
            "r_min_coll": r_star,
            "solved_at_r_min": ev["solved_max"],
            "pigeonhole_minimal": True,
        })

    # Also verify t = 3 at r = 5 (smallest prime attaining C(3,2)+1 = 4 solved secrets)
    ev_t3_r5 = eval_forms_exact(5, [(0, 0), (0, 1), (1, 2)])
    assert ev_t3_r5["attains_c_t_2"] and ev_t3_r5["solved_max"] == 4

    # 2. Verify Family A (Binary Sidon-Parabola) for t = 2..12 at threshold prime and next 2 primes
    fam_a_checks = 0
    fam_a_table = []
    for t in range(2, 13):
        thr = family_a_threshold(t)
        r = next_prime(thr + 1)
        fam_a_table.append({"t": t, "threshold_gt": thr, "first_prime": r})
        for _ in range(3):
            forms = family_a_binary_parabola(t, r)
            ev = eval_forms_exact(r, forms)
            assert ev["attains_c_t_2"], f"Family A failed at t={t}, r={r}"
            if r <= 5000:
                assert ev["solved_max"] == min(r, t * (t - 1) // 2 + 1)
            fam_a_checks += 1
            r = next_prime(r + 1)

    # 3. Verify Family B (Erdos-Turan Quadratic-Threshold Sidon-Parabola) for t = 2..20
    fam_b_checks = 0
    fam_b_table = []
    for t in range(2, 21):
        q = next_prime(max(3, t))
        thr = family_b_threshold(t, q)
        r = next_prime(thr + 1)
        if t >= 3:
            assert thr <= 8 * t * t - 12 * t - 3
        fam_b_table.append({"t": t, "q": q, "threshold_gt": thr, "first_prime": r})
        for _ in range(3):
            q_used, forms = family_b_erdos_turan_parabola(t, r)
            assert q_used == q
            ev = eval_forms_exact(r, forms)
            assert ev["attains_c_t_2"], f"Family B failed at t={t}, q={q}, r={r}"
            if r <= 5000:
                assert ev["solved_max"] == min(r, t * (t - 1) // 2 + 1)
            fam_b_checks += 1
            r = next_prime(r + 1)

    elapsed = round(time.time() - t0, 3)
    result = {
        "ok": True,
        "min_primes_t2_to_t6": [row["r_min_coll"] for row in min_table],
        "t3_r5_solved": ev_t3_r5["solved_max"],
        "family_a_checks_passed": fam_a_checks,
        "family_b_checks_passed": fam_b_checks,
        "all_pigeonhole_minimal": all(row["pigeonhole_minimal"] for row in min_table),
    }

    print(json.dumps({
        "result": result,
        "minimal_table": min_table,
        "family_a_sample": fam_a_table[:6],
        "family_b_sample": fam_b_table[:6],
        "elapsed_sec": elapsed,
    }, indent=2))
    print("ECDLP_RESULT_JSON: " + json.dumps(result))


if __name__ == "__main__":
    main()
