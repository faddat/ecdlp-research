#!/usr/bin/env python3
"""
Pure-Python independent verifier for T-0915 (R8.3):
Explicit and searched non-adaptive generic covering families F_r over Z/rZ
for 14 primes r from 101 to 100,003.

Every claimed cover across all 6 methods is expanded to explicit affine forms
(a_i, b_i) in (Z/rZ)^2 and certified by recomputing the exact coincidence set
{ (a_j - a_i) * (b_i - b_j)^{-1} mod r : i < j, b_i != b_j } and verifying
that it equals all of Z/rZ (size r).
"""
import json
import math
import os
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


def build_inv_table(r: int) -> list:
    """Linear O(r) modular inverse table mod prime r, with spot-check."""
    inv = [0] * r
    inv[1] = 1
    for x in range(2, r):
        inv[x] = r - (r // x) * inv[r % x] % r
    # Spot-check boundary and sample entries
    for x in (1, 2, 3, r // 2, r - 2, r - 1):
        assert (x * inv[x]) % r == 1
    return inv


def verify_forms_exact(r: int, forms: list, inv: list) -> tuple:
    """
    Recompute the literal coincidence set of affine forms (a_i, b_i) mod r:
      n = (a_j - a_i) * inv[(b_i - b_j) % r] % r  for all i < j with b_i != b_j.
    Returns (is_full_cover, covered_count, active_pairs).
    """
    t = len(forms)
    seen_forms = set()
    for a, b in forms:
        assert isinstance(a, int) and isinstance(b, int)
        assert 0 <= a < r and 0 <= b < r
        seen_forms.add((a, b))
    assert len(seen_forms) == t, "Duplicate forms found"

    cov = bytearray(r)
    cnt = 0
    active_pairs = 0
    for i in range(t):
        ai, bi = forms[i]
        for j in range(i + 1, t):
            aj, bj = forms[j]
            db = bi - bj
            if db == 0:
                continue
            if db < 0:
                db += r
            active_pairs += 1
            da = aj - ai
            if da < 0:
                da += r
            n = (da * inv[db]) % r
            if not cov[n]:
                cov[n] = 1
                cnt += 1
    return (cnt == r), cnt, active_pairs


def verify_block_schedules() -> dict:
    """Verify the two exact cyclic block-tiling schedules underlying AlgPara."""
    schedules = {
        "M7_p2_k3": (7, [2, 4, 6], [0, 1], math.sqrt(7.0 / 2.0)),
        "M15_p3_k4": (15, [4, 7, 10, 13], [0, 1, 2], math.sqrt(10.0 / 3.0)),
    }
    out = {}
    for name, (M, alpha, beta, c_asym) in schedules.items():
        cov = set()
        for i in range(len(beta)):
            for j in range(i + 1, len(beta)):
                cov.add((beta[i] + beta[j]) % M)
        for a in alpha:
            for b in beta:
                cov.add((a + b) % M)
        assert len(cov) == M, f"Schedule {name} failed to cover Z/{M}Z"
        p, k = len(beta), len(alpha)
        expected_M = k * p + p * (p - 1) // 2
        assert M == expected_M, f"Schedule {name} not disjoint"
        out[name] = {
            "M": M,
            "disjoint_exact_cover": True,
            "c_asym": round(c_asym, 4),
        }
    return out


def main() -> None:
    t0 = time.time()
    here = os.path.dirname(os.path.abspath(__file__))
    data_path = os.path.join(here, "t0915_covers.json")
    with open(data_path, "r", encoding="utf-8") as f:
        data = json.load(f)

    sched_ok = verify_block_schedules()
    entries = data["primes"]
    assert len(entries) >= 12, f"Need >= 12 primes, got {len(entries)}"

    total_covers_checked = 0
    total_covers_passed = 0
    best_overall_c = 1e9
    best_overall_info = None
    best_large_c = 1e9
    best_large_info = None
    all_beat_bsgs = True

    summary_rows = []
    for entry in entries:
        r = entry["r"]
        assert is_prime(r) and 101 <= r <= 100003
        sq = math.sqrt(r)
        inv = build_inv_table(r)

        methods = {
            "bsgs": [tuple(x) for x in entry["bsgs"]],
            "greedy_parabola": [(x * x % r, x) for x in entry["greedy_parabola_x"]],
            "greedy_2d": [tuple(x) for x in entry["greedy_2d"]],
            "alg_parabola": [(x * x % r, x) for x in entry["alg_parabola_x"]],
            "ls_from_greedy": [(x * x % r, x) for x in entry["ls_from_greedy_x"]],
            "ls_from_alg": [(x * x % r, x) for x in entry["ls_from_alg_x"]],
        }

        row = {"r": r, "sqrt_r": round(sq, 3), "alg_M": entry["alg_M"]}
        best_r_t = 10**18
        best_r_method = None

        for mname, forms in methods.items():
            ok, cnt, pairs = verify_forms_exact(r, forms, inv)
            total_covers_checked += 1
            assert ok and cnt == r, f"Cover failed for r={r}, method={mname}: {cnt}/{r}"
            total_covers_passed += 1
            t = len(forms)
            c = t / sq
            # Verify pair-count lower bound C(t,2) >= r
            assert t * (t - 1) // 2 >= r
            row[mname] = {"t": t, "c": round(c, 4)}
            if t < best_r_t:
                best_r_t = t
                best_r_method = mname

        best_r_c = best_r_t / sq
        row["best_t"] = best_r_t
        row["best_c"] = round(best_r_c, 4)
        row["best_method"] = best_r_method
        if best_r_t >= row["bsgs"]["t"]:
            all_beat_bsgs = False
        if best_r_c < best_overall_c:
            best_overall_c = best_r_c
            best_overall_info = (r, best_r_t, best_r_method)
        if r >= 25000 and best_r_c < best_large_c:
            best_large_c = best_r_c
            best_large_info = (r, best_r_t, best_r_method)
        summary_rows.append(row)

    elapsed = round(time.time() - t0, 2)
    assert elapsed < 120.0

    result = {
        "ok": True,
        "primes_count": len(entries),
        "r_min": entries[0]["r"],
        "r_max": entries[-1]["r"],
        "covers_verified": total_covers_passed,
        "covers_total": total_covers_checked,
        "all_primes_beat_bsgs": all_beat_bsgs,
        "best_overall_c": round(best_overall_c, 4),
        "best_large_r_c": round(best_large_c, 4),
        "alg_parabola_100003_c": summary_rows[-1]["alg_parabola"]["c"],
        "ls_from_alg_100003_c": summary_rows[-1]["ls_from_alg"]["c"],
        "bsgs_100003_c": summary_rows[-1]["bsgs"]["c"],
    }

    print(json.dumps({
        "summary": result,
        "schedules": sched_ok,
        "best_overall": {"r": best_overall_info[0], "t": best_overall_info[1], "method": best_overall_info[2]},
        "best_large_r": {"r": best_large_info[0], "t": best_large_info[1], "method": best_large_info[2]},
        "elapsed_sec": elapsed,
    }, indent=2))
    print("ECDLP_RESULT_JSON: " + json.dumps(result))


if __name__ == "__main__":
    main()
