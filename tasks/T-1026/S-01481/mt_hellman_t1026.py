#!/usr/bin/env python3
"""
Fresh, reproducible multi-target shared-Hellman-table experiment for T-1026 (R16.3)
on the certified 24-bit prime-order curve from R4.1 (S-01188):
  p = 16777213, E/F_p : y^2 = x^3 + 7, r = 16770451 (prime).

Two falsifiable experiments (every recovered log verified by [n]P == Q):
  Exp A: Shared S-entry Hellman table (S in {256, 512, 1024}) attacked across
         M in {1, 4, 16, 32} independent targets; measures per-target hit rate
         p_hat (with 95% Wilson CIs), online work per target vs R4.1 T50 and
         R4.2 zero-advice batching 2*sqrt(r/M).
  Exp B: Equal-split vs concentrated online budget allocation at IDENTICAL
         (S = 512, M = 16, T_total = 1200 max steps/batch) across 30 batches
         (480 targets per strategy), testing the Lean-proved unequal-allocation
         separation E[K] = Theta(T*sqrt(S/r)) vs Theta(S*T^2/(M*r)).
"""
import json
import math
import random
import time
from pathlib import Path

P_MOD = 16777213
B_COEF = 7
R_ORD = 16770451


def is_prime(n):
    if n < 2:
        return False
    for q in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % q == 0:
            return n == q
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 325, 9375, 28178, 450775, 9780504, 1795265022):
        a %= n
        if not a:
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


def ec_add(P, Q, p=P_MOD):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        lam = (3 * x1 * x1) * pow((2 * y1) % p, p - 2, p) % p
    else:
        lam = (y2 - y1) * pow((x2 - x1) % p, p - 2, p) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def ec_mul(k, P, p=P_MOD):
    k %= R_ORD
    res = None
    add = P
    while k > 0:
        if k & 1:
            res = ec_add(res, add, p)
        add = ec_add(add, add, p)
        k >>= 1
    return res


def find_generator():
    for x in range(1, 100):
        rhs = (x * x * x + B_COEF) % P_MOD
        if pow(rhs, (P_MOD - 1) // 2, P_MOD) == 1:
            # p = 16777213 = 1 mod 4; find sqrt via Tonelli-Shanks or small search?
            # Actually p = 16777213 = 5 mod 8! Let's use general Tonelli-Shanks.
            q = P_MOD - 1
            s = 0
            while q % 2 == 0:
                q //= 2
                s += 1
            z = 2
            while pow(z, (P_MOD - 1) // 2, P_MOD) != P_MOD - 1:
                z += 1
            c = pow(z, q, P_MOD)
            t = pow(rhs, q, P_MOD)
            r = pow(rhs, (q + 1) // 2, P_MOD)
            m = s
            while t != 1:
                i = 1
                tt = (t * t) % P_MOD
                while tt != 1:
                    tt = (tt * tt) % P_MOD
                    i += 1
                b = pow(c, 1 << (m - i - 1), P_MOD)
                r = (r * b) % P_MOD
                c = (b * b) % P_MOD
                t = (t * c) % P_MOD
                m = i
            pt = (x, r)
            assert (r * r - rhs) % P_MOD == 0
            assert ec_mul(R_ORD, pt) is None
            return pt
    raise RuntimeError("No generator found")


def build_hellman_table(G, S, L, jumps_s, jumps_P, rng):
    table = {}
    for _ in range(S):
        x0 = rng.randrange(1, R_ORD)
        R = ec_mul(x0, G)
        acc = x0
        for _step in range(L):
            if R is None:
                idx = 0
            else:
                idx = (R[0] * 31 + R[1] * 17) & 7
            R = ec_add(R, jumps_P[idx])
            acc = (acc + jumps_s[idx]) % R_ORD
        if R is not None:
            table[R] = acc
    return table


def online_solve_one(G, Q, table, step_cap, jumps_s, jumps_P):
    R = Q
    off = 0
    for step in range(step_cap):
        if R in table:
            cand = (table[R] - off) % R_ORD
            if ec_mul(cand, G) == Q:
                return True, cand, step
        if R is None:
            idx = 0
        else:
            idx = (R[0] * 31 + R[1] * 17) & 7
        R = ec_add(R, jumps_P[idx])
        off = (off + jumps_s[idx]) % R_ORD
    return False, None, step_cap


def wilson_ci(k, n, z=1.959963984540054):
    if n == 0:
        return [0.0, 1.0]
    p = k / n
    denom = 1.0 + z * z / n
    center = (p + z * z / (2 * n)) / denom
    half = z * math.sqrt((p * (1 - p) + z * z / (4 * n)) / n) / denom
    return [round(max(0.0, center - half), 4), round(min(1.0, center + half), 4)]


def main():
    t0 = time.time()
    assert is_prime(P_MOD) and is_prime(R_ORD)
    G = find_generator()
    assert ec_mul(R_ORD, G) is None

    rng = random.Random(20261217)
    jumps_s = [rng.randrange(1, R_ORD) for _ in range(8)]
    jumps_P = [ec_mul(s, G) for s in jumps_s]

    # Experiment A: Shared Hellman table scaling across S in {256, 512, 1024} and M in {1, 4, 16, 32}
    exp_a = []
    verified_certs = []  # store a sample of verified (n, Q) certs plus verify ALL solves live
    total_solved_a = 0
    total_targets_a = 0

    for S in (256, 512, 1024):
        T50 = round(math.sqrt(math.log(2.0) * R_ORD / S))
        L = T50
        step_cap = T50 + L
        table = build_hellman_table(G, S, L, jumps_s, jumps_P, rng)
        for M, n_batches in ((1, 30), (4, 15), (16, 6), (32, 4)):
            solved_cnt = 0
            tot_steps = 0
            tot_targs = M * n_batches
            for _b in range(n_batches):
                for _j in range(M):
                    secret = rng.randrange(1, R_ORD)
                    Q = ec_mul(secret, G)
                    ok, got, steps = online_solve_one(G, Q, table, step_cap, jumps_s, jumps_P)
                    tot_steps += steps
                    if ok:
                        assert got == secret and ec_mul(got, G) == Q
                        solved_cnt += 1
                        if len(verified_certs) < 120:
                            verified_certs.append({"n": got, "Q": [Q[0], Q[1]], "exp": "A", "S": S, "M": M})
            total_solved_a += solved_cnt
            total_targets_a += tot_targs
            p_hat = solved_cnt / tot_targs
            avg_steps_per_target = tot_steps / tot_targs
            r42_ideal_per_target = math.sqrt(2.0 * R_ORD / M)
            exp_a.append(
                {
                    "S": S,
                    "L": L,
                    "T50_pred": T50,
                    "M": M,
                    "batches": n_batches,
                    "targets": tot_targs,
                    "solved": solved_cnt,
                    "p_hat": round(p_hat, 4),
                    "p_hat_ci95": wilson_ci(solved_cnt, tot_targs),
                    "mean_steps_per_target": round(avg_steps_per_target, 1),
                    "r42_ideal_per_target": round(r42_ideal_per_target, 1),
                    "online_speedup_vs_r42_ideal": round(r42_ideal_per_target / max(1.0, avg_steps_per_target), 2),
                }
            )

    # Experiment B: Fixed total budget T_total = 1200 steps across M = 16 targets, S = 512 advice entries
    # Strategy 1 (Even Split): 16 targets x (L=37, T_hunt=38 -> cap 75 steps, total cap 1200)
    # Strategy 2 (Concentrated): 4 targets x (L=150, T_hunt=150 -> cap 300 steps, total cap 1200; 12 targets skipped)
    S_b = 512
    M_b = 16
    n_batches_b = 30
    tab_even = build_hellman_table(G, S_b, 37, jumps_s, jumps_P, rng)
    tab_conc = build_hellman_table(G, S_b, 150, jumps_s, jumps_P, rng)

    even_batch_solved = []
    conc_batch_solved = []
    even_steps_total = 0
    conc_steps_total = 0

    for _b in range(n_batches_b):
        # Generate identical 16 random targets for paired comparison!
        batch = []
        for _j in range(M_b):
            sec = rng.randrange(1, R_ORD)
            batch.append((sec, ec_mul(sec, G)))

        # Even split: all 16 targets, cap 75 each
        k_even = 0
        for sec, Q in batch:
            ok, got, st = online_solve_one(G, Q, tab_even, 75, jumps_s, jumps_P)
            even_steps_total += st
            if ok:
                assert got == sec and ec_mul(got, G) == Q
                k_even += 1
                if len(verified_certs) < 180:
                    verified_certs.append({"n": got, "Q": [Q[0], Q[1]], "exp": "B_even"})
        even_batch_solved.append(k_even)

        # Concentrated: first 4 targets, cap 300 each
        k_conc = 0
        for sec, Q in batch[:4]:
            ok, got, st = online_solve_one(G, Q, tab_conc, 300, jumps_s, jumps_P)
            conc_steps_total += st
            if ok:
                assert got == sec and ec_mul(got, G) == Q
                k_conc += 1
                if len(verified_certs) < 240:
                    verified_certs.append({"n": got, "Q": [Q[0], Q[1]], "exp": "B_conc"})
        conc_batch_solved.append(k_conc)

    even_tot = sum(even_batch_solved)
    conc_tot = sum(conc_batch_solved)
    even_mean = even_tot / n_batches_b
    conc_mean = conc_tot / n_batches_b

    # Bootstrap 95% CI on ratio conc_mean / even_mean and difference conc_mean - even_mean (paired over 30 batches)
    boot_rng = random.Random(999)
    diffs = []
    ratios = []
    for _ in range(4000):
        idxs = [boot_rng.randrange(n_batches_b) for _ in range(n_batches_b)]
        em = sum(even_batch_solved[i] for i in idxs) / n_batches_b
        cm = sum(conc_batch_solved[i] for i in idxs) / n_batches_b
        diffs.append(cm - em)
        if em > 0:
            ratios.append(cm / em)
    diffs.sort()
    ratios.sort()
    diff_ci = [round(diffs[100], 3), round(diffs[3900], 3)]
    ratio_ci = [round(ratios[int(0.025 * len(ratios))], 2), round(ratios[int(0.975 * len(ratios))], 2)]

    out = {
        "curve": {"p": P_MOD, "a": 0, "b": B_COEF, "r": R_ORD, "G": [G[0], G[1]]},
        "exp_a": exp_a,
        "exp_a_totals": {"targets": total_targets_a, "solved": total_solved_a},
        "exp_b": {
            "S": S_b,
            "M": M_b,
            "T_total_cap": 1200,
            "batches": n_batches_b,
            "even_solved_total": even_tot,
            "even_mean_per_batch": round(even_mean, 3),
            "even_pred_per_batch": round(M_b * (1.0 - math.exp(-S_b * 37 * 38 / R_ORD)), 3),
            "even_mean_steps_per_batch": round(even_steps_total / n_batches_b, 1),
            "conc_solved_total": conc_tot,
            "conc_mean_per_batch": round(conc_mean, 3),
            "conc_pred_per_batch": round(4 * (1.0 - math.exp(-S_b * 150 * 150 / R_ORD)), 3),
            "conc_mean_steps_per_batch": round(conc_steps_total / n_batches_b, 1),
            "diff_conc_minus_even": round(conc_mean - even_mean, 3),
            "diff_ci95": diff_ci,
            "ratio_conc_over_even": round(conc_mean / even_mean, 2) if even_mean > 0 else None,
            "ratio_ci95": ratio_ci,
            "even_batch_counts": even_batch_solved,
            "conc_batch_counts": conc_batch_solved,
        },
        "sample_verified_certs": verified_certs,
        "seconds": round(time.time() - t0, 2),
    }

    here = Path(__file__).resolve().parent
    (here / "mt_hellman_results.json").write_text(json.dumps(out, indent=2))
    print(f"Done in {out['seconds']}s! Exp A: {total_solved_a}/{total_targets_a} verified.")
    for row in exp_a:
        print(f"  S={row['S']:4d} M={row['M']:2d}: p_hat={row['p_hat']:.3f} {row['p_hat_ci95']}, steps/t={row['mean_steps_per_target']:5.1f}, R4.2={row['r42_ideal_per_target']:6.1f} ({row['online_speedup_vs_r42_ideal']}x online)")
    eb = out["exp_b"]
    print(f"Exp B (paired 30 batches, S=512, M=16, T_cap=1200):")
    print(f"  Even split:   {eb['even_solved_total']} solved ({eb['even_mean_per_batch']}/batch, pred {eb['even_pred_per_batch']}, avg steps {eb['even_mean_steps_per_batch']})")
    print(f"  Concentrated: {eb['conc_solved_total']} solved ({eb['conc_mean_per_batch']}/batch, pred {eb['conc_pred_per_batch']}, avg steps {eb['conc_mean_steps_per_batch']})")
    print(f"  Diff = +{eb['diff_conc_minus_even']} {eb['diff_ci95']}, Ratio = {eb['ratio_conc_over_even']}x {eb['ratio_ci95']}")


if __name__ == "__main__":
    main()
