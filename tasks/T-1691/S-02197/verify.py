#!/usr/bin/env python3
"""T-1691 corrected verifier: phi-decomposition bound, exhaustive r<=2000.
Stdlib only, deterministic. For each prime r=3 or r=1 (mod 3) and each root
lam of lam^2+lam+1=0 (mod r), enumerate representatives (a,b) in a box
strictly larger than the proven bounds, record for every n mod r the minimum
Eisenstein norm N(a,b)=a^2-ab+b^2 and the minimum possible max(|a|,|b|)=M,
and check with exact integer arithmetic:
  3*N_min <= r     (covering-radius / norm bound N <= r/3)
  3*M^2   <= r     (sharp coordinate bound |n_i| <= sqrt(r/3))
  3*M^2   <= 4*r   (the task's stated bound |n_i| <= (2/sqrt(3))*sqrt(r))
Also exact square-BSGS coverage counts at sample r (MITM ratio 1 baseline).
ok is computed from the checks, never hard-coded.
"""
import json, math

def primes(N):
    s = bytearray(b"\x01") * (N + 1)
    s[0:2] = b"\x00\x00"
    for i in range(2, int(N ** 0.5) + 1):
        if s[i]:
            s[i*i::i] = b"\x00" * len(s[i*i::i])
    return [i for i in range(N + 1) if s[i]]

def main():
    checks = []
    admissible_1mod3 = []
    triples = 0
    worst_norm_frac = (0, 1)       # max of 3*N_min/r, r>3
    worst_coord_sq_frac = (0, 1)   # max of M^2/r, r>3
    worst = {}
    for r in primes(2000):
        if r != 3 and r % 3 != 1:
            continue
        if r % 3 == 1:
            admissible_1mod3.append(r)
        lams = [x for x in range(r) if (x * x + x + 1) % r == 0]
        checks.append(len(lams) == (1 if r == 3 else 2))
        B = math.isqrt(r) + 2  # search box safely contains both optima
        for lam in lams:
            best_norm = {}
            best_coord = {}
            for a in range(-B, B + 1):
                for b in range(-B, B + 1):
                    n = (a + b * lam) % r
                    norm = a * a - a * b + b * b
                    if n not in best_norm or norm < best_norm[n][0]:
                        best_norm[n] = (norm, a, b)
                    c = max(abs(a), abs(b))
                    if n not in best_coord or c < best_coord[n]:
                        best_coord[n] = c
            checks.append(len(best_norm) == r and len(best_coord) == r)
            triples += r
            for n in range(r):
                norm, a, b = best_norm[n]
                M = best_coord[n]
                checks.append((a + b * lam) % r == n)
                checks.append(3 * norm <= r)
                checks.append(3 * M * M <= r)
                checks.append(3 * M * M <= 4 * r)
                if r > 3:
                    if 3 * norm * worst_norm_frac[1] > worst_norm_frac[0] * r:
                        worst_norm_frac = (3 * norm, r)
                        worst["norm_r_gt_3"] = [r, lam, n, a, b, norm]
                    if M * M * worst_coord_sq_frac[1] > worst_coord_sq_frac[0] * r:
                        worst_coord_sq_frac = (M * M, r)
                        worst["coord_r_gt_3"] = [r, lam, n, M]
    # Exact square-BSGS coverage at sample admissible r: A=[0,m), B=m*[0,m)
    bsgs = {}
    for r in (7, 13, 97, 1999):
        m = math.isqrt(r)
        if m * m < r:
            m += 1
        covered = {(a + m * b) % r for a in range(m) for b in range(m)}
        # every residue 0..r-1 is a+m*b with a,b<m as integers, hence mod r
        checks.append(all(n in covered for n in range(r)))
        bsgs[str(r)] = {"m": m, "baby_plus_giant": 2 * m,
                        "coeff_over_sqrt_r": round(2 * m / math.sqrt(r), 6)}
    ok = all(checks) and len(checks) > 0
    out = {
        "task": "T-1691",
        "ok": ok,
        "checks_run": len(checks),
        "admissible_r_1mod3_count": len(admissible_1mod3),
        "admissible_r_max": max(admissible_1mod3),
        "includes_r3_separately": True,
        "triples_checked": triples,
        "worst_3norm_over_r_gt_3": round(worst_norm_frac[0] / worst_norm_frac[1], 6),
        "worst_coord_over_sqrt_r_gt_3": round(
            math.sqrt(worst_coord_sq_frac[0] / worst_coord_sq_frac[1]), 6),
        "worst_cases": worst,
        "bound_norm": "N <= r/3",
        "bound_coord_sharp": "|n_i| <= sqrt(r/3)",
        "bound_coord_stated": "|n_i| <= (2/sqrt(3))*sqrt(r)",
        "square_bsgs_exact_samples": bsgs,
        "constants": {
            "square_bsgs_total_coeff": 2.0,
            "hexagonal_mitm_total_coeff": 2.0,
            "hexagonal_vs_square_ratio": 1.0,
            "coord_box_projection_ratio_artefact": round(2 / math.sqrt(3), 6),
            "unit_class_counting_lower_ratio_only": round(1 / math.sqrt(6), 6),
        },
    }
    print(json.dumps(out, indent=1))
    print("ECDLP_RESULT_JSON: " + json.dumps(out))
    if not ok:
        raise SystemExit(1)

if __name__ == "__main__":
    main()
