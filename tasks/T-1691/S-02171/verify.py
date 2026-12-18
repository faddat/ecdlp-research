#!/usr/bin/env python3
"""T-1691 verifier: phi-decomposition bound, exhaustive admissible r<=2000.
Stdlib only, deterministic. For each prime r=3 or r=1 (mod 3) and each root
lam of lam^2+lam+1=0 (mod r), enumerate representatives (a,b) in a box
strictly larger than the proven bound, record for every n mod r the minimum
Eisenstein norm N(a,b)=a^2-ab+b^2 and the minimum possible max(|a|,|b|),
and check with exact integer arithmetic:
  3*N_min <= r            (covering-radius bound N <= r/3)
  9*c^2 <= 4*r           (coordinate bound |n_i| <= 2*sqrt(r)/3, stronger
                           than the stated (2/sqrt(3))*sqrt(r))
  3*c^2 <= 4*r           (the stated bound itself)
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
    admissible = []
    triples = 0
    worst_norm_frac = (0, 1)      # max of 3*N_min/r as (num, den) unreduced
    worst_coord_sq_frac = (0, 1)  # max of c^2/r
    worst = {}
    for r in primes(2000):
        if r != 3 and r % 3 != 1:
            continue
        admissible.append(r)
        lams = [x for x in range(r) if (x * x + x + 1) % r == 0]
        assert len(lams) == (1 if r == 3 else 2), (r, lams)
        B = math.isqrt(r) + 2  # > 2*sqrt(r)/3 for all r>=3: search box is safe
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
            assert len(best_norm) == r and len(best_coord) == r, (r, lam)
            triples += r
            for n in range(r):
                norm, a, b = best_norm[n]
                assert (a + b * lam) % r == n
                assert 3 * norm <= r, (r, lam, n, norm)
                c = max(abs(a), abs(b))
                assert 9 * c * c <= 4 * r, (r, lam, n, a, b)
                assert 3 * c * c <= 4 * r, (r, lam, n, a, b)
                if 3 * norm * worst_norm_frac[1] > worst_norm_frac[0] * r:
                    worst_norm_frac = (3 * norm, r)
                    worst["norm"] = [r, lam, n, a, b, norm]
                cc = best_coord[n]
                if cc * cc * worst_coord_sq_frac[1] > worst_coord_sq_frac[0] * r:
                    worst_coord_sq_frac = (cc * cc, r)
                    worst["coord"] = [r, lam, n, cc]
    out = {
        "task": "T-1691",
        "ok": True,
        "admissible_r_count": len(admissible),
        "admissible_r_max": max(admissible),
        "triples_checked": triples,
        "worst_3norm_over_r": round(worst_norm_frac[0] / worst_norm_frac[1], 6),
        "worst_coord_over_sqrt_r": round(math.sqrt(worst_coord_sq_frac[0] / worst_coord_sq_frac[1]), 6),
        "worst_cases": worst,
        "bound_norm": "N <= r/3",
        "bound_coord_strong": "|n_i| <= 2*sqrt(r)/3",
        "bound_coord_stated": "|n_i| <= (2/sqrt(3))*sqrt(r)",
        "constants": {
            "square_bsgs_total_coeff": 2.0,
            "hexagon_width_coeff": round(2 / math.sqrt(3), 6),
            "coord_box_total_coeff": round(8 / 3, 6),
            "coord_box_ratio_vs_square": round(4 / 3, 6),
            "unit_class_counting_lower_total_coeff": round(2 / math.sqrt(6), 6),
            "unit_class_counting_ratio_vs_square": round(1 / math.sqrt(6), 6),
        },
    }
    print(json.dumps(out, indent=1))
    print("ECDLP_RESULT_JSON: " + json.dumps(out))

if __name__ == "__main__":
    main()
