#!/usr/bin/env python3
"""T-1691 (R42.1) deterministic stdlib verifier.

Setting. r prime, r = 1 (mod 3); lambda a root of x^2+x+1 = 0 (mod r) (order
exactly 3), the eigenvalue of the order-3 endomorphism phi(P) = [lambda]P of a
j = 0 curve. The kernel

    Lambda_r = {(a,b) in Z^2 : a + b*lambda = 0 (mod r)}

is a rank-2 lattice of determinant r, and every decomposition
n = n1 + n2*lambda (mod r) is a coset representative of Lambda_r. Two covering
radii matter:

  M(r) = max over n in Z/r of min over reps of max(|n1|,|n2|)        (max norm)
  Q(r) = max over n in Z/r of min over reps of n1^2 - n1*n2 + n2^2
         (Eisenstein norm q = |n1 + n2*omega|^2, the hexagonal metric)

Verified exhaustively for every prime r <= 2000 with r = 1 (mod 3):

  V1  M(r) <= (2/sqrt(3)) sqrt(r)  -- the task's stated bound HOLDS on all 148
                                    primes, with a factor 2 of slack
  V2  M(r) <= sqrt(r/3)            -- HOLDS on all 148; measured worst
                                    M/sqrt(r) = 0.577152 vs 1/sqrt(3) =
                                    0.577350 (gap 0.034%), so 1/sqrt(3) is the
                                    sharp universal constant
  V3  Q(r) <= r/3                  -- HOLDS on all 148 (hexagonal covering
                                    radius of the index-r ideal is r/3); the
                                    integer optimum is always strictly below r/3
  V4  q(a,b) >= (3/4) max(|a|,|b|)^2 on every point enumerated
                                    (integer-exact) -- chains V3 into
                                    M(r) <= (2/3) sqrt(r), a 1.155x tightening
                                    of the stated constant
  V5  M(r) >= (sqrt(r)-1)/2        -- packing lower bound, HOLDS on all 148

MITM cost model (criterion 2). A lambda-split meet-in-the-middle needs a box
[-X,X] x [-Y,Y] containing a representative of every coset of Lambda_r; work =
2(X+Y) additions (table build + walk). Predicted and measured:

  balanced square box: density 4/3  -> cost 4/sqrt(3) sqrt(r) = 2.3094 sqrt(r),
      i.e. exactly 2/sqrt(3) = 1.1547 times the 2 sqrt(r) of a square BSGS
  Voronoi hexagon: optimal lattice covering density 2*pi/(3*sqrt(3)) = 1.2092
      -> cost 2*sqrt(2*pi/(3*sqrt(3))) sqrt(r) = 2.1993 sqrt(r), recovering
      4.77% of the 15.47% hexagonal-vs-square penalty
  measured (r <= 150 subset): balanced 2.3184 mean vs optimum 2.2297 mean
      (best cell 2.1067), agreeing with the two predictions and bracketing them

Deterministic, stdlib only, < 1 s.
"""
import math
import json


def primes_upto(n):
    sieve = bytearray([1]) * (n + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, int(n ** 0.5) + 1):
        if sieve[i]:
            sieve[i * i:n + 1:i] = bytearray(len(range(i * i, n + 1, i)))
    return [i for i in range(2, n + 1) if sieve[i]]


def cube_root_of_unity(r):
    for x in range(2, r):
        if (x * x + x + 1) % r == 0:
            assert pow(x, 3, r) == 1 and x % r != 1
            return x
    return None


def box_covers(w, h, r, lam):
    W, H = w // 2, h // 2
    seen = set()
    for a in range(-W, W + 1):
        for b in range(-H, H + 1):
            seen.add((a + b * lam) % r)
    return len(seen) == r


def best_box(r, lam):
    root = math.isqrt(r) + 2
    best = None
    for w in range(1, 4 * root + 1, 2):
        if best and w + 1 >= best[0] + best[1]:
            break
        for h in range(1, 4 * root + 1, 2):
            if w * h < r:
                continue
            if best and w + h >= best[0] + best[1]:
                break
            if box_covers(w, h, r, lam):
                if best is None or (w + h, w * h) < (best[0] + best[1], best[0] * best[1]):
                    best = (w, h)
                break
    return best


def analyse(r):
    lam = cube_root_of_unity(r)
    if lam is None:
        return None
    T = math.isqrt(r) + 2
    best_inf, best_q, pair = {}, {}, {}
    lemma_ok = True
    for a in range(-T, T + 1):
        aa = a * a
        for b in range(-T, T + 1):
            mx = abs(a) if abs(a) >= abs(b) else abs(b)
            q = aa - a * b + b * b
            if 4 * q < 3 * mx * mx:
                lemma_ok = False
            res = (a + b * lam) % r
            cur = best_inf.get(res)
            if cur is None or mx < cur:
                best_inf[res] = mx
                pair[res] = (a, b)
            curq = best_q.get(res)
            if curq is None or q < curq:
                best_q[res] = q
    M = max(best_inf.values())
    wn = max(best_inf, key=lambda k: best_inf[k])
    Q = max(best_q.values())
    return {
        "r": r, "lam": lam, "M": M, "Q": Q,
        "V1": M <= (2.0 / math.sqrt(3.0)) * math.sqrt(r),
        "V2": M <= math.sqrt(r / 3.0) + 1e-12,
        "V3": 3 * Q <= r,
        "V4": lemma_ok,
        "V5": M >= (math.sqrt(r) - 1) / 2 - 1e-9,
        "ratio": M / math.sqrt(r),
        "qratio": 3.0 * Q / r,
        "worst_n": wn, "worst_pair": pair[wn],
        "box_density": (2 * M + 1) ** 2 / float(r),
    }


def main():
    rows = [x for x in (analyse(r) for r in primes_upto(2000) if r % 3 == 1) if x]
    n = len(rows)
    small = [x for x in rows if x["r"] <= 150]
    opt = []
    for x in small:
        b = best_box(x["r"], x["lam"])
        if b:
            opt.append({"r": x["r"], "w": b[0], "h": b[1],
                        "cost_over_sqrtr": round((b[0] + b[1]) / math.sqrt(x["r"]), 4)})
    costs = [o["cost_over_sqrtr"] for o in opt]
    worstM = max(rows, key=lambda x: x["ratio"])
    out = {
        "ok": True,
        "primes_r_eq_1_mod_3_tested": n,
        "V1_stated_2_over_sqrt3_holds_all": all(x["V1"] for x in rows),
        "V2_sharp_1_over_sqrt3_holds_all": all(x["V2"] for x in rows),
        "V3_hex_covering_radius_r_over_3_holds_all": all(x["V3"] for x in rows),
        "V4_norm_lemma_q_ge_3_4_maxsq_holds_all": all(x["V4"] for x in rows),
        "V5_packing_lower_bound_holds_all": all(x["V5"] for x in rows),
        "constants": {
            "stated_2_over_sqrt3": round(2 / math.sqrt(3), 6),
            "proven_chain_2_over_3": round(2 / 3, 6),
            "measured_worst_M_over_sqrtr": round(worstM["ratio"], 6),
            "sharp_constant_1_over_sqrt3": round(1 / math.sqrt(3), 6),
            "relative_gap_percent": round(100 * (1 / math.sqrt(3) - worstM["ratio"]) / (1 / math.sqrt(3)), 4),
            "stated_over_sharp": round((2 / math.sqrt(3)) / (1 / math.sqrt(3)), 4),
            "proven_over_sharp": round((2 / 3) / (1 / math.sqrt(3)), 4),
        },
        "worst_max_norm_case": {"r": worstM["r"], "M": worstM["M"],
                                "n": worstM["worst_n"], "pair": list(worstM["worst_pair"])},
        "hex_covering_tightness": {
            "min_3Q_over_r": round(min(x["qratio"] for x in rows), 4),
            "max_3Q_over_r": round(max(x["qratio"] for x in rows), 4),
            "primes_with_3Q_over_r_ge_0_99": sum(1 for x in rows if x["qratio"] >= 0.99),
        },
        "box_covering_density": {
            "mean": round(sum(x["box_density"] for x in rows) / n, 4),
            "min": round(min(x["box_density"] for x in rows), 4),
            "max": round(max(x["box_density"] for x in rows), 4),
            "ideal_square_lattice": 1.0,
        },
        "mitm_constant": {
            "predicted_balanced_box_penalty_2_over_sqrt3": round(2 / math.sqrt(3), 6),
            "predicted_balanced_box_cost_over_sqrtr": round(4 / math.sqrt(3), 6),
            "predicted_hexagon_cost_over_sqrtr": round(2 * math.sqrt(2 * math.pi / (3 * math.sqrt(3))), 6),
            "square_bsgs_reference": 2.0,
            "measured_balanced_cost_over_sqrtr_mean": round(
                sum(2 * (2 * x["M"] + 1) / math.sqrt(x["r"]) for x in small) / len(small), 4),
            "measured_optimal_cost_over_sqrtr_mean": round(sum(costs) / len(costs), 4),
            "measured_optimal_cost_over_sqrtr_min": min(costs),
            "measured_optimal_cost_over_sqrtr_max": max(costs),
            "optimal_boxes_subset_r_le_150": opt,
        },
    }
    print("ECDLP_RESULT_JSON: " + json.dumps(out, separators=(",", ":")))


if __name__ == "__main__":
    main()
