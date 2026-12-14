import json
import math
import os
import random
import sys

BASE = os.path.dirname(os.path.abspath(__file__))

FAMILIES = ["gen_g2", "cm_g2", "cm_g6"]
S_VALS = [32, 64, 128, 256]
BITS_VALS = [28, 32, 36]
MASK64 = (1 << 64) - 1


def is_prime(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n == p:
            return True
        if n % p == 0:
            return False
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if a >= n:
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


def ec_add(P, Q, a, p):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        lam = ((3 * x1 * x1 + a) * pow(2 * y1, -1, p)) % p
    else:
        lam = ((y2 - y1) * pow(x2 - x1, -1, p)) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def ec_mul(k, P, a, p):
    R, A = None, P
    while k > 0:
        if k & 1:
            R = ec_add(R, A, a, p)
        A = ec_add(A, A, a, p)
        k >>= 1
    return R


def splitmix64_first(seed):
    z = (seed + 0x9E3779B97F4A7C15) & MASK64
    z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & MASK64
    z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & MASK64
    return (z ^ (z >> 31)) & MASK64


def median(vals):
    s = sorted(vals)
    n = len(s)
    return 0.5 * (s[n // 2 - 1] + s[n // 2]) if n % 2 == 0 else s[n // 2]


def bootstrap_ci_median(vals, n_boot=1000, seed=42):
    rng = random.Random(seed)
    n = len(vals)
    meds = [median([vals[rng.randrange(n)] for _ in range(n)]) for _ in range(n_boot)]
    meds.sort()
    return meds[int(0.025 * n_boot)], meds[int(0.975 * n_boot)]


def bootstrap_ci_med_ratio(num_vals, den_vals, scale=1.0, n_boot=1000, seed=43):
    rng = random.Random(seed)
    n1, n2 = len(num_vals), len(den_vals)
    ratios = []
    for _ in range(n_boot):
        m1 = median([num_vals[rng.randrange(n1)] for _ in range(n1)])
        m2 = median([den_vals[rng.randrange(n2)] for _ in range(n2)])
        ratios.append(scale * m1 / m2)
    ratios.sort()
    return ratios[int(0.025 * n_boot)], ratios[int(0.975 * n_boot)]


def main():
    show_table = "--summary" in sys.argv
    with open(os.path.join(BASE, "results_t0952.json")) as f:
        data = json.load(f)

    cm_map = {}
    gen_map = {}

    # 1. Certify all 12 curves (6 CM j=0 + 6 general a=1)
    for cv in data["cm_curves"]:
        bits, idx = cv["bits"], cv["idx"]
        p, a, b, r = cv["p"], cv["a"], cv["b"], cv["r"]
        beta, lam = cv["beta"], cv["lam"]
        P = (cv["Px"], cv["Py"])
        assert a == 0 and p % 3 == 1 and is_prime(p)
        assert is_prime(r) and r != p and r.bit_length() == bits
        assert (P[1] * P[1] - (pow(P[0], 3, p) + b)) % p == 0
        assert ec_mul(r, P, 0, p) is None
        assert beta != 1 and (beta * beta + beta + 1) % p == 0
        assert (lam * lam + lam + 1) % r == 0
        assert ec_mul(lam, P, 0, p) == ((beta * P[0]) % p, P[1])
        cm_map[(bits, idx)] = cv

    for cv in data["gen_curves"]:
        bits, idx = cv["bits"], cv["idx"]
        p, a, b, r = cv["p"], cv["a"], cv["b"], cv["r"]
        P = (cv["Px"], cv["Py"])
        assert a != 0 and b != 0 and is_prime(p)
        assert (4 * pow(a, 3, p) + 27 * b * b) % p != 0
        assert is_prime(r) and r != p and r.bit_length() == bits
        assert (P[1] * P[1] - (pow(P[0], 3, p) + a * P[0] + b)) % p == 0
        assert ec_mul(r, P, a, p) is None
        gen_map[(bits, idx)] = cv

    # 2. Verify ALL 3,600 discrete logarithms [found_n]P == Q in pure Python
    trials = data["trials"]
    assert len(trials) == 3600
    cells = {}
    per_curve = {}
    verified = 0

    for row in trials:
        bits, cidx, fam, s, trial_idx, found_n, ops, waste_ops, trails, dp_stored, esc_ev, trap_ab = row
        ci = BITS_VALS.index(bits) * 2 + cidx
        si = S_VALS.index(s)
        fi = FAMILIES.index(fam)
        cv = gen_map[(bits, cidx)] if fam == "gen_g2" else cm_map[(bits, cidx)]
        seed = 9522001 + ci * 1000000 + si * 100000 + fi * 10000 + trial_idx * 1000003
        secret_n = 1 + (splitmix64_first(seed) % (cv["r"] - 2))
        P = (cv["Px"], cv["Py"])
        Q = ec_mul(secret_n, P, cv["a"], cv["p"])
        assert 0 < found_n < cv["r"]
        assert ec_mul(found_n, P, cv["a"], cv["p"]) == Q
        verified += 1
        c_norm = ops / math.sqrt(cv["r"])
        cells.setdefault((bits, s, fam), []).append((c_norm, ops, waste_ops))
        per_curve.setdefault((bits, cidx, s, fam), []).append(c_norm)

    assert verified == 3600

    sqrt3 = math.sqrt(3.0)
    r36_g6 = {}
    r36_g2 = {}
    pooled_g6 = {}
    pooled_g2 = {}

    for bits in BITS_VALS:
        if show_table:
            print(f"\n=== k = {bits} (2 curves/family x 50 solves = 100 solves/cell) ===")
        for s in S_VALS:
            c_map = {}
            w_map = {}
            med_map = {}
            ci_map = {}
            spread_map = {}
            for fam in FAMILIES:
                rows = cells[(bits, s, fam)]
                assert len(rows) == 100
                c_vals = [x[0] for x in rows]
                c_map[fam] = c_vals
                med_map[fam] = median(c_vals)
                ci_map[fam] = bootstrap_ci_median(c_vals, seed=1000 + bits * 100 + s + FAMILIES.index(fam))
                w_map[fam] = sum(x[2] for x in rows) / sum(x[1] for x in rows)
                m0 = median(per_curve[(bits, 0, s, fam)])
                m1 = median(per_curve[(bits, 1, s, fam)])
                spread_map[fam] = (m0, m1)

            rg2 = med_map["cm_g2"] / med_map["gen_g2"]
            rg2_ci = bootstrap_ci_med_ratio(c_map["cm_g2"], c_map["gen_g2"], 1.0, seed=2000 + bits * 100 + s)
            rg6 = sqrt3 * med_map["cm_g6"] / med_map["gen_g2"]
            rg6_ci = bootstrap_ci_med_ratio(c_map["cm_g6"], c_map["gen_g2"], sqrt3, seed=3000 + bits * 100 + s)

            if bits == 36:
                r36_g6[s] = (round(rg6, 4), round(rg6_ci[0], 4), round(rg6_ci[1], 4))
                r36_g2[s] = (round(rg2, 4), round(rg2_ci[0], 4), round(rg2_ci[1], 4))

            if show_table:
                print(
                    f"  s={s:3d} | gen_g2={med_map['gen_g2']:.4f}[{ci_map['gen_g2'][0]:.3f},{ci_map['gen_g2'][1]:.3f}]"
                    f"({spread_map['gen_g2'][0]:.3f}/{spread_map['gen_g2'][1]:.3f},w={w_map['gen_g2']:.3f}) "
                    f"| cm_g2={med_map['cm_g2']:.4f}[{ci_map['cm_g2'][0]:.3f},{ci_map['cm_g2'][1]:.3f}]"
                    f"({spread_map['cm_g2'][0]:.3f}/{spread_map['cm_g2'][1]:.3f},w={w_map['cm_g2']:.3f}) "
                    f"| cm_g6={med_map['cm_g6']:.4f}[{ci_map['cm_g6'][0]:.3f},{ci_map['cm_g6'][1]:.3f}]"
                    f"({spread_map['cm_g6'][0]:.3f}/{spread_map['cm_g6'][1]:.3f},w={w_map['cm_g6']:.3f}) "
                    f"| cm_g2/gen={rg2:.4f}[{rg2_ci[0]:.3f},{rg2_ci[1]:.3f}] "
                    f"| sqrt3*cm_g6/gen={rg6:.4f}[{rg6_ci[0]:.3f},{rg6_ci[1]:.3f}]"
                )

    if show_table:
        print("\n=== Pooled across k in {28, 32, 36} (6 curves x 50 = 300 solves/family/s) ===")
    for s in S_VALS:
        p_map = {}
        for fam in FAMILIES:
            vals = []
            for bits in BITS_VALS:
                vals.extend(x[0] for x in cells[(bits, s, fam)])
            p_map[fam] = vals
        rg2 = median(p_map["cm_g2"]) / median(p_map["gen_g2"])
        rg2_ci = bootstrap_ci_med_ratio(p_map["cm_g2"], p_map["gen_g2"], 1.0, seed=4000 + s)
        rg6 = sqrt3 * median(p_map["cm_g6"]) / median(p_map["gen_g2"])
        rg6_ci = bootstrap_ci_med_ratio(p_map["cm_g6"], p_map["gen_g2"], sqrt3, seed=5000 + s)
        pooled_g2[s] = (round(rg2, 4), round(rg2_ci[0], 4), round(rg2_ci[1], 4))
        pooled_g6[s] = (round(rg6, 4), round(rg6_ci[0], 4), round(rg6_ci[1], 4))
        if show_table:
            print(
                f"  s={s:3d} | med(gen_g2)={median(p_map['gen_g2']):.4f} | med(cm_g2)={median(p_map['cm_g2']):.4f} "
                f"| med(cm_g6)={median(p_map['cm_g6']):.4f} "
                f"| cm_g2/gen={rg2:.4f}[{rg2_ci[0]:.3f},{rg2_ci[1]:.3f}] "
                f"| sqrt3*cm_g6/gen={rg6:.4f}[{rg6_ci[0]:.3f},{rg6_ci[1]:.3f}]"
            )

    out = {
        "ok": True,
        "curves_certified": 12,
        "total_solves_verified": verified,
        "ratio_36b_g6_s32": r36_g6[32][0],
        "ratio_36b_g6_s64": r36_g6[64][0],
        "ratio_36b_g6_s128": r36_g6[128][0],
        "ratio_36b_g6_s256": r36_g6[256][0],
        "pooled_g6_s32": pooled_g6[32][0],
        "pooled_g6_s128": pooled_g6[128][0],
        "pooled_g6_s256": pooled_g6[256][0],
        "pooled_g2_s128": pooled_g2[128][0],
        "pooled_g2_s256": pooled_g2[256][0],
    }
    print(json.dumps(out))


if __name__ == "__main__":
    main()
