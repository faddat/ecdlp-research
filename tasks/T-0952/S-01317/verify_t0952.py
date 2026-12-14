import json
import math
import os
import random
import sys

BASE = os.path.dirname(os.path.abspath(__file__))

FAMILIES = ["gen_g2", "cm_g2", "cm_g6"]
S_VALS = [32, 64, 128, 256]
BITS_VALS = [24, 28, 32, 36]
MASK64 = (1 << 64) - 1


def is_prime(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n == p:
            return True
        if n % p == 0:
            return False
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if a >= n:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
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
    R = None
    A = P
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
    meds = []
    for _ in range(n_boot):
        sample = [vals[rng.randrange(n)] for _ in range(n)]
        meds.append(median(sample))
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

    cm_by_bits = {}
    gen_by_bits = {}

    # 1. Certify all 8 curves (4 CM j=0 + 4 general a=1)
    for cv in data["cm_curves"]:
        bits = cv["bits"]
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
        cm_by_bits[bits] = cv

    for cv in data["gen_curves"]:
        bits = cv["bits"]
        p, a, b, r = cv["p"], cv["a"], cv["b"], cv["r"]
        P = (cv["Px"], cv["Py"])
        assert a != 0 and b != 0 and is_prime(p)
        assert (4 * pow(a, 3, p) + 27 * b * b) % p != 0
        assert is_prime(r) and r != p and r.bit_length() == bits
        assert (P[1] * P[1] - (pow(P[0], 3, p) + a * P[0] + b)) % p == 0
        assert ec_mul(r, P, a, p) is None
        gen_by_bits[bits] = cv

    # 2. Verify ALL 2,400 discrete logarithms [found_n]P == Q in pure Python
    trials = data["trials"]
    assert len(trials) == 2400
    cells = {}
    verified = 0

    for row in trials:
        bits, fam, s, trial_idx, found_n, ops, waste_ops, trails, dp_stored, esc_ev, trap_ab = row
        ci = BITS_VALS.index(bits)
        si = S_VALS.index(s)
        fi = FAMILIES.index(fam)
        cv = gen_by_bits[bits] if fam == "gen_g2" else cm_by_bits[bits]
        seed = 9520001 + ci * 1000000 + si * 100000 + fi * 10000 + trial_idx * 1000003
        secret_n = 1 + (splitmix64_first(seed) % (cv["r"] - 2))
        P = (cv["Px"], cv["Py"])
        Q = ec_mul(secret_n, P, cv["a"], cv["p"])
        assert 0 < found_n < cv["r"]
        assert ec_mul(found_n, P, cv["a"], cv["p"]) == Q
        verified += 1
        cells.setdefault((bits, s, fam), []).append(row)

    assert verified == 2400

    # 3. Compute exact medians, bootstrap 95% CIs, and CM/gen ratios
    sqrt3 = math.sqrt(3.0)
    ratios_36_g6 = {}
    ratios_36_g2 = {}
    waste_36 = {}

    for bits in BITS_VALS:
        if show_table:
            print(f"\n=== k = {bits} (1/theta = {1 << cm_by_bits[bits]['dp_bits']}) ===")
        for s in S_VALS:
            c_map = {}
            w_map = {}
            med_map = {}
            ci_map = {}
            for fam in FAMILIES:
                rows = cells[(bits, s, fam)]
                assert len(rows) == 50
                cv = gen_by_bits[bits] if fam == "gen_g2" else cm_by_bits[bits]
                sr = math.sqrt(cv["r"])
                c_vals = [r[5] / sr for r in rows]
                c_map[fam] = c_vals
                med_map[fam] = median(c_vals)
                ci_map[fam] = bootstrap_ci_median(c_vals, seed=1000 + bits * 100 + s + FAMILIES.index(fam))
                w_map[fam] = sum(r[6] for r in rows) / sum(r[5] for r in rows)

            r_g2 = med_map["cm_g2"] / med_map["gen_g2"]
            r_g2_ci = bootstrap_ci_med_ratio(c_map["cm_g2"], c_map["gen_g2"], 1.0, seed=2000 + bits * 100 + s)
            r_g6_norm = sqrt3 * med_map["cm_g6"] / med_map["gen_g2"]
            r_g6_ci = bootstrap_ci_med_ratio(c_map["cm_g6"], c_map["gen_g2"], sqrt3, seed=3000 + bits * 100 + s)

            if bits == 36:
                ratios_36_g6[s] = round(r_g6_norm, 4)
                ratios_36_g2[s] = round(r_g2, 4)
                waste_36[s] = {fam: round(w_map[fam], 4) for fam in FAMILIES}

            if show_table:
                print(
                    f"  s={s:3d} | gen_g2={med_map['gen_g2']:.4f}[{ci_map['gen_g2'][0]:.4f},{ci_map['gen_g2'][1]:.4f}](w={w_map['gen_g2']:.3f}) "
                    f"| cm_g2={med_map['cm_g2']:.4f}[{ci_map['cm_g2'][0]:.4f},{ci_map['cm_g2'][1]:.4f}](w={w_map['cm_g2']:.3f}) "
                    f"| cm_g6={med_map['cm_g6']:.4f}[{ci_map['cm_g6'][0]:.4f},{ci_map['cm_g6'][1]:.4f}](w={w_map['cm_g6']:.3f}) "
                    f"| cm_g2/gen={r_g2:.4f}[{r_g2_ci[0]:.3f},{r_g2_ci[1]:.3f}] "
                    f"| sqrt3*cm_g6/gen={r_g6_norm:.4f}[{r_g6_ci[0]:.3f},{r_g6_ci[1]:.3f}]"
                )

    if show_table:
        print("\n=== Pooled across k in {24, 28, 32, 36} per table size s (200 solves/family/s) ===")
        for s in S_VALS:
            p_map = {}
            for fam in FAMILIES:
                vals = []
                for bits in BITS_VALS:
                    cv = gen_by_bits[bits] if fam == "gen_g2" else cm_by_bits[bits]
                    sr = math.sqrt(cv["r"])
                    vals.extend(r[5] / sr for r in cells[(bits, s, fam)])
                p_map[fam] = vals
            rg2 = median(p_map["cm_g2"]) / median(p_map["gen_g2"])
            rg2_ci = bootstrap_ci_med_ratio(p_map["cm_g2"], p_map["gen_g2"], 1.0, seed=4000 + s)
            rg6 = sqrt3 * median(p_map["cm_g6"]) / median(p_map["gen_g2"])
            rg6_ci = bootstrap_ci_med_ratio(p_map["cm_g6"], p_map["gen_g2"], sqrt3, seed=5000 + s)
            print(
                f"  s={s:3d} | med(gen_g2)={median(p_map['gen_g2']):.4f} | med(cm_g2)={median(p_map['cm_g2']):.4f} "
                f"| med(cm_g6)={median(p_map['cm_g6']):.4f} "
                f"| cm_g2/gen={rg2:.4f}[{rg2_ci[0]:.3f},{rg2_ci[1]:.3f}] "
                f"| sqrt3*cm_g6/gen={rg6:.4f}[{rg6_ci[0]:.3f},{rg6_ci[1]:.3f}]"
            )

    in_band_128 = 0.85 <= ratios_36_g6[128] <= 1.15 and 0.85 <= ratios_36_g2[128] <= 1.15
    in_band_256 = 0.85 <= ratios_36_g6[256] <= 1.15 and 0.85 <= ratios_36_g2[256] <= 1.15

    out = {
        "ok": True,
        "curves_certified": 8,
        "total_solves_verified": verified,
        "ratio_36b_g6_s32": ratios_36_g6[32],
        "ratio_36b_g6_s64": ratios_36_g6[64],
        "ratio_36b_g6_s128": ratios_36_g6[128],
        "ratio_36b_g6_s256": ratios_36_g6[256],
        "ratio_36b_g2_s128": ratios_36_g2[128],
        "ratio_36b_g2_s256": ratios_36_g2[256],
        "waste_36b_gen_s32": waste_36[32]["gen_g2"],
        "waste_36b_gen_s256": waste_36[256]["gen_g2"],
        "s128_and_s256_in_band_36b": bool(in_band_128 and in_band_256),
    }
    print(json.dumps(out))


if __name__ == "__main__":
    main()
