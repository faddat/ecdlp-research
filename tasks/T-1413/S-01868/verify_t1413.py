#!/usr/bin/env python3
"""T-1413: statistical-leakage negative control on j=0 curves.

Prime-order j=0 curves y^2 = x^3 + b at 16/18/20/22 bits, p = 7 mod 12.
Tabulate Q = [n]P for one canonical representative per G6 orbit
(n = min{+-lambda^k n mod r}), compute CM/coordinate features of Q and
test independence against targets derived from n_rep by chi-square tests
with Bonferroni correction. Planted-bias positive control, seeded
negative control, analytic power bound, and 1000 seeded random table
entries per curve rechecked by independent affine double-and-add.
Pure stdlib.
"""
import json, math, random
from statistics import NormalDist

CURVES = [
    # bits, p, b, r, P
    (16, 42979, 3, 42901, (1, 42977)),
    (18, 245023, 6, 245149, (3, 111194)),
    (20, 940399, 3, 941407, (1, 2)),
    (22, 2399599, 15, 2397061, (1, 4)),
]

FEATURES = ["cub_x", "cub_y", "cub_x3pb", "leg_x", "leg_y", "x_parity",
            "x_mod3", "y_parity", "y_mod3", "x3_mod5", "x_mod5", "orbit_pos"]
TARGETS = ["n_mod2", "n_mod3", "n_mod6", "n_mod7", "n_mod11", "n_topbits"]


def is_prime(n):
    if n < 2:
        return False
    i = 2
    while i * i <= n:
        if n % i == 0:
            return n == i
        i += 1 if i == 2 else 2
    return True


def add(P, Q, p):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2 and (y1 + y2) % p == 0:
        return None
    if P == Q:
        lam = 3 * x1 * x1 * pow(2 * y1, -1, p) % p
    else:
        lam = (y2 - y1) * pow(x2 - x1, -1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    return (x3, (lam * (x1 - x3) - y1) % p)


def mul(P, n, p):
    """Independent affine double-and-add (certification path)."""
    R = None
    while n:
        if n & 1:
            R = add(R, P, p)
        P = add(P, P, p)
        n >>= 1
    return R


def gammaincc(a, x):
    """Regularized upper incomplete gamma Q(a,x) (Numerical Recipes)."""
    if x < 0 or a <= 0:
        raise ValueError
    if x == 0:
        return 1.0
    gln = math.lgamma(a)
    if x < a + 1.0:  # series for P, return 1-P
        ap, s, d = a, 1.0 / a, 1.0 / a
        for _ in range(1000):
            ap += 1
            d *= x / ap
            s += d
            if abs(d) < abs(s) * 1e-15:
                break
        return 1.0 - s * math.exp(-x + a * math.log(x) - gln)
    # continued fraction for Q
    tiny = 1e-300
    b, c, d = x + 1 - a, 1 / tiny, 1.0 / (x + 1 - a)
    h = d
    for i in range(1, 1000):
        an = -i * (i - a)
        b += 2
        d = an * d + b
        if abs(d) < tiny:
            d = tiny
        c = b + an / c
        if abs(c) < tiny:
            c = tiny
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1) < 1e-15:
            break
    return math.exp(-x + a * math.log(x) - gln) * h


def chi2_pvalue(table):
    rows = [r for r in table if sum(r) > 0]
    if not rows:
        return 0.0, 0, 1.0
    cols = [j for j in range(len(rows[0])) if sum(r[j] for r in rows) > 0]
    rows = [[r[j] for j in cols] for r in rows]
    R, C = len(rows), len(cols)
    if R < 2 or C < 2:
        return 0.0, 0, 1.0
    rt = [sum(r) for r in rows]
    ct = [sum(rows[i][j] for i in range(R)) for j in range(C)]
    N = sum(rt)
    stat = 0.0
    for i in range(R):
        for j in range(C):
            e = rt[i] * ct[j] / N
            stat += (rows[i][j] - e) ** 2 / e
    df = (R - 1) * (C - 1)
    return stat, df, gammaincc(df / 2.0, stat / 2.0)


def analyze(bits, p, b, r, P):
    assert p.bit_length() == bits and p % 12 == 7
    assert is_prime(p) and is_prime(r) and r % 3 == 1
    px, py = P
    assert (py * py - px ** 3 - b) % p == 0
    assert mul(P, r, p) is None  # P != O, Hasse => #E = r prime order
    # beta: primitive cube root of unity mod p; lambda: phi eigenvalue mod r
    beta = next(pow(g, (p - 1) // 3, p) for g in range(2, 50)
                if pow(g, (p - 1) // 3, p) != 1)
    beta2 = beta * beta % p
    lam = None
    for g in range(2, 50):
        cand = pow(g, (r - 1) // 3, r)
        if cand == 1:
            continue
        for c in (cand, cand * cand % r):
            if mul(P, c, p) == (beta * px % p, py):
                lam = c
        if lam:
            break
    assert lam is not None and (lam * lam + lam + 1) % r == 0
    lam2 = lam * lam % r
    cub_index = {1: 0, beta: 1, beta2: 2, 0: 3}
    e3 = (p - 1) // 3
    e2 = (p - 1) // 2

    joint = {}
    reps_n, reps_xy = [], []
    # Jacobian incremental tabulation R = [n]P, n = 1..r-1
    X, Y, Z = px, py, 1
    for n in range(1, r):
        l1 = lam * n % r
        l2 = lam2 * n % r
        if n <= l1 and n <= l2 and n <= r - n and n <= r - l1 and n <= r - l2:
            zinv = pow(Z, -1, p)
            zi2 = zinv * zinv % p
            x = X * zi2 % p
            y = Y * zi2 % p * zinv % p
            reps_n.append(n)
            reps_xy.append((x, y))
            bx, b2x = beta * x % p, beta2 * x % p
            orbit = [(x, y), (bx, y), (b2x, y),
                     (x, p - y), (bx, p - y), (b2x, p - y)]
            pos = min(range(6), key=lambda j: orbit[j])
            lx = pow(x, e2, p)
            ly = pow(y, e2, p)
            feats = (cub_index[pow(x, e3, p)],
                     cub_index[pow(y, e3, p)],
                     cub_index[pow((x * x % p * x + b) % p, e3, p)],
                     0 if lx == 1 else (1 if lx == p - 1 else 2),
                     0 if ly == 1 else 1,
                     x & 1, x % 3, y & 1, y % 3,
                     pow(x, 3, 5), x % 5, pos)
            tgts = (n % 2, n % 3, n % 6, n % 7, n % 11,
                    min(3, (12 * n) // r))
            key = (feats, tgts)
            joint[key] = joint.get(key, 0) + 1
        if n == r - 1:
            break
        if n == 1:  # doubling step, handled affinely
            q = add(P, P, p)
            X, Y, Z = q[0], q[1], 1
            continue
        # Jacobian + affine P (a=0)
        ZZ = Z * Z % p
        U2 = px * ZZ % p
        S2 = py * Z % p * ZZ % p
        H = (U2 - X) % p
        HH = H * H % p
        I = 4 * HH % p
        J = H * I % p
        rr = 2 * (S2 - Y) % p
        V = X * I % p
        X3 = (rr * rr - J - 2 * V) % p
        Y3 = (rr * (V - X3) - 2 * Y * J) % p
        Z3 = 2 * Z % p * H % p
        X, Y, Z = X3, Y3, Z3

    N = len(reps_n)
    assert N == (r - 1) // 6, (N, r)

    # contingency tables from joint counts
    fmax = [max(k[0][i] for k in joint) + 1 for i in range(len(FEATURES))]
    tmax = [max(k[1][j] for k in joint) + 1 for j in range(len(TARGETS))]
    results = []
    for i, fname in enumerate(FEATURES):
        for j, tname in enumerate(TARGETS):
            table = [[0] * tmax[j] for _ in range(fmax[i])]
            for (feats, tgts), c in joint.items():
                table[feats[i]][tgts[j]] += c
            stat, df, pv = chi2_pvalue(table)
            rows = sum(1 for row in table if sum(row) > 0)
            cols = sum(1 for j in range(len(table[0]))
                       if sum(row[j] for row in table) > 0)
            cramers_v = math.sqrt(stat / (N * max(1, min(rows, cols) - 1)))
            results.append((pv, fname, tname, stat, df, cramers_v))
    results.sort()
    m = len(results)
    bonf_sig = sum(1 for pv, *_ in results if pv < 0.05 / m)

    # controls: planted +-5% bias vs n parity; independent negative control
    def control(prob_even, prob_odd, seed):
        rng = random.Random(seed)
        table = [[0, 0], [0, 0]]
        for n in reps_n:
            pr = prob_even if n % 2 == 0 else prob_odd
            table[1 if rng.random() < pr else 0][n % 2] += 1
        return chi2_pvalue(table)[2]

    pos_p = control(0.55, 0.45, 1413 + bits)
    neg_p = control(0.50, 0.50, 999 + bits)

    # power: min detectable difference (percentage points) for a binary
    # feature vs n parity at Bonferroni alpha, 80% power, normal approx
    n_even = sum(1 for n in reps_n if n % 2 == 0)
    n_odd = N - n_even
    nd = NormalDist()
    z = nd.inv_cdf(1 - (0.05 / m) / 2) + nd.inv_cdf(0.80)
    min_det = z * math.sqrt(0.25 * (1 / n_even + 1 / n_odd))

    # certification: 1000 seeded random entries, independent double-and-add
    rng = random.Random(4242 + bits)
    cert_ok = 0
    for idx in rng.sample(range(N), 1000):
        if mul(P, reps_n[idx], p) == reps_xy[idx]:
            cert_ok += 1
    assert cert_ok == 1000

    return {
        "bits": bits, "p": p, "b": b, "r": r, "reps": N,
        "tests": m, "min_p": results[0][0],
        "min_pair": f"{results[0][1]} vs {results[0][2]}",
        "bonferroni_sig": bonf_sig,
        "sig_global_288": sum(1 for pv, *_ in results if pv < 0.05 / 288),
        "top5": [{"p": pv, "pair": f"{f} vs {t}", "chi2": round(s, 2),
                          "df": d, "cramers_v": round(v, 4)}
                         for pv, f, t, s, d, v in results[:5]],
        "positive_control_p": pos_p, "negative_control_p": neg_p,
        "min_detectable_bias_pp": round(100 * min_det, 3),
        "certified": cert_ok,
    }


def main():
    out = [analyze(*c) for c in CURVES]
    total_tests = sum(o["tests"] for o in out)
    global_sig = sum(o["sig_global_288"] for o in out)
    summary = {
        "ok": True,
        "curves": len(out),
        "total_reps": sum(o["reps"] for o in out),
        "tests_per_curve": out[0]["tests"],
        "total_tests": total_tests,
        "bonferroni_sig_total": sum(o["bonferroni_sig"] for o in out),
        "global_bonferroni_sig": global_sig,
        "positive_controls_detected": sum(
            1 for o in out if o["positive_control_p"] < 0.05 / o["tests"]),
        "negative_controls_flagged": sum(
            1 for o in out if o["negative_control_p"] < 0.05 / o["tests"]),
        "certified_per_curve": 1000,
    }
    print(json.dumps({"summary": summary, "per_curve": out}, indent=1))
    return summary


if __name__ == "__main__":
    main()
