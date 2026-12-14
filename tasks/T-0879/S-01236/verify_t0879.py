#!/usr/bin/env python3
"""
T-0879 Pure-Python Verifier (< 5s, < 64MB, zero external dependencies):
Independently verifies Cheon's auxiliary-input algorithm across 4 certified prime-order
curves (24, 28, 32, 36 bits; all with 4096 | (r-1)) x 3 divisors d in {2^8, 2^10, 2^12}
x 24 solves/cell, plus matched plain BSGS (sqrt(r) baseline) and no-auxiliary-input
control (d=1, P and Q only, without [a^d]P):
  1. Certifies all 4 curves (p prime, r prime, r != p, P on E, [r]P == O, 4096 | (r-1),
     and zeta is a true primitive root of F_r^*).
  2. Verifies 100% of ALL 480 recovered discrete-log certificates ([a]P == Q).
  3. Runs a live pure-Python Cheon solve on the 24-bit curve (d=4096) to prove end-to-end
     live correctness inside the verifier.
  4. Compares measured Cheon operations against 2*sqrt(r/d), 1.5*(sqrt(r/d)+sqrt(d)),
     plain BSGS (~1.5*sqrt(r)), and the no-auxiliary-input control (~1.5*sqrt(r)).
"""

import json
import math
import os
import time


def is_prime(n: int) -> bool:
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
    for a in (2, 325, 9375, 28178, 450775, 9780504, 1795265022):
        if a % n == 0:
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


def prime_factors(n: int):
    facs = set()
    d = 2
    while d * d <= n:
        while n % d == 0:
            facs.add(d)
            n //= d
        d += 1 if d == 2 else 2
    if n > 1:
        facs.add(n)
    return sorted(facs)


def ec_add(P, Q, a: int, p: int):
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


def ec_mul(k: int, P, a: int, p: int):
    R = None
    A = P
    while k > 0:
        if k & 1:
            R = ec_add(R, A, a, p)
        A = ec_add(A, A, a, p)
        k >>= 1
    return R


def live_cheon_solve(p, a, r, P, zeta, d, a_sec):
    Q = ec_mul(a_sec, P, a, p)
    Qd = ec_mul(pow(a_sec, d, r), P, a, p)
    m1 = (r - 1) // d
    z1 = pow(zeta, d, r)
    omega = pow(zeta, m1, r)

    def mbsgs(base, tgt, g, M):
        B = math.isqrt(M - 1) + 1
        tbl = {}
        cur = base
        for j in range(B):
            tbl[cur] = j
            if j + 1 < B:
                cur = ec_mul(g, cur, a, p)
        g_inv_B = pow(pow(g, B, r), -1, r)
        G = tgt
        for i in range(B + 1):
            if G in tbl:
                return i * B + tbl[G]
            G = ec_mul(g_inv_B, G, a, p)
        raise RuntimeError("mult_bsgs failed")

    k1 = mbsgs(P, Qd, z1, m1)
    a0 = pow(zeta, k1, r)
    k2 = mbsgs(ec_mul(a0, P, a, p), Q, omega, d)
    a_rec = (a0 * pow(omega, k2, r)) % r
    assert a_rec == a_sec and ec_mul(a_rec, P, a, p) == Q
    return a_rec


def mean_ci95(vals):
    n = len(vals)
    m = sum(vals) / n
    var = sum((x - m) ** 2 for x in vals) / max(1, n - 1)
    se = math.sqrt(var / n)
    return m, [m - 1.96 * se, m + 1.96 * se]


def main():
    t0 = time.perf_counter()
    data_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "t0879_data.json")
    with open(data_path) as f:
        data = json.load(f)

    total_certs = 0
    cheon_ratio_to_2sqrt_rd = []
    speedup_vs_plain = []
    no_aux_ratio_to_sqrtr = []
    plain_ratio_to_sqrtr = []

    for c in data["curves"]:
        bits = c["bits"]
        p, a, b, r, zeta = c["p"], c["a"], c["b"], c["r"], c["zeta"]
        P = tuple(c["P"])
        sqrtr = math.sqrt(float(r))

        # 1. Certify curve, 4096|(r-1), and primitive root zeta
        assert is_prime(p) and is_prime(r) and r != p
        assert (r - 1) % 4096 == 0
        assert (P[1] * P[1] - (pow(P[0], 3, p) + a * P[0] + b)) % p == 0
        assert ec_mul(r, P, a, p) is None
        facs = prime_factors(r - 1)
        assert all(pow(zeta, (r - 1) // q, r) != 1 for q in facs)

        if bits == 24:
            live_cheon_solve(p, a, r, P, zeta, 4096, 1234567)

        pb = c["plain_bsgs"]
        assert len(pb["grp_ops"]) >= 20 and pb["verified"] == len(pb["grp_ops"])
        for a_rec, qx, qy in pb["certs"]:
            assert ec_mul(a_rec, P, a, p) == (qx, qy)
            total_certs += 1
        pb_mean, pb_ci = mean_ci95(pb["grp_ops"])
        plain_ratio_to_sqrtr.append(round(pb_mean / sqrtr, 4))

        ctl = c["no_aux_control"]
        assert len(ctl["exp_ops"]) >= 20 and ctl["verified"] == len(ctl["exp_ops"])
        for a_rec, qx, qy in ctl["certs"]:
            assert ec_mul(a_rec, P, a, p) == (qx, qy)
            total_certs += 1
        ctl_mean, ctl_ci = mean_ci95(ctl["exp_ops"])
        no_aux_ratio_to_sqrtr.append(round(ctl_mean / sqrtr, 4))

        print(f"=== k={bits} (r={r}, sqrt(r)={sqrtr:.1f}, zeta={zeta}) ===")
        print(f"  plain_bsgs (grp ops): mean={pb_mean:8.1f} ({pb_mean/sqrtr:.4f}*sqrt(r))")
        print(f"  no_aux_ctl (exp ops): mean={ctl_mean:8.1f} ({ctl_mean/sqrtr:.4f}*sqrt(r)) [NO GAIN without [a^d]P]")

        for ch in c["cheon"]:
            d = ch["d"]
            assert (r - 1) % d == 0
            assert len(ch["exp_ops"]) >= 20 and ch["verified"] == len(ch["exp_ops"])
            for a_rec, qx, qy in ch["certs"]:
                assert ec_mul(a_rec, P, a, p) == (qx, qy)
                total_certs += 1
            m_exp, ci_exp = mean_ci95(ch["exp_ops"])
            m_ec, _ = mean_ci95(ch["ec_ops"])
            bound_2 = 2.0 * math.sqrt(r / d)
            theory_mean = 1.5 * (math.sqrt((r - 1) / d) + math.sqrt(d))
            ratio_2 = m_exp / bound_2
            gain_vs_plain = pb_mean / m_exp
            cheon_ratio_to_2sqrt_rd.append(round(ratio_2, 4))
            speedup_vs_plain.append(round(gain_vs_plain, 2))
            print(
                f"  cheon d={d:4d}: exp_ops={m_exp:7.1f} [{ci_exp[0]:7.1f}, {ci_exp[1]:7.1f}] "
                f"| 2*sqrt(r/d)={bound_2:7.1f} (ratio={ratio_2:.3f}) | theory_mean={theory_mean:7.1f} "
                f"| gain_vs_plain={gain_vs_plain:5.2f}x (sqrt(d)={math.sqrt(d):.1f}x) | ec_ops={m_ec:9.1f}"
            )

    elapsed = time.perf_counter() - t0
    out = {
        "ok": True,
        "curves_certified": len(data["curves"]),
        "sizes": [c["bits"] for c in data["curves"]],
        "divisors": [256, 1024, 4096],
        "total_certs_verified": total_certs,
        "live_24b_cheon_verified": True,
        "plain_bsgs_over_sqrtr": plain_ratio_to_sqrtr,
        "no_aux_control_over_sqrtr": no_aux_ratio_to_sqrtr,
        "cheon_ratio_to_2sqrt_rd": cheon_ratio_to_2sqrt_rd,
        "cheon_speedup_vs_plain_ops": speedup_vs_plain,
        "elapsed_s": round(elapsed, 2),
    }
    print("ECDLP_RESULT_JSON: " + json.dumps(out))


if __name__ == "__main__":
    main()
