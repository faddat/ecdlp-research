"""Standalone pure-Python stdlib verifier for T-1094 (R19.3):
Real-curve calibration of the sqrt(k) quotient speedup (k=1, 2, 6) on certified
24-, 28-, and 32-bit prime-order curves for M in {1, 4} (50 instances/cell, 24 cells).

Verifies:
  1. Primality of p and r, exact bit-lengths, nonsingularity, Hasse interval + 2r > p+1+2*sqrt(p),
     [r]P == O, j != 0, 1728 for GEN curves, and j=0 / p=1 mod 3 / r=1 mod 6 / beta^3=1 /
     omega^2+omega+1=0 / phi(P)==[omega]P for J0 curves.
  2. Every single discrete logarithm [n_j]P == Q_j across all 1,200 instances (3,000 logs).
  3. Exact bit-for-bit op-count parity (adds, dbls, auts, solved_ns) by re-running pure-Python
     k=1, 2, 6 BSGS solvers on 24 full 24-bit instances (3 per 24-bit cell, M=1 and M=4).
  4. All summary statistics: mean group_ops/sqrt(M r) and total_ops/sqrt(M r) with 95% CIs,
     R19.1 lower-bound constant sqrt(1/(e*k))*(eps/(M+1))^(1/(2M)), and ops(k)/ops(1) vs 1/sqrt(k).

Zero third-party dependencies. Runs in < 15 seconds and prints ECDLP_RESULT_JSON.
"""
import json
import math
import time
from pathlib import Path

# Student-t critical value t_{0.975, df=49} for N = 50 instances/cell
T_CRIT_49 = 2.009575


def is_prime(n: int) -> bool:
    if n < 2:
        return False
    for q in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % q == 0:
            return n == q
    d, s = n - 1, 0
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


def ec_add(P, Q, a: int, p: int, ops=None):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0:
            if ops is not None:
                ops[0] += 1
            return None
        if ops is not None:
            ops[1] += 1
        lam = (3 * x1 * x1 + a) * pow(2 * y1, -1, p) % p
    else:
        if ops is not None:
            ops[0] += 1
        lam = (y2 - y1) * pow(x2 - x1, -1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def ec_neg(P, p: int, ops=None):
    if ops is not None:
        ops[2] += 1
    if P is None or P[1] == 0:
        return P
    return (P[0], p - P[1])


def ec_mul(k: int, P, a: int, p: int):
    R = None
    Q = P
    while k:
        if k & 1:
            R = ec_add(R, Q, a, p)
        Q = ec_add(Q, Q, a, p)
        k >>= 1
    return R


def apply_zeta(P, beta: int, p: int, ops=None):
    if ops is not None:
        ops[2] += 1
    if P is None:
        return None
    return ((P[0] * beta) % p, 0 if P[1] == 0 else p - P[1])


def key_k6(P, beta: int, p: int, ops=None):
    if P is None:
        return -1
    x0 = P[0]
    x1 = (x0 * beta) % p
    x2 = (x1 * beta) % p
    if ops is not None:
        ops[2] += 2
    return min(x0, x1, x2)


# Pure-Python exact mirrors of solve_k1, solve_k2, solve_k6 for op-count parity audit
def py_solve_k1(C, Qs):
    p, a, r, P = C["p"], C["a"], C["r"], tuple(C["P"])
    M = len(Qs)
    ops = [0, 0, 0]  # adds, dbls, auts
    L = max(2, round(math.sqrt(M * r / 2.0)))
    tab = {}
    cur = None
    for b in range(L):
        tab[cur] = b
        if b + 1 < L:
            cur = ec_add(cur, P, a, p, ops)
    LP = ec_add(cur, P, a, p, ops)
    Delta = (LP[0], (p - LP[1]) % p) if LP is not None else None
    ns = []
    for Q in Qs:
        R = Q
        g = 0
        while True:
            if R in tab:
                ns.append((g * L + tab[R]) % r)
                break
            R = ec_add(R, Delta, a, p, ops)
            g += 1
    return ns, tuple(ops)


def py_solve_k2(C, Qs):
    p, a, r, P = C["p"], C["a"], C["r"], tuple(C["P"])
    M = len(Qs)
    ops = [0, 0, 0]
    L = max(2, round(math.sqrt(M * r / 4.0)))
    W = 2 * L + 1
    tab = {}
    cur = None
    for b in range(L + 1):
        k = -1 if cur is None else cur[0]
        if k not in tab:
            tab[k] = (b, 0 if cur is None else cur[1])
        if b < L:
            cur = ec_add(cur, P, a, p, ops)
    twoL = ec_add(cur, cur, a, p, ops)
    WP = ec_add(twoL, P, a, p, ops)
    Delta = ec_neg(WP, p, ops)
    ns = []
    for Q in Qs:
        R = Q
        g = 0
        while True:
            k = -1 if R is None else R[0]
            if k in tab:
                b, py_b = tab[k]
                base = (g * W) % r
                if b == 0 or R[1] == py_b:
                    ns.append((base + b) % r)
                else:
                    ops[2] += 1
                    ns.append((base - b) % r)
                break
            R = ec_add(R, Delta, a, p, ops)
            g += 1
    return ns, tuple(ops)


def py_solve_k6(C, Qs):
    p, a, r, P = C["p"], C["a"], C["r"], tuple(C["P"])
    beta, omega = C["beta"], C["omega"]
    zeta_r = (r - omega) % r
    M = len(Qs)
    ops = [0, 0, 0]
    L_opt = math.sqrt(M * r / 12.0)
    m = max(2, round((-1.0 + math.sqrt(1.0 + 8.0 * L_opt)) / 2.0))
    tab = {-1: (0, None)}
    Z1 = apply_zeta(P, beta, p, ops)
    row_start = P
    mP = None
    for b in range(m):
        cur = row_start
        row_len = m - b
        for a_i in range(1, row_len + 1):
            sc = (a_i + b * zeta_r) % r
            k = key_k6(cur, beta, p, ops)
            if k not in tab:
                tab[k] = (sc, cur)
            if b == 0 and a_i == m:
                mP = cur
            if a_i < row_len:
                cur = ec_add(cur, P, a, p, ops)
        if b + 1 < m:
            row_start = ec_add(row_start, Z1, a, p, ops)
    mZ = apply_zeta(mP, beta, p, ops)
    two_mP = ec_add(mP, mP, a, p, ops)
    two_m1P = ec_add(two_mP, P, a, p, ops)
    neg_mZ = ec_neg(mZ, p, ops)
    tauP = ec_add(two_m1P, neg_mZ, a, p, ops)
    tau_r = (2 * m + 1 - m * zeta_r) % r
    z_tau_r = (zeta_r * tau_r) % r

    S1 = ec_neg(tauP, p, ops)
    S2 = apply_zeta(S1, beta, p, ops)
    nS1 = tauP
    nS2 = ec_neg(S2, p, ops)
    S_m1_p1 = ec_add(nS1, S2, a, p, ops)
    S_p1_m1 = ec_neg(S_m1_p1, p, ops)
    d_g1 = (-1, -1, 0, 1, 1, 0)
    d_g2 = (1, 0, -1, -1, 0, 1)
    d_pt = (S_m1_p1, nS1, nS2, S_p1_m1, S1, S2)
    z_pows = [pow(zeta_r, e, r) for e in range(6)]

    ns = []
    for Q in Qs:
        R = Q
        g1, g2 = 0, 0
        found = None
        k = key_k6(R, beta, p, ops)
        if k in tab:
            sc, B = tab[k]
            if R is None:
                found = 0
            else:
                for e in range(6):
                    if B == R:
                        found = (z_pows[e] * sc) % r
                        break
                    B = apply_zeta(B, beta, p, ops)
        ring = 1
        while found is None:
            R = ec_add(R, S1, a, p, ops)
            g1 += 1
            for side in range(6):
                for _ in range(ring):
                    k = key_k6(R, beta, p, ops)
                    if k in tab:
                        sc, B = tab[k]
                        gpart = (g1 * tau_r + g2 * z_tau_r) % r
                        if R is None:
                            found = gpart
                            break
                        for e in range(6):
                            if B == R:
                                found = (gpart + z_pows[e] * sc) % r
                                break
                            B = apply_zeta(B, beta, p, ops)
                        if found is not None:
                            break
                    R = ec_add(R, d_pt[side], a, p, ops)
                    g1 += d_g1[side]
                    g2 += d_g2[side]
                if found is not None:
                    break
            ring += 1
        ns.append(found)
    return ns, tuple(ops)


def mean_ci95(vals):
    n = len(vals)
    mu = sum(vals) / n
    var = sum((x - mu) ** 2 for x in vals) / (n - 1)
    se = math.sqrt(var / n)
    half = T_CRIT_49 * se if n == 50 else 1.96 * se
    return mu, half, se


def r19_1_const(M: int, k: int, eps: float = 1.0) -> float:
    return math.sqrt(1.0 / (math.e * k)) * ((eps / (M + 1.0)) ** (1.0 / (2.0 * M)))


def main():
    t0 = time.time()
    data = json.loads((Path(__file__).parent / "t1094_certs.json").read_text())
    curves_by_key = {}

    # 1. Certify all 6 curves
    for C in data["curves"]:
        p, a, b, r = C["p"], C["a"], C["b"], C["r"]
        P = tuple(C["P"])
        assert is_prime(p) and is_prime(r)
        assert p.bit_length() == C["bits"]
        assert (4 * a ** 3 + 27 * b ** 2) % p != 0
        T = math.isqrt(4 * p)
        assert abs(r - (p + 1)) <= T and 2 * r > p + 1 + T
        assert (P[1] ** 2 - (P[0] ** 3 + a * P[0] + b)) % p == 0
        assert ec_mul(r, P, a, p) is None
        if C["kind"] == "j0":
            beta, omega = C["beta"], C["omega"]
            assert a == 0 and p % 3 == 1 and r % 6 == 1
            assert beta != 1 and pow(beta, 3, p) == 1
            assert (omega * omega + omega + 1) % r == 0
            phiP = ((beta * P[0]) % p, P[1])
            assert ec_mul(omega, P, a, p) == phiP
        else:
            assert a != 0 and b != 0  # j not in {0, 1728}
        curves_by_key[(C["bits"], C["kind"])] = C

    # 2. Verify EVERY [n_j]P == Q_j across all 24 cells (1,200 instances, 3,000 logs)
    total_instances = 0
    total_logs = 0
    py_parity_checked = 0
    cell_summaries = {}

    for cell in data["cells"]:
        bits, kind, M, k = cell["bits"], cell["kind"], cell["M"], cell["k"]
        C = curves_by_key[(bits, kind)]
        p, a, r, P = C["p"], C["a"], C["r"], tuple(C["P"])
        assert cell["r"] == r
        insts = cell["inst"]
        assert len(insts) >= 30
        denom = math.sqrt(M * r)

        g_ratios, t_ratios, a_ratios = [], [], []
        for idx, rec in enumerate(insts):
            adds, dbls, auts, ns, Qs_raw = rec
            Qs = [tuple(q) for q in Qs_raw]
            assert len(ns) == M and len(Qs) == M
            for nj, Qj in zip(ns, Qs):
                assert 1 <= nj < r
                assert ec_mul(nj, P, a, p) == Qj
                total_logs += 1
            gops = adds + dbls
            tops = gops + auts
            g_ratios.append(gops / denom)
            t_ratios.append(tops / denom)
            a_ratios.append(auts / denom)
            total_instances += 1

            # 3. Full pure-Python BSGS parity check on 3 instances of every 24-bit cell (24 full solves)
            if bits == 24 and idx < 3:
                if k == 1:
                    py_ns, py_ops = py_solve_k1(C, Qs)
                elif k == 2:
                    py_ns, py_ops = py_solve_k2(C, Qs)
                else:
                    py_ns, py_ops = py_solve_k6(C, Qs)
                assert py_ns == ns, f"Log mismatch at 24b {kind} M={M} k={k} idx={idx}"
                assert py_ops == (adds, dbls, auts), f"Op mismatch at 24b {kind} M={M} k={k} idx={idx}: {py_ops} vs {(adds, dbls, auts)}"
                py_parity_checked += 1

        g_mu, g_ci, g_se = mean_ci95(g_ratios)
        t_mu, t_ci, t_se = mean_ci95(t_ratios)
        a_mu, _, _ = mean_ci95(a_ratios)
        c_lb1 = r19_1_const(M, k, 1.0)
        c_lb05 = r19_1_const(M, k, 0.5)
        assert g_mu > c_lb1 and t_mu > c_lb1
        cell_summaries[(bits, kind, M, k)] = {
            "bits": bits, "kind": kind, "M": M, "k": k, "L": cell["L"], "n": len(insts),
            "g_mu": round(g_mu, 4), "g_ci95": round(g_ci, 4), "g_se": g_se,
            "t_mu": round(t_mu, 4), "t_ci95": round(t_ci, 4),
            "a_mu": round(a_mu, 4),
            "r19_1_eps1": round(c_lb1, 4), "r19_1_eps05": round(c_lb05, 4),
            "g_vals": g_ratios,
        }

    # 4. Ratio tests: group_ops(k) / group_ops(1) vs 1 / sqrt(k)
    ratio_tests = []
    max_rel_err_k2 = 0.0
    max_rel_err_k6 = 0.0
    all_within_tol = True
    for bits in (24, 28, 32):
        for M in (1, 4):
            for kind, k in (("gen", 2), ("j0", 6)):
                s1 = cell_summaries[(bits, kind, M, 1)]
                sk = cell_summaries[(bits, kind, M, k)]
                ratio_g = sk["g_mu"] / s1["g_mu"]
                ratio_t = sk["t_mu"] / s1["t_mu"]
                target = 1.0 / math.sqrt(k)
                rel_err = abs(ratio_g - target) / target
                # Paired instance-wise ratio SE for exact CI on same target sets!
                # Wait: ratio of means delta-method SE using paired covariance:
                xs = sk["g_vals"]
                ys = s1["g_vals"]
                n = len(xs)
                mx, my = sum(xs) / n, sum(ys) / n
                vx = sum((x - mx) ** 2 for x in xs) / (n - 1)
                vy = sum((y - my) ** 2 for y in ys) / (n - 1)
                cxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / (n - 1)
                var_r = (vx / (my * my) - 2 * mx * cxy / (my ** 3) + (mx * mx) * vy / (my ** 4)) / n
                ci_r = T_CRIT_49 * math.sqrt(max(0.0, var_r))
                if k == 2:
                    max_rel_err_k2 = max(max_rel_err_k2, rel_err)
                else:
                    max_rel_err_k6 = max(max_rel_err_k6, rel_err)
                # Stated tolerance: <= 1% for k=2, <= 5% for k=6 (also check 95% CI!)
                tol = 0.01 if k == 2 else 0.05
                ok_tol = rel_err <= tol
                all_within_tol &= ok_tol
                ratio_tests.append({
                    "bits": bits, "M": M, "kind": kind, "k": k,
                    "g_ratio": round(ratio_g, 4), "g_ratio_ci95": round(ci_r, 4),
                    "t_ratio": round(ratio_t, 4), "target": round(target, 4),
                    "rel_err_pct": round(100.0 * rel_err, 2), "ok_tol": ok_tol,
                })

    assert all_within_tol, "Ratio outside stated tolerance!"
    print("bits kind M k  L      g_ops/sqrt(Mr) +-CI95   auts/sqrt(Mr)  tot_ops/sqrt(Mr) +-CI95  R19.1(eps=1)")
    for bits in (24, 28, 32):
        for M in (1, 4):
            for kind, k in (("gen", 1), ("gen", 2), ("j0", 1), ("j0", 6)):
                s = cell_summaries[(bits, kind, M, k)]
                print(f"{bits:<4d} {kind:<4s} {M} {k} {s['L']:<6d} {s['g_mu']:.4f} +- {s['g_ci95']:.4f}        "
                      f"{s['a_mu']:<14.4f} {s['t_mu']:.4f} +- {s['t_ci95']:.4f}         {s['r19_1_eps1']:.4f}")
    print("\nRatio tests (group_ops(k) / group_ops(1) vs 1/sqrt(k)):")
    for rt in ratio_tests:
        print(f"  {rt['bits']}b M={rt['M']} k={rt['k']} ({rt['kind']}): g_ratio={rt['g_ratio']:.4f} +- {rt['g_ratio_ci95']:.4f} "
              f"(target {rt['target']:.4f}, err {rt['rel_err_pct']:.2f}%, tot_ratio={rt['t_ratio']:.4f})")

    summary = {
        "ok": True,
        "curves_certified": len(curves_by_key),
        "cells": len(cell_summaries),
        "instances_per_cell": data["n_inst"],
        "total_instances_verified": total_instances,
        "total_logs_verified": total_logs,
        "py_bsgs_parity_checked": py_parity_checked,
        "max_rel_err_k2_pct": round(100.0 * max_rel_err_k2, 2),
        "max_rel_err_k6_pct": round(100.0 * max_rel_err_k6, 2),
        "all_ratios_within_tolerance": all_within_tol,
        "runtime_s": round(time.time() - t0, 2),
    }
    print("ECDLP_RESULT_JSON: " + json.dumps(summary))


if __name__ == "__main__":
    main()
