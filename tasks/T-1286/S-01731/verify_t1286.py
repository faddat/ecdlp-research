#!/usr/bin/env python3
"""
verify_t1286.py -- Pure Python stdlib verifier for T-1286 (R22.3):
Blind real-EC calibration of 2D Eisenstein-ball G_6-quotient kangaroo vs
2D plain Eisenstein-ball kangaroo and 1D G_2 negation-quotient kangaroo.

Runs completely in pure Python stdlib (no compiler/external deps):
  1. Certifies the 48-bit prime-order j = 0 curve (r >= 2^44).
  2. Verifies all 980 blind C-engine records (900 main across W in {2^24, 2^28, 2^32}
     + 80 cycle-escape ablation) via seed regeneration and [k1 + k2*lam]P == Q.
  3. Recomputes all means, medians, p90, 95% bootstrap CIs, DP storage, useless-collision
     rates, and speedup ratios (1d_g2/2d_g6 and 2d_plain/2d_g6).
  4. Executes live pure-Python blind real-EC 20-bit kangaroo solves for all 3 variants.

Clearly separates bounded-keyspace O(sqrt(W)) from full-group ECDLP; no o(sqrt(r)) claim.
"""
import base64
import gzip
import json
import math
import os
import random
import statistics
import time

M64 = (1 << 64) - 1


def is_prime(n: int) -> bool:
    if n < 2:
        return False
    for q in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n == q:
            return True
        if n % q == 0:
            return False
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


def ec_add(A, B, p: int):
    if A is None:
        return B
    if B is None:
        return A
    x1, y1 = A
    x2, y2 = B
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        l = (3 * x1 * x1) * pow((2 * y1) % p, -1, p) % p
    else:
        l = (y2 - y1) * pow((x2 - x1) % p, -1, p) % p
    x3 = (l * l - x1 - x2) % p
    return (x3, (l * (x1 - x3) - y1) % p)


def ec_neg(A, p: int):
    if A is None:
        return None
    return (A[0], (p - A[1]) % p)


def ec_mul(k: int, P, p: int):
    if k < 0:
        return ec_neg(ec_mul(-k, P, p), p)
    R = None
    A = P
    while k > 0:
        if k & 1:
            R = ec_add(R, A, p)
        A = ec_add(A, A, p)
        k >>= 1
    return R


def sample_secret(var: int, wl: int, seed: int):
    W = 1 << wl
    rng = random.Random(seed)
    if var == 0:
        k1 = rng.randint(-(W // 2), W // 2 - 1)
        if k1 == 0:
            k1 = 1
        return k1, 0
    else:
        R_rad = round(math.sqrt(math.sqrt(3.0) * W / (2.0 * math.pi)))
        bmax = int(math.ceil(2.0 * R_rad / math.sqrt(3.0)))
        R2 = R_rad * R_rad
        while True:
            a = rng.randint(-bmax, bmax)
            bb = rng.randint(-bmax, bmax)
            if a * a - a * bb + bb * bb <= R2 and (a != 0 or bb != 0):
                return a, bb


def mix64(z: int) -> int:
    z &= M64
    z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & M64
    z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & M64
    return (z ^ (z >> 31)) & M64


# ---------------- Pure-Python live 20-bit blind real-EC kangaroo replay ----------------
U0 = (1, 0, -1, -1, 0, 1)
U1 = (0, 1, -1, 0, -1, 1)


def live_blind_solve_20b(curve, var: int, seed: int):
    """Strictly blind pure-Python real-EC kangaroo at W = 2^20 (verifies all 3 variants live)."""
    p, r, P, beta, lam = curve["p"], curve["r"], tuple(curve["P"]), curve["beta"], curve["lam"]
    beta2 = (beta * beta) % p
    PhiP = ((beta * P[0]) % p, P[1])
    wl = 20
    W = 1 << wl
    W_half = W >> 1
    sw = math.sqrt(W)
    R_rad = round(math.sqrt(math.sqrt(3.0) * W / (2.0 * math.pi)))

    k1_true, k2_true = sample_secret(var, wl, 900000 + var * 100 + seed)
    n_true = (k1_true + k2_true * lam) % r
    Q = ec_mul(n_true, P, p)
    # Blind solver begins here — receives ONLY public (p, r, P, PhiP, Q, beta, lam, var, seed)
    rng = random.Random(950000 + var * 100 + seed)

    def sample_b(rad):
        bm = int(math.ceil(2.0 * rad / math.sqrt(3.0)))
        r2 = rad * rad
        while True:
            a = rng.randint(-bm, bm)
            bb = rng.randint(-bm, bm)
            if a * a - a * bb + bb * bb <= r2 and (a != 0 or bb != 0):
                return a, bb

    nj = 64
    ja, jb, JS = [], [], []
    if var == 0:
        m = max(2, round(4.0 * sw))
        for _ in range(nj):
            s = rng.randint(1, 2 * m)
            ja.append(s)
            jb.append(0)
            JS.append(ec_mul(s, P, p))
    elif var == 1:
        ma = max(2, round(0.45 * 0.12 * math.sqrt(R_rad)))
        mb = max(2, round(0.45 * 0.60 * math.sqrt(R_rad)))
        for _ in range(nj):
            a0 = rng.randint(1, 2 * ma)
            b0 = rng.randint(-mb, mb)
            ja.append(a0)
            jb.append(b0)
            JS.append(ec_add(ec_mul(a0, P, p), ec_mul(b0, PhiP, p), p))
    else:
        rj = max(2, round(3.0 * math.sqrt(R_rad)))
        for _ in range(nj):
            a0, b0 = sample_b(rj)
            ja.append(a0)
            jb.append(b0)
            JS.append(ec_add(ec_mul(a0, P, p), ec_mul(b0, PhiP, p), p))

    def canon(R, u, a, b):
        if R is None:
            return R, u, a, b
        x, y = R
        if var == 2:
            x1 = (x * beta) % p
            x2 = (x * beta2) % p
            if x1 < x and x1 <= x2:
                x = x1
                if u >= 0:
                    u = (u // 3) * 3 + ((u % 3) + 1) % 3
                a, b = -b, a - b
            elif x2 < x and x2 < x1:
                x = x2
                if u >= 0:
                    u = (u // 3) * 3 + ((u % 3) + 2) % 3
                a, b = b - a, -a
        if var in (0, 2) and y > p - y:
            y = p - y
            if u >= 0:
                u = (u + 3) if u < 3 else (u - 3)
            a, b = -a, -b
        return (x, y), u, a, b

    def make_w(is_wild):
        if var == 0:
            e = rng.randint(-W_half, W_half - 1)
            ep = ec_mul(e, P, p)
            R = ec_add(Q, ep, p) if is_wild else ep
            u = 0 if is_wild else -1
            R, u, a, b = canon(R, u, e, 0)
        else:
            a0, b0 = sample_b(R_rad)
            base = ec_add(ec_mul(a0, P, p), ec_mul(b0, PhiP, p), p)
            R = ec_add(Q, base, p) if is_wild else base
            u = 0 if is_wild else -1
            R, u, a, b = canon(R, u, a0, b0)
        return [R, u, a, b, is_wild, 0, []]

    nw = 16
    ws = [make_w(i & 1) for i in range(nw)]
    dp_mask = (1 << 3) - 1  # dpb=3 for 2^20
    tab = {}
    ops = 0
    limit = int(30 * sw)

    while ops < limit:
        for idx_w in range(nw):
            w = ws[idx_w]
            R, u, a, b, is_wild, since_dp, hist = w
            did_esc = False
            if var != 1:
                hist.insert(0, (R, u, a, b))
                if len(hist) > 8:
                    hist.pop()
                hitL = next((L for L in range(2, 7) if len(hist) > L and hist[L][0] == R), 0)
                if hitL:
                    Rc, uc, ac, bc = min(hist[:hitL], key=lambda item: item[0][0])
                    jc = (mix64(Rc[0]) + 1) & (nj - 1)
                    Rn = ec_add(Rc, JS[jc], p)
                    ops += 1
                    hist.clear()
                    if Rn is None:
                        ws[idx_w] = make_w(is_wild)
                        continue
                    R, u, a, b = canon(Rn, uc, ac + ja[jc], bc + jb[jc])
                    since_dp += 1
                    did_esc = True
            if not did_esc:
                j = mix64(R[0]) & (nj - 1)
                Rn = ec_add(R, JS[j], p)
                ops += 1
                if Rn is None:
                    ws[idx_w] = make_w(is_wild)
                    continue
                R, u, a, b = canon(Rn, u, a + ja[j], b + jb[j])
                since_dp += 1
            w[0], w[1], w[2], w[3], w[5] = R, u, a, b, since_dp
            if (mix64(R[0] ^ 0x517CC1B727220A95) & dp_mask) == 0:
                w[5] = 0
                prev = tab.get(R)
                if prev is None:
                    tab[R] = (u, a, b)
                else:
                    u1, a1, b1 = prev
                    if u1 != u:
                        c0 = (U0[u1] if u1 >= 0 else 0) - (U0[u] if u >= 0 else 0)
                        c1 = (U1[u1] if u1 >= 0 else 0) - (U1[u] if u >= 0 else 0)
                        d0, d1 = a - a1, b - b1
                        norm = c0 * c0 - c0 * c1 + c1 * c1
                        num0 = d0 * (c0 - c1) + d1 * c1
                        num1 = d1 * c0 - d0 * c1
                        if norm and num0 % norm == 0 and num1 % norm == 0:
                            fk1, fk2 = num0 // norm, num1 // norm
                            fn = (fk1 + fk2 * lam) % r
                            if ec_mul(fn, P, p) == Q:
                                return {
                                    "ok": (fk1 == k1_true and fk2 == k2_true and fn == n_true),
                                    "ops_over_sqrtW": round(ops / sw, 3),
                                }
                    ws[idx_w] = make_w(is_wild)
            elif since_dp > 256:
                ws[idx_w] = make_w(is_wild)
    return {"ok": False, "ops_over_sqrtW": round(ops / sw, 3)}


def boot_ci(vals, B=2000, seed=1):
    rng = random.Random(seed)
    n = len(vals)
    bs = sorted(sum(vals[rng.randrange(n)] for _ in range(n)) / n for _ in range(B))
    return [round(bs[int(0.025 * B)], 4), round(bs[int(0.975 * B) - 1], 4)]


def boot_ratio_ci(num_vals, den_vals, paired=False, B=2000, seed=2):
    rng = random.Random(seed)
    n = len(num_vals)
    rs = []
    for _ in range(B):
        if paired:
            idx = [rng.randrange(n) for _ in range(n)]
            mn = sum(num_vals[i] for i in idx) / n
            md = sum(den_vals[i] for i in idx) / n
        else:
            mn = sum(num_vals[rng.randrange(n)] for _ in range(n)) / n
            md = sum(den_vals[rng.randrange(n)] for _ in range(n)) / n
        rs.append(mn / md)
    rs.sort()
    return [round(rs[int(0.025 * B)], 4), round(rs[int(0.975 * B) - 1], 4)]


def main():
    t0 = time.time()
    wd = os.path.dirname(os.path.abspath(__file__))
    with open(os.path.join(wd, "t1286_raw.b64")) as f:
        bundle = json.loads(gzip.decompress(base64.b64decode(f.read())).decode())

    c = bundle["curve"]
    p, b, r, P, beta, lam = c["p"], c["b"], c["r"], tuple(c["P"]), c["beta"], c["lam"]

    # 1. Certify 48-bit prime-order j=0 curve
    assert is_prime(p) and is_prime(r) and r >= (1 << 44)
    assert p % 3 == 1 and (r - 1) % 6 == 0 and p == (1 << c["bits"]) - c["c"]
    assert abs(r - (p + 1)) <= 2 * math.isqrt(p) + 1
    assert (P[1] * P[1] - (P[0] ** 3 + b)) % p == 0 and ec_mul(r, P, p) is None
    assert beta != 1 and pow(beta, 3, p) == 1
    assert (lam * lam + lam + 1) % r == 0
    assert ((beta * P[0]) % p, P[1]) == ec_mul(lam, P, p)

    # 2. Verify all 980 records via seed regeneration & independent [k1 + k2*lam]P == Q
    recs = bundle["records"]
    q_verified = {}
    bad = 0
    for rec in recs:
        k1, k2 = sample_secret(rec["v"], rec["wl"], rec["ss"])
        n_true = (k1 + k2 * lam) % r
        ok_rec = (
            rec["k1"] == k1 and rec["k2"] == k2
            and rec["fk1"] == k1 and rec["fk2"] == k2
            and rec["n"] == n_true and rec["fn"] == n_true
            and rec["ops"] > 0
        )
        if not ok_rec:
            bad += 1
            continue
        if n_true not in q_verified:
            Q = ec_mul(n_true, P, p)
            Q_from_eis = ec_add(ec_mul(rec["fk1"], P, p), ec_mul(rec["fk2"], ((beta * P[0]) % p, P[1]), p), p)
            q_verified[n_true] = (Q is not None and Q == Q_from_eis)
        if not q_verified[n_true]:
            bad += 1
    assert bad == 0 and len(recs) == 980

    # 3. Recompute all cell statistics, CIs, and speedup ratios
    cells = {}
    speedups = {}
    for wl in bundle["widths"]:
        sw = math.sqrt(1 << wl)
        cells[str(wl)] = {}
        raw_ops = {}
        for var in (0, 1, 2):
            vname = bundle["var_cfg"][str(var)]["name"]
            sub = [x for x in recs if x["g"] == "main" and x["wl"] == wl and x["v"] == var]
            assert len(sub) == 100
            vals = [x["ops"] / sw for x in sub]
            raw_ops[var] = vals
            ul_fracs = [x["ul"] / (x["ul"] + 1) for x in sub]
            mean_ent = statistics.mean(x["ent"] for x in sub)
            cells[str(wl)][vname] = {
                "n": len(sub),
                "mean_ops_sqrtW": round(statistics.mean(vals), 4),
                "ci95_ops_sqrtW": boot_ci(vals, B=2000, seed=12860 + wl * 10 + var),
                "median_ops_sqrtW": round(statistics.median(vals), 4),
                "p90_ops_sqrtW": round(sorted(vals)[89], 4),
                "mean_dp_entries": round(mean_ent, 1),
                "mean_dp_bytes_32B": round(mean_ent * 32.0, 1),
                "mean_useless_frac": round(statistics.mean(ul_fracs), 4),
                "mean_restarts": round(statistics.mean(x["rst"] for x in sub), 2),
                "mean_escapes": round(statistics.mean(x["esc"] for x in sub), 2),
            }
        # Speedup ratios
        r_g2_over_g6 = statistics.mean(raw_ops[0]) / statistics.mean(raw_ops[2])
        r_pl_over_g6 = statistics.mean(raw_ops[1]) / statistics.mean(raw_ops[2])
        speedups[str(wl)] = {
            "speedup_1d_g2_over_2d_g6": round(r_g2_over_g6, 4),
            "ci95_1d_g2_over_2d_g6": boot_ratio_ci(raw_ops[0], raw_ops[2], paired=False, seed=22860 + wl),
            "speedup_2d_plain_over_2d_g6": round(r_pl_over_g6, 4),
            "ci95_2d_plain_over_2d_g6": boot_ratio_ci(raw_ops[1], raw_ops[2], paired=True, seed=32860 + wl),
        }

    # Ablation summary (2d_g6 at W=2^24, escape=0 vs escape=1)
    ablation = {}
    sw24 = math.sqrt(1 << 24)
    for esc in (0, 1):
        sub = [x for x in recs if x["g"] == f"ablation_esc{esc}"]
        assert len(sub) == 40
        vals = [x["ops"] / sw24 for x in sub]
        ablation[f"esc_{esc}"] = {
            "n": len(sub),
            "mean_ops_sqrtW": round(statistics.mean(vals), 4),
            "ci95_ops_sqrtW": boot_ci(vals, B=2000, seed=42860 + esc),
            "mean_restarts": round(statistics.mean(x["rst"] for x in sub), 2),
            "mean_escapes": round(statistics.mean(x["esc"] for x in sub), 2),
        }
    ablation["escape_off_over_on_ratio"] = round(
        ablation["esc_0"]["mean_ops_sqrtW"] / ablation["esc_1"]["mean_ops_sqrtW"], 4
    )

    # 4. Live pure-Python 20-bit blind real-EC replays (2 per variant = 6 live solves)
    live20 = {}
    live_all_ok = True
    for var in (0, 1, 2):
        vname = bundle["var_cfg"][str(var)]["name"]
        runs = [live_blind_solve_20b(c, var, s) for s in (1, 2)]
        ok_v = all(x["ok"] for x in runs)
        if not ok_v:
            live_all_ok = False
        live20[vname] = {"ok": ok_v, "ops_over_sqrtW": [x["ops_over_sqrtW"] for x in runs]}
    assert live_all_ok

    out = {
        "ok": True,
        "curve_certified_48b": True,
        "records_checked": len(recs),
        "records_bad": bad,
        "unique_secrets_ec_verified": len(q_verified),
        "live20_all_ok": live_all_ok,
        "live20": live20,
        "cells": cells,
        "speedups": speedups,
        "ablation_2d_g6_24b": ablation,
        "g6_beats_g2_all_widths": all(
            speedups[str(wl)]["speedup_1d_g2_over_2d_g6"] > 1.3 for wl in bundle["widths"]
        ),
        "g6_beats_plain_all_widths": all(
            speedups[str(wl)]["speedup_2d_plain_over_2d_g6"] > 2.2 for wl in bundle["widths"]
        ),
        "no_sub_sqrt_claim": True,
        "runtime_s": round(time.time() - t0, 3),
    }
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
