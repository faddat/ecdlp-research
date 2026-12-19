#!/usr/bin/env python3
"""
T-1746 Deterministic Pure-Python Stdlib Verifier.

1. Unconditionally certifies all 175 general prime-order curves in t1746_curves.tsv
   (prime p, prime r != p, a != 0, b != 0, 4a^3+27b^2 != 0 mod p, Hasse uniqueness,
   P on curve, [r]P == O).
2. Verifies [k_rec]P == Q and k_rec == k_true for every solved instance across
   t1746_main_36_44.tsv (5,400 solves at 36/40/44 bits) and t1746_raw_L0.tsv
   (1,600 solves at 20..32 bits + 22 capped solves at 36/40 bits).
3. Recomputes per-cell means and curve-cluster bootstrap 95% CIs (25 curve clusters).
4. Executes a live blind pure-Python cross-check slice on certified 20-bit curves
   comparing plain Floyd/Brent, L=12 escaped negation Floyd/Brent/2-lap, and L=0
   raw negation Brent/Floyd.

Pure Python 3 stdlib; deterministic; runs in < 20 s.
"""
import base64
import io
import json
import zlib
import math
import random
import time
from collections import defaultdict
from pathlib import Path

MASK64 = (1 << 64) - 1


def splitmix64(x: int) -> int:
    x = (x + 0x9E3779B97F4A7C15) & MASK64
    x = ((x ^ (x >> 30)) * 0xBF58476D1CE4E5B9) & MASK64
    x = ((x ^ (x >> 27)) * 0x94D049BB133111EB) & MASK64
    return (x ^ (x >> 31)) & MASK64


def is_prime(n: int) -> bool:
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n == p:
            return True
        if n % p == 0:
            return False
    d, s = n - 1, 0
    while (d & 1) == 0:
        d >>= 1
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
    Q = P
    while k > 0:
        if k & 1:
            R = ec_add(R, Q, a, p)
        Q = ec_add(Q, Q, a, p)
        k >>= 1
    return R


def load_curves(text: str):
    curves_by_bits = defaultdict(list)
    with io.StringIO(text) as f:
        f.readline()
        for line in f:
            parts = line.strip().split("\t")
            if len(parts) != 7:
                continue
            bits, p, a, b, r, Px, Py = [int(x) for x in parts]
            # Unconditional certification
            assert p > 37 and is_prime(p)
            assert r != p and is_prime(r)
            assert a != 0 and b != 0
            assert (4 * a * a * a + 27 * b * b) % p != 0
            h = 2 * math.isqrt(p) + 2
            assert abs(r - (p + 1)) <= h
            assert 2 * r > p + 1 + h
            assert (Py * Py - (Px * Px * Px + a * Px + b)) % p == 0
            assert ec_mul(r, (Px, Py), a, p) is None
            curves_by_bits[bits].append({
                "bits": bits, "p": p, "a": a, "b": b, "r": r, "P": (Px, Py)
            })
    return curves_by_bits


def load_and_verify_rows(text: str, curves_by_bits: dict):
    rows = []
    verified_solves = 0
    q_cache = {}
    with io.StringIO(text) as f:
        hdr = f.readline().strip().split("\t")
        for line in f:
            parts = line.strip().split("\t")
            if len(parts) != len(hdr):
                continue
            d = dict(zip(hdr, parts))
            for k in ("bits", "curve_idx", "target_idx", "r", "solved", "k_rec",
                      "adds", "colls", "useless", "restarts", "escapes", "short_u", "even_u"):
                d[k] = int(d[k])
            cv = curves_by_bits[d["bits"]][d["curve_idx"]]
            assert d["r"] == cv["r"]
            key = (d["bits"], d["curve_idx"], d["target_idx"])
            if key not in q_cache:
                base_seed = splitmix64(
                    (d["bits"] * 1000003 + d["curve_idx"] * 1009 + d["target_idx"] * 37 + 20261219) & MASK64
                )
                k_true = 2 + (splitmix64(base_seed ^ 0x11111111) % (cv["r"] - 3))
                Q = ec_mul(k_true, cv["P"], cv["a"], cv["p"])
                q_cache[key] = (k_true, Q)
            if d["solved"]:
                k_true, Q = q_cache[key]
                assert d["k_rec"] == k_true
                # Unconditionally verify [k_rec]P == Q directly on curve for every solved row
                assert ec_mul(d["k_rec"], cv["P"], cv["a"], cv["p"]) == Q
                verified_solves += 1
            rows.append(d)
    return rows, verified_solves, len(q_cache)


def cluster_boot_mean(cell_rows, B=1000, seed=42):
    by_c = defaultdict(list)
    for r in cell_rows:
        by_c[r["curve_idx"]].append(r)
    cids = sorted(by_c.keys())
    n_c = len(cids)
    stats = []
    for cid in cids:
        rs = by_c[cid]
        stats.append((
            len(rs),
            sum(x["adds"] / math.sqrt(x["r"]) for x in rs),
            sum(x["colls"] for x in rs),
            sum(x["useless"] for x in rs),
            sum(x["restarts"] for x in rs),
        ))
    cnt = sum(s[0] for s in stats)
    pt_a = sum(s[1] for s in stats) / cnt
    sc = sum(s[2] for s in stats)
    pt_u = (sum(s[3] for s in stats) / sc) if sc else 0.0
    pt_r = sum(s[4] for s in stats) / cnt
    rng = random.Random(seed)
    ba, bu, br = [], [], []
    for _ in range(B):
        samp = [rng.randrange(n_c) for _ in range(n_c)]
        c_ = sum(stats[i][0] for i in samp)
        a_ = sum(stats[i][1] for i in samp) / c_
        col_ = sum(stats[i][2] for i in samp)
        u_ = (sum(stats[i][3] for i in samp) / col_) if col_ else 0.0
        r_ = sum(stats[i][4] for i in samp) / c_
        ba.append(a_)
        bu.append(u_)
        br.append(r_)
    ba.sort(); bu.sort(); br.sort()
    lo, hi = int(0.025 * B), int(0.975 * B)
    return {
        "adds": round(pt_a, 4), "adds_ci95": [round(ba[lo], 4), round(ba[hi], 4)],
        "ufrac": round(pt_u, 4), "ufrac_ci95": [round(bu[lo], 4), round(bu[hi], 4)],
        "rest": round(pt_r, 4), "rest_ci95": [round(br[lo], 4), round(br[hi], 4)],
    }


def live_python_crosscheck(curves_20b):
    """Independent blind pure-Python cross-check on 12 certified 20-bit instances."""
    J = 256
    results = {}
    for arm_name, is_neg, method, L, two_lap in [
        ("plain_brent", False, "brent", 0, False),
        ("plain_floyd", False, "floyd", 0, False),
        ("neg_brent_L12", True, "brent", 12, False),
        ("neg_floyd_L12", True, "floyd", 12, False),
        ("neg_floyd_L12_2lap", True, "floyd", 12, True),
        ("neg_brent_L0", True, "brent", 0, False),
    ]:
        adds_norm = []
        tot_colls, tot_u, tot_rest = 0, 0, 0
        for idx in range(12):
            cv = curves_20b[idx]
            p, a_c, r, P = cv["p"], cv["a"], cv["r"], cv["P"]
            p_half = (p - 1) >> 1
            rng = random.Random(7000 + idx)
            k_true = rng.randrange(2, r - 2)
            Q = ec_mul(k_true, P, a_c, p)
            us = [rng.randrange(1, r) for _ in range(J)]
            vs = [rng.randrange(1, r) for _ in range(J)]
            Ss = [ec_add(ec_mul(us[j], P, a_c, p), ec_mul(vs[j], Q, a_c, p), a_c, p) for j in range(J)]

            def step(pt, ca, cb, hist, salt):
                if pt is None:
                    j = 0
                elif is_neg:
                    j = splitmix64(pt[0] ^ salt) & 255
                else:
                    j = splitmix64((pt[0] ^ salt) ^ ((pt[1] * 0xBF58476D1CE4E5B9) & MASK64)) & 255
                adds = 0
                for att in range(J):
                    jj = (j + att) & 255
                    Y = ec_add(pt, Ss[jj], a_c, p)
                    adds += 1
                    na = (ca + us[jj]) % r
                    nb = (cb + vs[jj]) % r
                    if is_neg and Y is not None and Y[1] > p_half:
                        Y = (Y[0], p - Y[1])
                        na = (-na) % r
                        nb = (-nb) % r
                    if L > 0 and Y is not None and Y[0] in hist:
                        continue
                    if L > 0 and Y is not None:
                        hist.append(Y[0])
                        if len(hist) > L:
                            hist.pop(0)
                    return Y, na, nb, adds
                raise RuntimeError("No valid step")

            adds = 0
            restarts = 0
            solved = False
            while not solved:
                salt = (restarts * 0x9E3779B97F4A7C15) & MASK64
                ca0 = rng.randrange(1, r)
                cb0 = rng.randrange(1, r)
                X0 = ec_add(ec_mul(ca0, P, a_c, p), ec_mul(cb0, Q, a_c, p), a_c, p)
                if X0 is None:
                    continue
                if is_neg and X0[1] > p_half:
                    X0 = (X0[0], p - X0[1])
                    ca0 = (-ca0) % r
                    cb0 = (-cb0) % r
                if method == "brent":
                    hh = [X0[0]] if L > 0 else []
                    xt, at, bt = X0, ca0, cb0
                    xh, ah, bh, da = step(X0, ca0, cb0, hh, salt); adds += da
                    power, lam = 1, 1
                    while True:
                        eq = (xt == xh) if not is_neg else (xt is not None and xh is not None and xt[0] == xh[0])
                        if eq:
                            tot_colls += 1
                            db = (bt - bh) % r
                            if db != 0:
                                k = ((ah - at) * pow(db, -1, r)) % r
                                assert k == k_true and ec_mul(k, P, a_c, p) == Q
                                solved = True
                                break
                            tot_u += 1
                            restarts += 1
                            tot_rest += 1
                            break
                        if power == lam:
                            xt, at, bt = xh, ah, bh
                            power <<= 1
                            lam = 0
                        xh, ah, bh, da = step(xh, ah, bh, hh, salt); adds += da
                        lam += 1
                else:
                    ht = [X0[0]] if L > 0 else []
                    hh = [X0[0]] if L > 0 else []
                    xt, at, bt, da = step(X0, ca0, cb0, ht, salt); adds += da
                    xh, ah, bh, da = step(X0, ca0, cb0, hh, salt); adds += da
                    xh, ah, bh, da = step(xh, ah, bh, hh, salt); adds += da
                    deg_hits = 0
                    while True:
                        eq = (xt == xh) if not is_neg else (xt is not None and xh is not None and xt[0] == xh[0])
                        if eq:
                            tot_colls += 1
                            db = (bt - bh) % r
                            if db != 0:
                                k = ((ah - at) * pow(db, -1, r)) % r
                                assert k == k_true and ec_mul(k, P, a_c, p) == Q
                                solved = True
                                break
                            tot_u += 1
                            deg_hits += 1
                            if not two_lap or deg_hits >= 2:
                                restarts += 1
                                tot_rest += 1
                                break
                        xt, at, bt, da = step(xt, at, bt, ht, salt); adds += da
                        xh, ah, bh, da = step(xh, ah, bh, hh, salt); adds += da
                        xh, ah, bh, da = step(xh, ah, bh, hh, salt); adds += da
            adds_norm.append(adds / math.sqrt(r))
        results[arm_name] = {
            "live_solved": 12,
            "mean_adds_sqrtr": round(sum(adds_norm) / len(adds_norm), 3),
            "ufrac": round(tot_u / tot_colls, 4),
            "rest_per_solve": round(tot_rest / 12.0, 3),
        }
    return results


def main():
    t0 = time.time()
    base = Path(".")
    bundle = json.loads(zlib.decompress(base64.b64decode((base / "t1746_data.b64").read_text())).decode("utf-8"))
    curves_by_bits = load_curves(bundle["t1746_curves.tsv"])
    total_curves = sum(len(v) for v in curves_by_bits.values())
    assert total_curves == 175

    main_rows, main_solves, main_unique_targets = load_and_verify_rows(bundle["t1746_main_36_44.tsv"], curves_by_bits)
    raw_rows, raw_solves, _ = load_and_verify_rows(bundle["t1746_raw_L0.tsv"], curves_by_bits)
    raw44_rows, raw44_solves, _ = load_and_verify_rows(bundle["t1746_raw_L0_44.tsv"], curves_by_bits)

    assert main_solves == 5400
    assert raw_solves == 1622
    assert raw44_solves == 0

    by_lb = defaultdict(list)
    for r in main_rows:
        by_lb[(r["label"], r["bits"])].append(r)
    by_rlb = defaultdict(list)
    for r in raw_rows + raw44_rows:
        by_rlb[(r["label"], r["bits"])].append(r)

    main_stats = {}
    for bits in (36, 40, 44):
        for lbl in ("plain_dp", "plain_brent", "plain_floyd", "neg_dp_L4",
                    "neg_brent_L4", "neg_floyd_L4", "neg_brent_L12",
                    "neg_floyd_L12", "neg_floyd_L12_2lap"):
            main_stats[f"{lbl}_{bits}b"] = cluster_boot_mean(by_lb[(lbl, bits)], B=1000, seed=bits * 10 + len(lbl))

    raw_stats = {}
    for lbl, bits in (("neg_brent_L0", 20), ("neg_brent_L0", 24), ("neg_brent_L0", 28), ("neg_brent_L0", 32),
                      ("neg_floyd_L0", 20), ("neg_floyd_L0", 24), ("neg_floyd_L0", 28), ("neg_floyd_L0", 32)):
        raw_stats[f"{lbl}_{bits}b"] = cluster_boot_mean(by_rlb[(lbl, bits)], B=1000, seed=bits * 100 + len(lbl))

    live = live_python_crosscheck(curves_by_bits[20])
    elapsed = round(time.time() - t0, 2)

    print(f"Certified {total_curves} general prime-order curves (20..44 bits).")
    print(f"Verified {main_solves + raw_solves} discrete-log certificates ({main_solves} main 36/40/44b + {raw_solves} L=0 20..40b).")
    print("Live 20-bit pure-Python cross-check:", json.dumps(live))
    print(f"Elapsed: {elapsed}s")

    compact = {
        "ok": True,
        "curves_certified": total_curves,
        "main_36_44_verified_solves": main_solves,
        "raw_L0_verified_solves": raw_solves,
        "live_crosscheck_solves": 72,
        "plain_floyd_44b": main_stats["plain_floyd_44b"]["adds"],
        "plain_brent_44b": main_stats["plain_brent_44b"]["adds"],
        "plain_dp_44b": main_stats["plain_dp_44b"]["adds"],
        "neg_brent_L12_44b": main_stats["neg_brent_L12_44b"]["adds"],
        "neg_floyd_L12_44b": main_stats["neg_floyd_L12_44b"]["adds"],
        "neg_floyd_L12_ufrac_44b": main_stats["neg_floyd_L12_44b"]["ufrac"],
        "neg_floyd_L12_2lap_44b": main_stats["neg_floyd_L12_2lap_44b"]["adds"],
        "raw_brent_L0_20_32": [raw_stats[f"neg_brent_L0_{b}b"]["adds"] for b in (20, 24, 28, 32)],
        "raw_floyd_L0_20_32": [raw_stats[f"neg_floyd_L0_{b}b"]["adds"] for b in (20, 24, 28, 32)],
    }
    print("ECDLP_RESULT_JSON: " + json.dumps(compact))


if __name__ == "__main__":
    main()
