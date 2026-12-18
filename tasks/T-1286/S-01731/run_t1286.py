#!/usr/bin/env python3
"""
run_t1286.py -- Production benchmark driver for T-1286 (R22.3):
Runs 100 independent blind real-EC solves per (W, variant) cell across
W in {2^24, 2^28, 2^32} and variants {1d_g2, 2d_plain, 2d_g6} (= 900 main solves)
plus a 40-solve cycle-escape ablation on 2d_g6 at W=2^24 on certified 48-bit j=0 curve.
Secret never enters the C binary; Python verifies every [k1 + k2*lam]P == Q.
"""
import base64
import gzip
import json
import math
import os
import random
import statistics
import subprocess
import time

WD = os.path.dirname(os.path.abspath(__file__))

CURVE = {
    "bits": 48,
    "p": 281474976710143,
    "c": 513,
    "b": 5,
    "r": 281474965731367,
    "P": [3, 208469848170238],
    "beta": 250391575663873,
    "lam": 169928142579125,
}

# Fairly tuned parameters (chosen on separate tuning seeds 70000+; production uses 100000+)
# dpb = wl//2 - 8 keeps ~150-350 DPs stored cleanly across all W
VAR_CFG = {
    0: {"name": "1d_g2", "jscale": 4.0, "nwalk": 32},
    1: {"name": "2d_plain", "jscale": 0.45, "nwalk": 32},
    2: {"name": "2d_g6", "jscale": 3.0, "nwalk": 32},
}
WIDTHS = [24, 28, 32]
N_PER_CELL = 100


def ec_add(A, B, p):
    if A is None:
        return B
    if B is None:
        return A
    x1, y1 = A
    x2, y2 = B
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        l = (3 * x1 * x1) * pow((2 * y1) % p, p - 2, p) % p
    else:
        l = (y2 - y1) * pow((x2 - x1) % p, p - 2, p) % p
    x3 = (l * l - x1 - x2) % p
    return (x3, (l * (x1 - x3) - y1) % p)


def ec_mul(k, P, p):
    R = None
    A = P
    while k > 0:
        if k & 1:
            R = ec_add(R, A, p)
        A = ec_add(A, A, p)
        k >>= 1
    return R


def sample_secret(var, wl, seed):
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


def main():
    t0 = time.time()
    p, b, r, P, beta, lam = (
        CURVE["p"], CURVE["b"], CURVE["r"], tuple(CURVE["P"]), CURVE["beta"], CURVE["lam"]
    )
    bin_path = os.path.join(WD, "eisenstein_kang")

    jobs = []
    meta = []

    # Main 9 cells: 3 widths x 3 variants x 100 solves = 900 solves
    for wl in WIDTHS:
        dpb = wl // 2 - 8  # 4, 6, 8 for 24, 28, 32
        for var in (0, 1, 2):
            cfg = VAR_CFG[var]
            for s in range(1, N_PER_CELL + 1):
                # Pair 2d_plain and 2d_g6 on the EXACT same (k1, k2) Eisenstein secrets!
                sec_seed = 100000 + wl * 1000 + (0 if var == 0 else 500) + s
                k1, k2 = sample_secret(var, wl, sec_seed)
                n_mod_r = (k1 + k2 * lam) % r
                Q = ec_mul(n_mod_r, P, p)
                run_seed = 200000 + wl * 1000 + s
                cmd = (
                    f"run {p} {b} {r} {P[0]} {P[1]} {Q[0]} {Q[1]} {beta} {lam} "
                    f"{var} {wl} {dpb} {cfg['nwalk']} {cfg['jscale']} 1 {run_seed}"
                )
                jobs.append(cmd)
                meta.append({
                    "group": "main", "wl": wl, "var": var, "dpb": dpb,
                    "idx": s, "sec_seed": sec_seed, "run_seed": run_seed,
                    "k1": k1, "k2": k2, "n_mod_r": n_mod_r, "Q": Q,
                })

    # Cycle-escape ablation at W=2^24 on 2d_g6 (40 solves with escape=0 vs paired escape=1)
    for esc in (0, 1):
        for s in range(1, 41):
            sec_seed = 300000 + s
            k1, k2 = sample_secret(2, 24, sec_seed)
            n_mod_r = (k1 + k2 * lam) % r
            Q = ec_mul(n_mod_r, P, p)
            run_seed = 400000 + s
            cmd = (
                f"run {p} {b} {r} {P[0]} {P[1]} {Q[0]} {Q[1]} {beta} {lam} "
                f"2 24 4 32 3.0 {esc} {run_seed}"
            )
            jobs.append(cmd)
            meta.append({
                "group": f"ablation_esc{esc}", "wl": 24, "var": 2, "dpb": 4,
                "idx": s, "sec_seed": sec_seed, "run_seed": run_seed,
                "k1": k1, "k2": k2, "n_mod_r": n_mod_r, "Q": Q,
            })

    print(f"Launching {len(jobs)} blind real-EC solves in eisenstein_kang batch...", flush=True)
    out_lines = subprocess.check_output(
        [bin_path, "batch"], input=("\n".join(jobs) + "\n").encode()
    ).decode().splitlines()
    assert len(out_lines) == len(jobs)

    records = []
    for ln, m in zip(out_lines, meta):
        d = json.loads(ln)
        assert d["ok"] == 1, f"Failed solve: {m} -> {d}"
        assert d["n_mod_r"] == m["n_mod_r"], f"n mismatch: {d} vs {m}"
        assert d["k1"] == m["k1"] and d["k2"] == m["k2"], f"(k1,k2) mismatch: {d} vs {m}"
        assert ec_mul(d["n_mod_r"], P, p) == m["Q"], "EC verify failed!"
        records.append({
            "g": m["group"], "wl": m["wl"], "v": m["var"], "dpb": m["dpb"],
            "ss": m["sec_seed"], "rs": m["run_seed"],
            "k1": m["k1"], "k2": m["k2"], "fk1": d["k1"], "fk2": d["k2"],
            "n": m["n_mod_r"], "fn": d["n_mod_r"],
            "ops": d["ops"], "dps": d["dps"], "ent": d["entries"],
            "ul": d["useless"], "rst": d["restarts"], "esc": d["escapes"],
        })

    bundle = {
        "curve": CURVE,
        "var_cfg": {str(k): v for k, v in VAR_CFG.items()},
        "widths": WIDTHS,
        "n_per_cell": N_PER_CELL,
        "records": records,
    }
    raw_bytes = json.dumps(bundle, separators=(",", ":")).encode()
    b64 = base64.b64encode(gzip.compress(raw_bytes, compresslevel=9)).decode()
    with open(os.path.join(WD, "t1286_raw.b64"), "w") as f:
        f.write(b64)

    elapsed = round(time.time() - t0, 2)
    print(f"DONE: {len(records)} / {len(records)} verified blind EC solves in {elapsed}s; t1286_raw.b64 = {len(b64)} bytes")

    # Quick summary printout
    for wl in WIDTHS:
        sw = math.sqrt(1 << wl)
        print(f"=== W = 2^{wl} ===")
        means = {}
        for var in (0, 1, 2):
            sub = [x for x in records if x["g"] == "main" and x["wl"] == wl and x["v"] == var]
            vals = [x["ops"] / sw for x in sub]
            mu = statistics.mean(vals)
            med = statistics.median(vals)
            ul_rate = statistics.mean(x["ul"] / (x["ul"] + 1) for x in sub)
            means[var] = mu
            print(f"  {VAR_CFG[var]['name']:9s}: mean={mu:.3f} med={med:.3f} ent={statistics.mean(x['ent'] for x in sub):.1f} ul_frac={ul_rate:.3f} rst={statistics.mean(x['rst'] for x in sub):.1f} esc={statistics.mean(x['esc'] for x in sub):.1f}")
        print(f"  Speedup 1d_g2/2d_g6 = {means[0]/means[2]:.3f}x | 2d_plain/2d_g6 = {means[1]/means[2]:.3f}x")

    for esc in (0, 1):
        sub = [x for x in records if x["g"] == f"ablation_esc{esc}"]
        sw = math.sqrt(1 << 24)
        print(f"Ablation 2d_g6 W=2^24 esc={esc}: mean={statistics.mean(x['ops']/sw for x in sub):.3f} rst={statistics.mean(x['rst'] for x in sub):.1f} esc_cnt={statistics.mean(x['esc'] for x in sub):.1f}")


if __name__ == "__main__":
    main()
