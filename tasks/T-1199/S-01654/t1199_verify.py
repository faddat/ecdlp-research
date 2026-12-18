#!/usr/bin/env python3
"""Validate T-1199 measurement records, counts, and recompute the cost fit.

Reads only the submitted local text artifacts.  Pure Python 3 standard library.
"""
import csv
import json
import math
import random
import re
import statistics

TC = 2.2621571627409915  # t_{0.975, 9}
REPEATS = 10
W_LIST = (1, 4, 16, 64, 256, 1024)
CFGS = tuple("affine_%d" % w for w in W_LIST) + ("jacobian",)
SINGLE_STEPS = 1 << 22
ALL_STEPS = 1 << 20
THREADS_ALL = 10


def mean_ci(vals):
    m = statistics.mean(vals)
    sd = statistics.stdev(vals)
    half = TC * sd / math.sqrt(len(vals))
    return m, [m - half, m + half]



def ols(xs, ys):
    mx = sum(xs) / len(xs)
    my = sum(ys) / len(ys)
    b = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs)
    a = my - b * mx
    return a, b


def main():
    rows = list(csv.DictReader(open("t1199_measurements.csv")))
    assert len(rows) == 2 * len(CFGS) * REPEATS
    assert list(rows[0]) == ["mode", "config", "W", "repeat", "threads", "steps_per_thread",
                              "total_steps", "wall_sec", "ns_per_step_per_thread",
                              "total_Msteps_per_s", "checksum"]
    seen = set()
    for r in rows:
        key = (r["mode"], r["config"], int(r["repeat"]))
        assert key not in seen
        seen.add(key)
        mode = r["mode"]
        assert mode in ("single", "all")
        cfg = r["config"]
        assert cfg in CFGS
        W = int(r["W"])
        expected_W = 1 if cfg == "jacobian" else int(cfg.split("_")[1])
        assert W == expected_W
        assert int(r["repeat"]) in range(REPEATS)
        threads = 1 if mode == "single" else THREADS_ALL
        assert int(r["threads"]) == threads
        assert int(r["steps_per_thread"]) == (SINGLE_STEPS if mode == "single" else ALL_STEPS)
        assert int(r["total_steps"]) == threads * int(r["steps_per_thread"])
        wall = float(r["wall_sec"])
        ns = float(r["ns_per_step_per_thread"])
        rate = float(r["total_Msteps_per_s"])
        assert abs(ns - wall * 1e9 / int(r["steps_per_thread"])) < 1e-5
        assert abs(rate - int(r["total_steps"]) / wall / 1e6) < 1e-4
        assert int(r["checksum"], 16) != 0

    # Verification log and operation-count log.
    vtext = open("t1199_verify_out.txt").read()
    mt = re.search(r"verify_identical_walks=(\d+)", vtext)
    assert mt and int(mt.group(1)) == 6080
    verified_by_W = {}
    for line in vtext.splitlines():
        mm = re.match(r"verify W=(\d+) trails=(\d+) identical=(\d+)", line)
        if mm:
            w, n, ok = map(int, mm.groups())
            assert w in W_LIST and n == ok and n >= 1000
            verified_by_W[w] = n
    assert set(verified_by_W) == set(W_LIST)
    assert sum(verified_by_W.values()) == 6080
    assert "field_euler_ok=1" in vtext and "jump_table_on_curve=32" in vtext

    counts = {}
    for line in open("t1199_counts_out.txt").read().splitlines():
        mm = re.match(r"count affine W=(\d+) total_mul=(\d+) total_sqr=(\d+) total_inv=(\d+)", line)
        if mm:
            w, m, s, inv = map(int, mm.groups())
            assert m == 5 * w - 3 and s == w and inv == 1
            counts[str(w)] = {"mul_per_step": m / w, "sqr_per_step": s / w,
                              "inv_per_step": inv / w}
        elif line.startswith("count jacobian "):
            assert "total_mul=7 total_sqr=4 total_inv=0" in line
            counts["jacobian"] = {"mul_per_step": 7, "sqr_per_step": 4, "inv_per_step": 0}
        elif line.startswith("count jac_to_affine "):
            assert "total_mul=3 total_sqr=1 total_inv=1" in line
            counts["jac_to_affine"] = {"mul_per_step": 3, "sqr_per_step": 1, "inv_per_step": 1}
    assert set(counts) == set(map(str, W_LIST)) | {"jacobian", "jac_to_affine"}

    inv_vals = [float(m.group(1)) for m in re.finditer(
        r"ns_per_inv=([0-9.]+)", open("t1199_invcost.txt").read())]
    assert len(inv_vals) == 10
    inv_mean, inv_ci = mean_ci(inv_vals)

    grouped = {}
    for mode in ("single", "all"):
        for cfg in CFGS:
            rr = [r for r in rows if r["mode"] == mode and r["config"] == cfg]
            assert len(rr) == REPEATS
            ns = [float(r["ns_per_step_per_thread"]) for r in rr]
            rt = [float(r["total_Msteps_per_s"]) for r in rr]
            nm, nci = mean_ci(ns)
            rm, rci = mean_ci(rt)
            grouped[(mode, cfg)] = (nm, nci, rm, rci)

    # Per-repeat weighted OLS fits over W in the six-point grid (equal x weights).
    fits = {}
    for mode in ("single", "all"):
        av, bv, jv = [], [], []
        for rep in range(REPEATS):
            xs = [1.0 / w for w in W_LIST]
            ys = [float(next(r for r in rows if r["mode"] == mode and r["config"] == "affine_%d" % w
                                 and int(r["repeat"]) == rep)["ns_per_step_per_thread"]) for w in W_LIST]
            a, b = ols(xs, ys)
            av.append(a); bv.append(b)
            jv.append(float(next(r for r in rows if r["mode"] == mode and r["config"] == "jacobian"
                                  and int(r["repeat"]) == rep)["ns_per_step_per_thread"]))
        a = statistics.mean(av); b = statistics.mean(bv); j = statistics.mean(jv)
        # Pooled R^2 from the means over repeats.
        ymeans = [statistics.mean(float(r["ns_per_step_per_thread"]) for r in rows
                                  if r["mode"] == mode and r["config"] == "affine_%d" % w)
                  for w in W_LIST]
        m = sum(ymeans) / len(ymeans)
        ssres = sum((y - (a + b / w)) ** 2 for y, w in zip(ymeans, W_LIST))
        sst = sum((y - m) ** 2 for y in ymeans)
        r2 = 1 - ssres / sst
        am, aci = mean_ci(av); bm, bci = mean_ci(bv); jm, jci = mean_ci(jv)
        wstar = bm / (jm - am)

        # Bootstrap 95% percentile CI for W*, resampling repeat-level fits.
        rng = random.Random(20261218)
        boot = []
        for _ in range(100000):
            inds = [rng.randrange(REPEATS) for _ in range(REPEATS)]
            aa = statistics.mean(av[i] for i in inds)
            bb = statistics.mean(bv[i] for i in inds)
            jj = statistics.mean(jv[i] for i in inds)
            if jj > aa:
                boot.append(bb / (jj - aa))
        boot.sort()
        wci = [boot[int(0.025 * len(boot))], boot[int(0.975 * len(boot))]]
        fits[mode] = {
            "a_ns": am, "a_ci95": aci, "b_ns": bm, "b_ci95": bci,
            "jacobian_ns": jm, "jacobian_ci95": jci,
            "w_star": wstar, "w_star_boot_ci95": wci,
            "pooled_r2": r2,
        }

    single_rates = {cfg: grouped[("single", cfg)][2] for cfg in CFGS}
    all_rates = {cfg: grouped[("all", cfg)][2] for cfg in CFGS}
    best_single_cfg = max(single_rates, key=single_rates.get)
    best_all_cfg = max(all_rates, key=all_rates.get)
    ref = 4.5  # S-01622/S-01619 reported measured I-006 throughput per thread, million adds/s
    summary = {
        "ok": True,
        "repeats": REPEATS,
        "measurements": len(rows),
        "rows_checked": len(seen),
        "verified_walks": 6080,
        "verified_by_W": {str(k): v for k, v in sorted(verified_by_W.items())},
        "counts_checked": True,
        "inversion_ns_mean": inv_mean,
        "inversion_ns_ci95": inv_ci,
        "inversion_repeats": len(inv_vals),
        "counts_per_step": counts,
        "single": fits["single"],
        "allcore": fits["all"],
        "single_mean_ns_by_config": {cfg: grouped[("single", cfg)][0] for cfg in CFGS},
        "allcore_mean_ns_per_thread_by_config": {cfg: grouped[("all", cfg)][0] for cfg in CFGS},
        "single_mean_rate_Msteps_s_by_config": single_rates,
        "allcore_mean_rate_Msteps_s_by_config": all_rates,
        "best_single_config": best_single_cfg,
        "best_single_rate_Msteps_s": single_rates[best_single_cfg],
        "best_allcore_config": best_all_cfg,
        "best_allcore_total_rate_Msteps_s": all_rates[best_all_cfg],
        "i006_reference_per_thread_Msteps_s": ref,
        "best_single_speedup_vs_i006": single_rates[best_single_cfg] / ref,
        "best_allcore_equivalent_per_thread_Msteps_s": all_rates[best_all_cfg] / THREADS_ALL,
        "best_allcore_equivalent_speedup_vs_i006": (all_rates[best_all_cfg] / THREADS_ALL) / ref,
    }
    print(json.dumps(summary, separators=(",", ":"), sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
