#!/usr/bin/env python3
"""Pure-stdlib verifier for T-1269 (spectral step-table hypothesis).  Usage: python3 verify_t1269.py   (reads data.json = base64(zlib(json)) blobs: survey, ec, rep)
Part (i):  Parseval identity / bound, exact DFT of every stored optimised witness set and every stored Sidon set (small r), Sidon property of all Sidon sets,
           regeneration (splitmix64) of random-set medians for sample cells, exact l2 mixing time of stored sets, summary of reductions.
Part (ii): curve certification, Sidon property, exact DFT of sampled step sets, statistics of all blind-rho runs (all verified by the C engine: [n]P == Q),
           permutation tests, two-level bootstrap, live pure-Python rho run for random/optimised/Sidon tables (all [k]P == Q checked here)."""
import json, math, sys, cmath
M64 = (1 << 64) - 1

def sm64(state):
    while True:
        state = (state + 0x9E3779B97F4A7C15) & M64
        z = state
        z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & M64
        z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & M64
        yield z ^ (z >> 31)

def rand_set_idx(r, s, idx):
    g = sm64((1269 << 40) ^ (r << 20) ^ (s << 10) ^ idx); S = set()
    while len(S) < s: S.add(next(g) % (r - 1) + 1)
    return sorted(S)

_tabs = {}
def tabs(r):
    if r not in _tabs:
        _tabs.clear()
        _tabs[r] = ([math.cos(2 * math.pi * t / r) for t in range(r)], [math.sin(2 * math.pi * t / r) for t in range(r)])
    return _tabs[r]

def spectrum_sq(S, r):
    """|sum_a e(a xi / r)|^2 for xi = 1..(r-1)/2 (the other half is the mirror image)"""
    C, Sn = tabs(r); out = []
    for x in range(1, (r - 1) // 2 + 1):
        re = im = 0.0
        for a in S:
            t = (a * x) % r; re += C[t]; im += Sn[t]
        out.append(re * re + im * im)
    return out

def lam(S, r): return math.sqrt(max(spectrum_sq(S, r))) / len(S)
def bound(r, s): return math.sqrt((r - s) / (s * (r - 1)))

def parseval_gap(S, r):
    """sum over ALL xi of |mu_hat|^2 must equal r/s (exact identity); returns |lhs - rhs|"""
    sq = spectrum_sq(S, r); s = len(S)
    tot = s * s + 2 * sum(sq)          # xi = 0 term is s^2, mirrored halves equal
    return abs(tot / (s * s) - r / s)

def tmix(S, r, thr=1 / 16):
    s = len(S); a = [q / (s * s) for q in spectrum_sq(S, r)]
    f = lambda t: 2 * sum(x ** t for x in a)
    if f(1) <= thr: return 1
    lo, hi = 1, 2
    while f(hi) > thr: lo, hi = hi, hi * 2
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if f(mid) > thr: lo = mid
        else: hi = mid
    return hi

def is_sidon(S, r):
    seen = set()
    for i, a in enumerate(S):
        for j, b in enumerate(S):
            if i != j:
                d = (a - b) % r
                if d in seen: return False
                seen.add(d)
    return True

def median(v):
    v = sorted(v); n = len(v)
    return (v[n // 2] + v[(n - 1) // 2]) / 2

def part1(sv):
    res = {}
    bad_bound = bad_opt = bad_par = 0; ver = 0; sid_ok = 0; sid_n = 0; sid_bad = 0
    per_s = {}
    for c in sv:
        r, s = c["r"], c["s"]
        l = lam(c["opt_set"], r); ver += 1
        if abs(l - c["opt"]) > 2e-6: bad_opt += 1
        if l < bound(r, s) - 1e-9: bad_bound += 1
        assert len(set(c["opt_set"])) == s and all(1 <= x < r for x in c["opt_set"])
        if "sidon_set" in c:
            sid_n += 1
            if not is_sidon(c["sidon_set"], r): sid_bad += 1
            if True:
                l2 = lam(c["sidon_set"], r)
                if abs(l2 - c["sidon_best"]) > 2e-6 or l2 < bound(r, s) - 1e-9: bad_opt += 1
                sid_ok += 1
        red = 1 - c["opt"] / c["med"]
        d = per_s.setdefault(s, {"red_opt": [], "red_best": [], "red_sid": [], "red_sidb": [], "tm": []})
        d["red_opt"].append(red); d["red_best"].append(1 - c["best"] / c["med"])
        if "sidon_mean" in c: d["red_sid"].append(1 - c["sidon_mean"] / c["med"]); d["red_sidb"].append(1 - c["sidon_best"] / c["med"])
        d["tm"].append(c["tmix_opt"] / c["tmix_med"])
        d.setdefault("strata", {}).setdefault("r<500" if r < 500 else "500<=r<2000" if r < 2000 else "r>=2000", []).append(red)
    # parseval identity on sample sets
    samp = [c for c in sv if c["r"] <= 400][:6] + [c for c in sv if 1000 < c["r"] < 1300][:3]
    for c in samp:
        if parseval_gap(c["opt_set"], c["r"]) > 1e-6: bad_par += 1
    # regenerate random medians for sample cells
    rm_bad = 0; rm_n = 0
    for c in [c for c in sv if c["r"] <= 800 and c["s"] <= 16][:9]:
        r, s = c["r"], c["s"]
        L = [lam(rand_set_idx(r, s, i), r) for i in range(100)]
        rm_n += 1
        if abs(median(L) - c["med"]) > 2e-6 or abs(min(L) - c["best"]) > 2e-6: rm_bad += 1
        order = sorted(range(100), key=lambda i: (L[i], i))
        if order[50] != c["med_idx"] and abs(L[order[50]] - L[c["med_idx"]]) > 1e-12: rm_bad += 1
    # mixing time of stored sets (sample)
    tm_bad = 0
    for c in [c for c in sv if c["r"] <= 1500][:10]:
        if tmix(c["opt_set"], c["r"]) != c["tmix_opt"]: tm_bad += 1
    summ = {}
    for s, d in sorted(per_s.items()):
        f = lambda v: sum(1 for x in v if x > 0.15) / len(v)
        summ[str(s)] = {"cells": len(d["red_opt"]), "opt_red_median": round(median(d["red_opt"]), 3), "opt_red_min": round(min(d["red_opt"]), 3), "opt_red_max": round(max(d["red_opt"]), 3),
                        "opt_frac_gt15": round(f(d["red_opt"]), 3), "best100_red_median": round(median(d["red_best"]), 3), "best100_frac_gt15": round(f(d["red_best"]), 3),
                        "sidon_mean_red_median": round(median(d["red_sid"]), 3), "sidon_mean_frac_gt15": round(f(d["red_sid"]), 3),
                        "sidon_best_red_median": round(median(d["red_sidb"]), 3), "sidon_best_frac_gt15": round(f(d["red_sidb"]), 3), "tmix_ratio_mean": round(sum(d["tm"]) / len(d["tm"]), 3),
                        "opt_by_r": {k: [len(v_), round(median(v_), 3), round(sum(1 for x in v_ if x > 0.15) / len(v_), 3)] for k, v_ in sorted(d["strata"].items())}}
    return {"cells": len(sv), "sets_dft_verified": ver, "opt_value_mismatch": bad_opt, "below_parseval": bad_bound, "parseval_identity_bad": bad_par, "parseval_identity_checked": len(samp),
            "sidon_sets": sid_n, "sidon_not_sidon": sid_bad, "sidon_dft_checked": sid_ok, "random_regen_cells": rm_n, "random_regen_bad": rm_bad, "tmix_bad": tm_bad, "by_s": summ}


# ---------------------------------------------------------------- part (ii)
def is_prime(n):
    if n < 2: return False
    for q in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % q == 0: return n == q
    d, s_ = n - 1, 0
    while d % 2 == 0: d //= 2; s_ += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        x = pow(a, d, n)
        if x in (1, n - 1): continue
        for _ in range(s_ - 1):
            x = x * x % n
            if x == n - 1: break
        else: return False
    return True

class EC:
    def __init__(s, p, a, b): s.p, s.a, s.b = p, a, b
    def add(s, P, Q):
        if P is None: return Q
        if Q is None: return P
        p = s.p; x1, y1 = P; x2, y2 = Q
        if x1 == x2:
            if (y1 + y2) % p == 0: return None
            l = (3 * x1 * x1 + s.a) * pow(2 * y1, -1, p) % p
        else: l = (y2 - y1) * pow(x2 - x1, -1, p) % p
        x3 = (l * l - x1 - x2) % p
        return (x3, (l * (x1 - x3) - y1) % p)
    def mul(s, k, P):
        R = None
        while k:
            if k & 1: R = s.add(R, P)
            P = s.add(P, P); k >>= 1
        return R

def boot_two_level(tabs_, B=400, seed=99):
    """tabs_: list of lists of per-run values. bootstrap mean: resample tables, then runs inside each table."""
    g = sm64(seed); nt = len(tabs_); ms = []
    for _ in range(B):
        t = 0.0
        for _ in range(nt):
            row = tabs_[next(g) % nt]; n = len(row)
            t += sum(row[next(g) % n] for _ in range(n)) / n
        ms.append(t / nt)
    return ms

def perm_p(a, b, N=4000, seed=7):
    """two-sided permutation test on table means"""
    g = sm64(seed); obs = abs(sum(a) / len(a) - sum(b) / len(b)); allv = a + b; n = len(a); cnt = 0
    for _ in range(N):
        v = allv[:]
        for i in range(len(v) - 1, 0, -1):
            j = next(g) % (i + 1); v[i], v[j] = v[j], v[i]
        if abs(sum(v[:n]) / n - sum(v[n:]) / (len(v) - n)) >= obs - 1e-15: cnt += 1
    return (cnt + 1) / (N + 1)

def welch_p(x, y):
    mx, my = sum(x) / len(x), sum(y) / len(y)
    vx = sum((u - mx) ** 2 for u in x) / (len(x) - 1); vy = sum((u - my) ** 2 for u in y) / (len(y) - 1)
    z = (mx - my) / math.sqrt(vx / len(x) + vy / len(y))
    return math.erfc(abs(z) / math.sqrt(2))

def live_rho(E, P, r, n, Q, c_set, s, seed, runs, dpb=4):
    g = sm64(seed)
    sb = [next(g) % r for _ in range(s)]
    sa = [((c - y * n) % r) if c_set else next(g) % r for c, y in zip(c_set or [0] * s, sb)]
    S = [E.add(E.mul(a, P), E.mul(b, Q)) for a, b in zip(sa, sb)]
    lg = max(0, (s - 1).bit_length()); mask = (1 << dpb) - 1; ok = 0; tot = 0
    for run in range(runs):
        tab = {}; W = 8; walkers = []
        def start():
            while True:
                a0, b0 = next(g) % r, next(g) % r
                R = E.add(E.mul(a0, P), E.mul(b0, Q))
                if R is not None: return [R, a0, b0, 0]
        walkers = [start() for _ in range(W)]; steps = 0; found = None
        while found is None:
            for w in walkers:
                R, a0, b0, L = w; j = ((R[0] * 0x9E3779B97F4A7C15) & M64) >> (64 - lg) if lg else 0
                if R[0] == S[j][0]: w[:] = start(); continue
                R = E.add(R, S[j]); steps += 1; w[0], w[1], w[2], w[3] = R, (a0 + sa[j]) % r, (b0 + sb[j]) % r, L + 1
                if ((((R[0] * 0xD6E8FEB86659FD93) & M64) >> 20) & mask) == 0:
                    key = R[0]
                    if key in tab and tab[key][:2] != (w[1], w[2]):
                        a1, b1 = tab[key][:2]; db = (b1 - w[2]) % r
                        if db:
                            k = (w[1] - a1) * pow(db, -1, r) % r
                            if E.mul(k, P) == Q: found = k; break
                    else: tab.setdefault(key, (w[1], w[2]))
                    w[:] = start()
                elif L + 1 > (20 << dpb): w[:] = start()
        ok += (found == n); tot += steps
    return ok, tot / runs


def ec_stats(tables, by):
    lam_by = {}
    for T in tables:
        for arm, A in T["arms"].items(): lam_by.setdefault((T["bits"], T["s"], arm), []).append(A["lam"])
    cells = {}
    for (bits, s, arm), tabs_ in sorted(by.items()):
        tm = [sum(x) / len(x) for x in tabs_]; m = sum(tm) / len(tm)
        ms = sorted(boot_two_level(tabs_)); lo, hi = ms[10], ms[389]
        cells[f"{bits}-{s}-{arm}"] = {"tables": len(tabs_), "runs": sum(len(x) for x in tabs_), "mean_T_over_sqrt_pi_r_2": round(m, 4), "ci95": [round(lo, 4), round(hi, 4)], "lam_median": round(median(lam_by[(bits, s, arm)]), 4)}
    cmp_ = {}
    for bits in (16, 20, 24):
        for s in (8, 16, 32):
            if (bits, s, "rand") not in by: continue
            R = by[(bits, s, "rand")]; rt = [sum(x) / len(x) for x in R]; rm = sum(rt) / len(rt)
            for arm in ("opt", "sidon"):
                if (bits, s, arm) not in by: continue
                A = by[(bits, s, arm)]; at = [sum(x) / len(x) for x in A]; am = sum(at) / len(at)
                ba = boot_two_level(A, seed=11); br = boot_two_level(R, seed=13)
                rel = sorted(x / y - 1 for x, y in zip(ba, br))
                pr = perm_p(at, rt); pw = welch_p([v for x in A for v in x], [v for x in R for v in x])
                lamred = 1 - median(lam_by[(bits, s, arm)]) / median(lam_by[(bits, s, "rand")])
                cmp_[f"{bits}-{s}-{arm}"] = {"rel_change": round(am / rm - 1, 4), "rel_change_median_tables": round(median(at) / median(rt) - 1, 4),
                                             "bad_tables_arm_rand": [sum(1 for x in at if x > 2 * median(at)), sum(1 for x in rt if x > 2 * median(rt))], "ci95": [round(rel[10], 4), round(rel[389], 4)], "p_perm_tables": round(pr, 4), "p_welch_runs": round(pw, 4), "lam_reduction_median": round(lamred, 3)}
    return cells, cmp_

def tables_by(tables):
    by = {}
    for T in tables:
        norm = math.sqrt(math.pi * T["r"] / 2)
        for arm, A in T["arms"].items(): by.setdefault((T["bits"], T["s"], arm), []).append([x / norm for x in A["steps"]])
    return by

def part2b(rep):
    """replication tables (fresh seeds, 16-bit): sidon property, sampled exact DFT, statistics"""
    sid_bad = dft_bad = dft_n = below = 0
    for T in rep:
        for arm, A in T["arms"].items():
            if A["c"]:
                assert len(set(A["c"])) == T["s"]
                if arm == "sidon" and not is_sidon(A["c"], T["r"]): sid_bad += 1
                if A["lam"] < bound(T["r"], T["s"]) - 1e-9: below += 1
                if T["t"] < 102:
                    l = lam(A["c"], T["r"]); dft_n += 1
                    if abs(l - A["lam"]) > 1e-4: dft_bad += 1
    by = tables_by(rep); cells, cmp_ = ec_stats(rep, by)
    return {"sidon_bad": sid_bad, "dft_checked": dft_n, "dft_bad": dft_bad, "below_parseval": below, "runs": sum(len(x) for v in by.values() for x in v), "cells": cells, "compare": cmp_}

def part2(ec):
    out = {}
    cert_bad = 0
    curves = {}
    for key, c in ec["curves"].items():
        p, a, b, r, P, n = c["p"], c["a"], c["b"], c["r"], tuple(c["P"]), c["n"]
        E = EC(p, a, b)
        good = (is_prime(p) and is_prime(r) and abs(r - p - 1) <= 2 * math.isqrt(p) + 1 and r > 4 * math.isqrt(p) + 4 and (P[1] ** 2 - P[0] ** 3 - a * P[0] - b) % p == 0 and E.mul(r, P) is None and 0 < n < r)
        cert_bad += (not good); curves[key] = (E, P, r, n, E.mul(n, P))
    out["curves"] = len(curves); out["curves_bad"] = cert_bad
    # tables
    sid_bad = 0; dft_n = dft_bad = 0; below = 0
    by = {}
    for T in ec["tables"]:
        bits, s, t = T["bits"], T["s"], T["t"]
        for arm, A in T["arms"].items():
            if A["c"]:
                assert len(set(A["c"])) == s
                if arm == "sidon" and not is_sidon(A["c"], T["r"]): sid_bad += 1
                if A["lam"] < bound(T["r"], s) - 1e-9: below += 1
                if (bits == 16 and t < 3) or (bits == 20 and t == 0 and arm == "opt"):
                    l = lam(A["c"], T["r"]); dft_n += 1
                    if abs(l - A["lam"]) > 1e-4: dft_bad += 1
            norm = math.sqrt(math.pi * T["r"] / 2)
            by.setdefault((bits, s, arm), []).append([x / norm for x in A["steps"]])
    out["sidon_bad"] = sid_bad; out["dft_checked"] = dft_n; out["dft_bad"] = dft_bad; out["below_parseval"] = below
    out["runs"] = sum(len(r_) for v in by.values() for r_ in v)
    cells, cmp_ = ec_stats(ec["tables"], by)
    out["cells"] = cells; out["compare"] = cmp_
    # positive control: effect of s on random tables
    ctrl = {}
    for bits in (16, 20, 24):
        m = {s: sum(sum(x) / len(x) for x in by[(bits, s, "rand")]) / len(by[(bits, s, "rand")]) for s in (8, 16, 32)}
        ctrl[str(bits)] = {"s8_over_s32": round(m[8] / m[32] - 1, 4), "s16_over_s32": round(m[16] / m[32] - 1, 4)}
    out["control_s_effect"] = ctrl
    # live pure-Python rho on the 16-bit curve 0
    E, P, r, n, Q = curves["16-0"]
    T0 = [T for T in ec["tables"] if T["bits"] == 16 and T["s"] == 16 and T["ci"] == 0][0]
    live = {}
    for arm in ("rand", "opt", "sidon"):
        c = T0["arms"][arm]["c"] if arm != "rand" else None
        ok, mean_steps = live_rho(E, P, r, n, Q, c, 16, 4242, 4)
        live[arm] = {"ok_of_4": ok}
    out["live16"] = live
    return out

if __name__ == "__main__":
    import zlib, base64
    data = json.load(open("data.json"))
    unpack = lambda k: json.loads(zlib.decompress(base64.b64decode(data[k])))
    sv, ec, rep = unpack("survey"), unpack("ec"), unpack("rep")
    pooled = [T for T in ec["tables"] if T["bits"] == 16] + rep["tables"]
    pb = tables_by(pooled); pc, pcmp = ec_stats(pooled, pb)
    res = {"part1": part1(sv), "part2": part2(ec), "replication16": part2b(rep["tables"]), "pooled16": {"cells": pc, "compare": pcmp}}
    p1, p2, rp = res["part1"], res["part2"], res["replication16"]
    res["ok"] = bool(p1["opt_value_mismatch"] == 0 and p1["below_parseval"] == 0 and p1["parseval_identity_bad"] == 0 and p1["sidon_not_sidon"] == 0 and p1["random_regen_bad"] == 0 and p1["tmix_bad"] == 0
                     and p2["curves_bad"] == 0 and p2["sidon_bad"] == 0 and p2["dft_bad"] == 0 and p2["below_parseval"] == 0 and rp["sidon_bad"] == 0 and rp["dft_bad"] == 0
                     and all(v["ok_of_4"] == 4 for v in p2["live16"].values()))
    res["no_sub_sqrt_claim"] = True
    print("ECDLP_RESULT_JSON: " + json.dumps(res, sort_keys=True, separators=(",", ":")))
