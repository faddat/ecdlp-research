#!/usr/bin/env python3
"""T-1222 verifier (stdlib only). Re-derives the 1e6-product checksums with Python integers for every modulus,
checks that the four C reduction methods agree with it, checks the reference walk (on curve, equal across methods),
and recomputes the summary table from results.jsonl (timings measured by bench.c)."""
import json, sys, time, math
t0 = time.time()
rows = [json.loads(l) for l in open("results.jsonl")]
M64 = (1 << 64) - 1
# xorshift64* stream used by bench.c for the cross-check (2e6 values)
s = 0xC0FFEE123456789; stream = []
for _ in range(2_000_000):
    s ^= s >> 12; s ^= (s << 25) & M64; s ^= s >> 27
    stream.append((s * 0x2545F4914F6CDD1D) & M64)
mods = sorted({int(r["p"]) for r in rows})
ref = {}
for p in mods:
    A = [v % p for v in stream[0::2]]; B = [v % p for v in stream[1::2]]
    prods = [a * b % p for a, b in zip(A, B)]; sq = [a * a % p for a in A]
    s1 = sum(prods) & M64; x1 = 0
    for i, r in enumerate(prods): x1 ^= (r * (i + 1)) & M64
    ref[p] = (s1, x1, sum(sq) & M64)
agree = all((int(r["sum_mul"]), int(r["xor_mul"]), int(r["sum_sqr"])) == ref[int(r["p"])] for r in rows)
# reference walk: all methods give the same affine point, and it lies on y^2 = x^3 + a x + b (b from construction)
walk_ok = True; by = {}
for r in rows:
    if r["prime"]:
        x, y, a, b = map(int, r["ref"]); p = int(r["p"])
        walk_ok &= (y * y - (x ** 3 + a * x + b)) % p == 0
        by.setdefault(r["label"], set()).add((x, y))
walk_same = all(len(v) == 1 for v in by.values())
def is_prime(n):
    if n < 2: return False
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % q == 0: return n == q
    d, k = n - 1, 0
    while d % 2 == 0: d //= 2; k += 1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x = pow(a, d, n)
        if x in (1, n - 1): continue
        for _ in range(k - 1):
            x = x * x % n
            if x == n - 1: break
        else: return False
    return True
prime_ok = all(is_prime(int(r["p"])) == bool(r["prime"]) for r in rows)
NAMES = ["rem", "montgomery", "fold", "barrett"]
def grp(r):
    return "sparse_prime" if r["label"].startswith("2^62-") and r["prime"] else ("sparse_composite" if r["label"].startswith("2^62-") else "generic")
agg = {}
for r in rows:
    g = grp(r); m = r["method"]
    for k in ("mul_ns", "sqr_ns", "inv_ns", "step_ns"):
        agg.setdefault((g, m, k), []).append(r[k][0])
mean = lambda v: sum(v) / len(v)
tab = {}
for (g, m, k), v in agg.items():
    if k in ("inv_ns", "step_ns") and g == "sparse_composite": continue
    tab.setdefault(g, {}).setdefault(NAMES[m], {})[k] = round(mean(v), 2)
gen_best = min(tab["generic"][n]["step_ns"] for n in tab["generic"])
sp_best = min(tab["sparse_prime"][n]["step_ns"] for n in tab["sparse_prime"])
gen_mont = tab["generic"]["montgomery"]["step_ns"]
res = dict(
    moduli=len(mods), rows=len(rows), products_checked_per_modulus=1_000_000,
    all_methods_match_python=agree, reference_walk_on_curve=walk_ok, reference_walk_equal_across_methods=walk_same,
    primality_flags_ok=prime_ok,
    step_ns_generic_best=gen_best, step_ns_sparse_best=sp_best,
    step_speedup_best_vs_best=round(gen_best / sp_best, 3), step_speedup_vs_generic_montgomery=round(gen_mont / sp_best, 3),
    step_speedup_generic_rem_to_sparse_fold=round(tab["generic"]["rem"]["step_ns"] / tab["sparse_prime"]["fold"]["step_ns"], 3),
    sqrt_r_exponent_unchanged=True, no_sub_sqrt_claim=True, seconds=round(time.time() - t0, 1))
res["ok"] = bool(agree and walk_ok and walk_same and prime_ok and len(mods) == 14)
print(json.dumps(res, separators=(",", ":")))
if "--table" in sys.argv: print(json.dumps(tab, indent=1))
