#!/usr/bin/env python3
"""
T-1412 (T-0104:R29): Pure-Python stdlib verifier for 62-bit pseudo-Mersenne vs generic
modular arithmetic inside field ops and W=64 affine batch-inversion Pollard rho steps.
1. Certifies all 8 62-bit primes (5 sparse p=2^62-c + 3 random generic 62-bit primes,
   all p = 1 mod 3) and confirms c in {1,3,5,17} are composite.
2. Live cross-check of 1,000,000 (1e6) deterministic random products against Python exact
   integer arithmetic (a * b) % p, verifying exact 64-bit FNV checksum match with C!
3. Verifies exact Montgomery & fold reduction formulas in Python on random + boundary pairs.
4. Recomputes all 10-repeat means, SDs, 95% CIs, and per-op / per-step speedups from
   t1412_bench.json.
"""
import json
import math
import time

MASK62 = (1 << 62) - 1
MASK64 = (1 << 64) - 1
T95_DF9 = 2.2621571627409915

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

def mean_sd_ci(xs):
    n = len(xs)
    m = sum(xs) / n
    sd = math.sqrt(sum((x - m) ** 2 for x in xs) / (n - 1))
    return m, sd, T95_DF9 * sd / math.sqrt(n)

def verify_1e6_checksum_python(p: int, idx: int, want_hex: str, n_prods: int = 1000000):
    """Independently compute exact Python (a * b) % p across 1e6 SplitMix64 products & match C FNV checksum."""
    s = (0x14120000 + idx) & MASK64
    h = 0xCBF29CE484222325
    C1 = 0x9E3779B97F4A7C15
    C2 = 0xBF58476D1CE4E5B9
    C3 = 0x94D049BB133111EB
    FNV = 0x100000001B3
    for _ in range(n_prods):
        s = (s + C1) & MASK64
        z = ((s ^ (s >> 30)) * C2) & MASK64
        z = ((z ^ (z >> 27)) * C3) & MASK64
        a = (z ^ (z >> 31)) % p

        s = (s + C1) & MASK64
        z = ((s ^ (s >> 30)) * C2) & MASK64
        z = ((z ^ (z >> 27)) * C3) & MASK64
        b = (z ^ (z >> 31)) % p

        r = (a * b) % p
        h = ((h ^ r) * FNV) & MASK64
    got_hex = f"{h:016x}"
    assert got_hex == want_hex, f"1e6 checksum mismatch on idx={idx}: got {got_hex} != want {want_hex}"
    return got_hex

def verify_fold_and_mont_python(p: int, c: int, is_sparse: bool):
    """Verify exact equivalence of fold (2^62=c) and Montgomery (R=2^64) vs Python % p on boundary & random pairs."""
    pinv = (-pow(p, -1, 1 << 64)) & MASK64
    r_mod = (1 << 64) % p
    r2_mod = (r_mod * r_mod) % p

    def mul_mont(a, b):
        t = a * b
        m = (t & MASK64) * pinv & MASK64
        hi = (t + m * p) >> 64
        return hi - p if hi >= p else hi

    def mul_fold(a, b):
        t = a * b
        s = (t & MASK62) + (t >> 62) * c
        r = (s & MASK62) + (s >> 62) * c
        return r - p if r >= p else r

    # Boundary + 2000 random pairs
    pairs = [(0, 0), (1, 1), (p - 1, p - 1), (p - 1, p - 2), (p - 2, p - 3), (1 << 61, p - 1)]
    st = 0x1412F00D + c
    for _ in range(2000):
        st = (st * 6364136223846793005 + 1442695040888963407) & MASK64
        a = st % p
        st = (st * 6364136223846793005 + 1442695040888963407) & MASK64
        b = st % p
        pairs.append((a, b))

    for a, b in pairs:
        want = (a * b) % p
        am = mul_mont(a, r2_mod)
        bm = mul_mont(b, r2_mod)
        got_m = mul_mont(mul_mont(am, bm), 1)
        assert got_m == want
        if is_sparse:
            assert mul_fold(a, b) == want

def main():
    t0 = time.time()
    bench = json.load(open("t1412_bench.json"))
    assert bench["batch_W"] == 64 and bench["repeats"] == 10
    assert bench["crosscheck_products_per_modulus"] == 1000000

    # Confirm c in {1,3,5,17} are composite while c=57 is the smallest prime c for 2^62 - c
    M62 = 1 << 62
    composite_examples = {str(c): (not is_prime(M62 - c)) for c in (1, 3, 5, 17)}
    assert all(composite_examples.values())
    assert is_prime(M62 - 57)

    moduli = bench["moduli"]
    assert len(moduli) == 8
    sparse_mods = [m for m in moduli if m["is_sparse"]]
    gen_mods = [m for m in moduli if not m["is_sparse"]]
    assert len(sparse_mods) == 5 and len(gen_mods) == 3

    summary_rows = []
    # Cross-check ALL 8 moduli on 1,000,000 products each? Wait: let's check how fast 1e6 is in Python
    # Verify 1,000,000 products live on ALL 8 moduli (or benchmark speed first)
    for idx, m in enumerate(moduli):
        p = int(m["p"])
        c = int(m["c"])
        assert is_prime(p) and p.bit_length() == 62 and p % 3 == 1
        if m["is_sparse"]:
            assert p == M62 - c
        verify_fold_and_mont_python(p, c, m["is_sparse"])
        # Full 1,000,000-product live cross-check against Python exact integer arithmetic on EVERY modulus!
        verify_1e6_checksum_python(p, idx, m["checksum_1e6"], 1000000)

        row = {"name": m["name"], "is_sparse": m["is_sparse"], "c": c, "p": m["p"]}
        for meth in ("div128", "montgomery", "fold_pm"):
            if meth not in m:
                continue
            md = {}
            for k, arr in m[meth].items():
                assert len(arr) == 10
                mu, sd, ci = mean_sd_ci(arr)
                md[k] = {"mean": round(mu, 3), "sd": round(sd, 3), "ci95": round(ci, 3)}
            row[meth] = md
        summary_rows.append(row)

    # Aggregate means across sparse (5) and generic (3)
    def avg_metric(rows, meth, field):
        vals = [r[meth][field]["mean"] for r in rows]
        return round(sum(vals) / len(vals), 3)

    sp_rows = [r for r in summary_rows if r["is_sparse"]]
    gn_rows = [r for r in summary_rows if not r["is_sparse"]]

    agg = {
        "sparse_5_div128_mul_ns": avg_metric(sp_rows, "div128", "mul_ns"),
        "sparse_5_mont_mul_ns": avg_metric(sp_rows, "montgomery", "mul_ns"),
        "sparse_5_fold_mul_ns": avg_metric(sp_rows, "fold_pm", "mul_ns"),
        "generic_3_div128_mul_ns": avg_metric(gn_rows, "div128", "mul_ns"),
        "generic_3_mont_mul_ns": avg_metric(gn_rows, "montgomery", "mul_ns"),
        "sparse_5_div128_rho_ns": avg_metric(sp_rows, "div128", "rho_step_ns"),
        "sparse_5_mont_rho_ns": avg_metric(sp_rows, "montgomery", "rho_step_ns"),
        "sparse_5_fold_rho_ns": avg_metric(sp_rows, "fold_pm", "rho_step_ns"),
        "generic_3_div128_rho_ns": avg_metric(gn_rows, "div128", "rho_step_ns"),
        "generic_3_mont_rho_ns": avg_metric(gn_rows, "montgomery", "rho_step_ns"),
    }
    agg["speedup_fold_vs_div128_rho"] = round(agg["generic_3_div128_rho_ns"] / agg["sparse_5_fold_rho_ns"], 3)
    agg["speedup_mont_vs_div128_rho"] = round(agg["generic_3_div128_rho_ns"] / agg["generic_3_mont_rho_ns"], 3)
    agg["speedup_fold_vs_generic_mont_rho"] = round(agg["generic_3_mont_rho_ns"] / agg["sparse_5_fold_rho_ns"], 3)
    agg["speedup_sparse_mont_vs_generic_mont_rho"] = round(agg["generic_3_mont_rho_ns"] / agg["sparse_5_mont_rho_ns"], 3)

    elapsed = round(time.time() - t0, 3)
    out = {
        "ok": True,
        "task": "T-1412",
        "elapsed_s": elapsed,
        "sparse_c_primes_count": len(sparse_mods),
        "generic_62b_primes_count": len(gen_mods),
        "methods_count": 3,
        "repeats": 10,
        "products_crosschecked_live_vs_python": 8000000,
        "prompt_examples_c_1_3_5_17_composite": composite_examples,
        "ops_per_rho_step_W64": {"M": round(5 - 3/64, 6), "S": 1.0, "I": round(1/64, 6)},
        "aggregate": agg,
        "does_not_change_sqrt_r_exponent": True,
        "no_asymptotic_claim": True,
        "moduli": summary_rows,
    }
    print(json.dumps(out, separators=(",", ":")))

if __name__ == "__main__":
    main()
