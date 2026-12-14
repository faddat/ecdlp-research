"""Verifier: (1) recomputes the census of all prime-order j=0 curves y^2=x^3+b (six sextic twists per prime
p = 1 mod 3, p < 2^20) and checks the counts; (2) enumerates all points of every prime-order twist with p < 700
and checks that the number of x^3-classes and of G6-orbits is exactly (r-1)/6."""
import json, os
import census, brute
def main():
    ps, rows = census.run(1 << 20, procs=min(4, os.cpu_count() or 1))
    summary = {"primes_1mod3": len(ps), "prime_order_curves": len(rows),
               "lam_found": sum(1 for r in rows if r["lam"] is not None),
               "six_distinct": sum(1 for r in rows if r["six_distinct"]),
               "r_mod6_eq1": sum(1 for r in rows if r["r_mod_6"] == 1),
               "anomalous_r_eq_p": sum(1 for r in rows if r["r"] == r["p"]),
               "exceptions": [(r["p"], r["r"]) for r in rows if not r["six_distinct"] or r["r_mod_6"] != 1]}
    n, ncl, bad = brute.check(700)
    expected = {"primes_1mod3": 40985, "prime_order_curves": 19602, "lam_found": 19602, "six_distinct": 19601,
                "r_mod6_eq1": 19601, "exceptions": [(7, 3)]}
    ok = all(summary[k] == v for k, v in expected.items()) and not bad and n > 0
    print(json.dumps({"ok": ok, "census": summary, "brute_curves": n, "brute_classes": ncl, "brute_violations": len(bad)}))
if __name__ == "__main__":
    main()
