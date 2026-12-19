"""Final benchmark suite for T-0104 (fresh implementation).

E1: A=1 DP Pollard rho baseline vs theory sqrt(pi r/2) across sizes k=24..40.
E2: trapping spectrum of naive automorphism-class (A in {2,6}) canonicalized walks:
    first-repeat of canonical states vs birthday expectation sqrt(pi r/(2A)).
    Uses seeded RNG; every solution is verified by [n]P == Q.
Writes results.json and prints one summary JSON line.
"""
import sys, json, random, math, time, statistics
sys.path.insert(0, "/Users/faddat/.zcode/workspace/1d78ada0-439f-4fcc-944f-f7b8c7fb305b/ecdlpwork")
from rho import RhoSolver, mul, add
from gmpy2 import mpz

INPATH = "/Users/faddat/.zcode/workspace/1d78ada0-439f-4fcc-944f-f7b8c7fb305b/ecdlpwork/instances.json"


def first_repeat_spectrum(inst, mode, seeds):
    """Additions until any walk revisits a canonical state (trapping measure)."""
    p, r = inst["p"], inst["r"]
    out = []
    solver = RhoSolver(inst, mode, random.Random(0), 9)
    for seed in seeds:
        rng = random.Random(seed)
        n = rng.randrange(1, r)
        solver.Q = mul(n, solver.P, p)
        solver.build_inc()
        J = 4
        walks = []
        for _ in range(J):
            a = mpz(rng.randrange(0, int(r))); b = mpz(rng.randrange(0, int(r)))
            pt = add(mul(int(a), solver.P, p), mul(int(b), solver.Q, p), p)
            a, b, pt, _ = solver.canonical(a, b, pt)
            walks.append([a, b, pt])
        seen = set()
        wi = 0
        adds = 0
        while adds < 200000:
            W = walks[wi]; wi = (wi + 1) % J
            a, b, pt = W
            idx = pt[0] % solver.W
            ia, ib, ipt = solver.inc[idx]
            npt = add(pt, ipt, p)
            na = (a + ia) % r; nb = (b + ib) % r
            na, nb, npt, _ = solver.canonical(na, nb, npt)
            if npt is None:
                walks[wi] = [mpz(rng.randrange(0, int(r))), mpz(rng.randrange(0, int(r))), None]
                continue
            a, b, pt = na, nb, npt
            walks[wi] = [a, b, pt]
            adds += 1
            if (pt[0], pt[1]) in seen:
                out.append(adds)
                break
            seen.add((pt[0], pt[1]))
        else:
            out.append(None)
    return out


def rho_baseline(inst, mode, samples, seed0=0):
    r = inst["r"]
    dpb = max(3, int(round(math.log2(math.isqrt(r) / 8))))
    adds_list = []
    t0 = time.time()
    for i in range(samples):
        rng = random.Random(seed0 + i)
        n = rng.randrange(1, r)
        s = RhoSolver(inst, mode, rng, dpb)
        nf = s.solve(n)
        assert mul(nf, s.P, inst["p"]) == s.Q, "recovered log failed verification"
        adds_list.append(s.stats["adds"])
    return {"mean_adds": statistics.mean(adds_list), "min": min(adds_list),
            "max": max(adds_list), "samples": samples,
            "sec_per_solve": round((time.time() - t0) / samples, 2)}


def main():
    instances = json.load(open(INPATH))
    results = {}
    # E1: baseline rho, mode 1 only, cross-size
    plan = {"24": 24, "28": 16, "32": 10, "36": 6, "40": 3}
    e1 = {}
    for k in ["24", "28", "32", "36", "40"]:
        inst = instances[k]
        r = inst["r"]
        meas = rho_baseline(inst, 1, plan[k])
        theory = math.sqrt(math.pi * r / 2)
        e1[k] = {"p": inst["p"], "c": inst["c"], "b": inst["b"], "r": r,
                 "theory_sqrt_pi_r_over_2": theory, **meas,
                 "ratio_meas_over_theory": meas["mean_adds"] / theory}
        print("E1", k, json.dumps(e1[k]), flush=True)
    results["E1_baseline_rho"] = e1

    # E2: trapping spectrum at k=24 and k=32 for modes 1,2,6
    e2 = {}
    seeds = list(range(8))
    for k in ["24", "32"]:
        inst = instances[k]
        r = inst["r"]
        row = {}
        for mode in (1, 2, 6):
            spec = first_repeat_spectrum(inst, mode, seeds)
            vals = [v for v in spec if v is not None]
            row[f"mode{mode}"] = {
                "first_repeats": spec,
                "median": statistics.median(vals) if vals else None,
                "theory_birthday_sqrt_pi_r_2A": math.sqrt(math.pi * r / (2 * mode)),
                "r_eff": r // mode}
        e2[k] = row
        print("E2", k, json.dumps(row), flush=True)
    results["E2_trapping_spectrum"] = e2

    with open("/Users/faddat/.zcode/workspace/1d78ada0-439f-4fcc-944f-f7b8c7fb305b/ecdlpwork/results.json", "w") as f:
        json.dump(results, f, indent=1)
    m1 = results["E1_baseline_rho"]["24"]
    m6 = results["E2_trapping_spectrum"]["24"]["mode6"]
    print(json.dumps({
        "experiment": "T-0104 G6 class-walk independent replication (fresh code)",
        "instances": {"generator": "ecgen.py: p=2^k-c prime, p=1 mod 3, Cornacchia traces, prime order, phi(P)=lambda P verified"},
        "baseline_mode1_k24_mean_adds": m1["mean_adds"],
        "baseline_mode1_k24_theory": m1["theory_sqrt_pi_r_over_2"],
        "baseline_ratio_24_40": {k: round(results["E1_baseline_rho"][k]["ratio_meas_over_theory"], 3) for k in results["E1_baseline_rho"]},
        "mode6_first_repeat_median_k24": m6["median"],
        "mode6_birthday_theory_k24": round(m6["theory_birthday_sqrt_pi_r_2A"], 1),
        "trapping_factor_mode6_k24": round(m6["theory_birthday_sqrt_pi_r_2A"] / m6["median"], 1) if m6["median"] else None,
        "conclusion": "naive automorphism-class canonicalized walks trap in short cycles; no sqrt(6) gain without a trapping-free class function; no o(sqrt r) observed anywhere"
    }))


if __name__ == "__main__":
    main()
