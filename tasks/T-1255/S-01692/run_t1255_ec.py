#!/usr/bin/env python3
"""Driver to run 6 curves (24/28/32b x p mod 9 in {1,7}) x 60 seeds x 4 policies = 1,440 blind C solves."""
import concurrent.futures, json, math, random, subprocess, time

curves = json.load(open("t1255_curves.json"))["large"]

def ec_add(P, Q, p):
    if P is None: return Q
    if Q is None: return P
    x1, y1 = P; x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0: return None
        m = (3 * x1 * x1) * pow(2 * y1 % p, -1, p) % p
    else:
        m = (y2 - y1) * pow((x2 - x1) % p, -1, p) % p
    x3 = (m * m - x1 - x2) % p
    return (x3, (m * (x1 - x3) - y1) % p)

def ec_mul(k, P, p):
    R = None; Q = P
    while k:
        if k & 1: R = ec_add(R, Q, p)
        Q = ec_add(Q, Q, p); k >>= 1
    return R

POLICIES = [
    (0, "baseline_g6"),
    (1, "char_jump_6"),
    (2, "char_hybrid_128"),
    (3, "char_dp_bias"),
]

def run_job(args):
    c, idx, Q, dpb, pol_id, pol_name, seed = args
    cmd = [
        "./char_rho", str(c["p"]), str(c["b"]), str(c["r"]),
        str(c["P"][0]), str(c["P"][1]), str(Q[0]), str(Q[1]),
        str(c["beta"]), str(c["lam"]), str(pol_id), str(dpb), str(seed)
    ]
    out = subprocess.check_output(cmd, text=True).strip()
    d = json.loads(out)
    assert d["verified"] == 1
    return (c["bits"], c["p_mod9"], idx, pol_name, d)

def main():
    t0 = time.time()
    n_seeds = 60
    records = {}
    jobs = []
    for c in curves:
        key = f"{c['bits']}b_m{c['p_mod9']}"
        dpb = max(4, round(math.log2(math.sqrt(c["r"] / 6.0))) - 7)
        rng = random.Random(20261218 + c["bits"] * 100 + c["p_mod9"])
        insts = []
        for idx in range(n_seeds):
            sec = rng.randrange(1, c["r"])
            Q = ec_mul(sec, tuple(c["P"]), c["p"])
            insts.append({"idx": idx, "Q": list(Q), "dpb": dpb, "runs": {}})
            for pol_id, pol_name in POLICIES:
                jobs.append((c, idx, Q, dpb, pol_id, pol_name, 700000 + c["bits"] * 10000 + c["p_mod9"] * 1000 + idx))
        records[key] = {"curve": c, "dpb": dpb, "instances": insts}

    with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:
        for bits, m9, idx, pol_name, d in ex.map(run_job, jobs):
            key = f"{bits}b_m{m9}"
            records[key]["instances"][idx]["runs"][pol_name] = d

    with open("t1255_ec_results.json", "w") as f:
        json.dump(records, f, separators=(",", ":"))
    print(f"Completed {len(jobs)} blind C solves in {time.time() - t0:.2f}s")

if __name__ == "__main__":
    main()
