"""T-0721: DP-density law of the DP-rho work constant.

For each (size, T, d) cell run `trials` independent single-process solves with T lockstep
r-adding walks, and record W/sqrt(r) with W the total group operations until a verified solve.
"""
import json, math, random, statistics, sys, time
from multiprocessing import Pool
import rho

SIZES = {"40": "I-003", "48": "I-004", "56": "I-005"}

class Stop:
    flag = False
    def is_set(self): return self.flag
    def set(self): self.flag = True

def trial(args):
    iid, T, d, trial_id, timeout = args
    inst = json.load(open("instances.json"))[iid]
    p = int(inst["p"]); a = int(inst["a"]); b = int(inst["b"]); r = int(inst["r"])
    P = (int(inst["P"]["x"]), int(inst["P"]["y"])); Q = (int(inst["Q"]["x"]), int(inst["Q"]["y"]))
    cfg = rho.Cfg(); cfg.p = p; cfg.a = a; cfg.b = b; cfg.P = P; cfg.Q = Q; cfg.r = r
    cfg.ntab = 32; cfg.smax = max(2, r // 4); cfg.dp_mask = (1 << d) - 1
    Tt = rho.build_table(cfg, 555000 + 13 * trial_id + 7 * T + d)
    st = {}; stop = Stop()
    t0 = time.time()
    rho.run_worker(0, cfg, Tt, T, {}, stop, st, 900000 + 7919 * trial_id, time.time() + timeout)
    s = st.get(0)
    if not s or s[2] is None:
        return {"ok": False, "T": T, "d": d, "trial": trial_id, "steps": s[0] if s else 0}
    root = math.isqrt(r)
    return {"ok": rho.mul(P, s[2], p, a) == Q, "T": T, "d": d, "trial": trial_id,
            "steps": s[0], "c": s[0] / root, "seconds": round(time.time() - t0, 2)}

def run_cell(iid, T, d, trials, pool, timeout=1800):
    jobs = [(iid, T, d, k, timeout) for k in range(trials)]
    out = pool.map(trial, jobs)
    ok = [o for o in out if o.get("ok")]
    cs = [o["c"] for o in ok]
    root = math.isqrt(int(json.load(open("instances.json"))[iid]["r"]))
    rec = {"instance": iid, "T": T, "d": d, "trials": trials, "ok": len(ok),
           "c_median": round(statistics.median(cs), 4) if cs else None,
           "c_mean": round(statistics.fmean(cs), 4) if cs else None,
           "c_p10": round(sorted(cs)[max(0, int(0.1 * (len(cs) - 1)))], 4) if cs else None,
           "c_p90": round(sorted(cs)[max(0, int(0.9 * (len(cs) - 1)))], 4) if cs else None,
           "steps_median": int(statistics.median([o["steps"] for o in ok])) if ok else None,
           "dp_overhead_T_over_theta": round(T * (2 ** d) / root, 4),
           "all": [round(x, 4) for x in cs]}
    return rec

def base_d(bits, T):
    import math as m
    return max(2, bits // 2 - int(m.log2(T)) - 3)

if __name__ == "__main__":
    sizes = sys.argv[1].split(",") if len(sys.argv) > 1 else ["40"]
    trials = int(sys.argv[2]) if len(sys.argv) > 2 else 20
    procs = int(sys.argv[3]) if len(sys.argv) > 3 else 3
    outpath = sys.argv[4] if len(sys.argv) > 4 else "t0721_results.json"
    Ts = [int(x) for x in sys.argv[5].split(",")] if len(sys.argv) > 5 else [16, 64]
    results = []
    with Pool(procs) as pool:
        for size in sizes:
            iid = SIZES[size]
            bits = int(size)
            for T in Ts:
                bd = base_d(bits, T)
                for off in (0, 1, 2, 6):
                    d = bd + off
                    rec = run_cell(iid, T, d, trials, pool)
                    rec["bits"] = bits; rec["base_d"] = bd; rec["offset"] = off
                    results.append(rec)
                    print(json.dumps({k: rec[k] for k in ("bits","T","d","ok","c_median","c_mean","c_p10","c_p90","dp_overhead_T_over_theta")}), flush=True)
                    json.dump(results, open(outpath, "w"), indent=1)
    print("wrote", outpath)
