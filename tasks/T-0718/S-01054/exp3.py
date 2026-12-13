"""T-0718: independent trials, d=11 (low DP overhead), 5 trials per cell."""
import json, math, time, statistics
from multiprocessing import Manager, Process
import rho

def one(iid, nproc, same_table, dp_bits, trails, trial, timeout=600):
    d = json.load(open("instances.json"))[iid]
    p = int(d["p"]); a = int(d["a"]); b = int(d["b"]); r = int(d["r"])
    P = (int(d["P"]["x"]), int(d["P"]["y"])); Q = (int(d["Q"]["x"]), int(d["Q"]["y"]))
    cfg = rho.Cfg(); cfg.p = p; cfg.a = a; cfg.b = b; cfg.P = P; cfg.Q = Q; cfg.r = r
    cfg.ntab = 32; cfg.smax = max(2, r // 4); cfg.dp_mask = (1 << dp_bits) - 1
    mgr = Manager(); dps = mgr.dict(); stop = mgr.Event(); stats = mgr.dict()
    t0 = time.time(); deadline = t0 + timeout
    table_seed = 424242 if same_table else 424242 + 7919 * (trial + 1) + 13 * nproc
    picks = []
    procs = []
    for w in range(nproc):
        T = rho.build_table(cfg, table_seed)
        ws = 100003 + 9973 * trial + 31 * w
        picks.append(ws)
        pr = Process(target=rho.run_worker, args=(w, cfg, T, trails, dps, stop, stats, ws, deadline))
        pr.start(); procs.append(pr)
    while time.time() < deadline:
        time.sleep(0.05)
        if stop.is_set(): break
    stop.set()
    for pr in procs:
        pr.join(2)
        if pr.is_alive(): pr.terminate()
    tot = 0; parts = []; res = None
    for w in range(nproc):
        st = stats.get(w)
        if st:
            tot += st[0]; parts.append(st[0])
            if st[2] is not None and res is None: res = st[2]
    ok = res is not None and rho.mul(P, res, p, a) == Q
    return {"n": nproc, "regime": "shared" if same_table else "indep", "trial": trial,
            "steps": tot, "worker_steps": parts, "seconds": round(time.time() - t0, 2),
            "verified": ok}

def main():
    r = int(json.load(open("instances.json"))["I-003"]["r"])
    root = math.isqrt(r)
    out = []
    for same in (False, True):
        for n in (1, 2, 4):
            vals = []
            for t in range(5):
                rec = one("I-003", n, same, 11, 64, t)
                vals.append(rec)
                rec["c"] = round(rec["steps"] / root, 3)
                rec["c_worker_max"] = round(max(rec["worker_steps"]) / root, 3) if rec["worker_steps"] else None
                out.append(rec)
                print(json.dumps(rec), flush=True)
            cs = [v["c"] for v in vals if v["verified"]]
            cw = [v["c_worker_max"] for v in vals if v["verified"]]
            sc = [v["seconds"] for v in vals if v["verified"]]
            print("CELL " + json.dumps({"regime": "shared" if same else "indep", "N": n,
                                        "c_median": round(statistics.median(cs), 3) if cs else None,
                                        "c_all": cs, "c_worker_max_median": round(statistics.median(cw), 3) if cw else None,
                                        "sec_median": round(statistics.median(sc), 2) if sc else None,
                                        "verified": sum(1 for v in vals if v["verified"])}), flush=True)
    json.dump(out, open("exp3_results.json", "w"), indent=1)

if __name__ == "__main__":
    main()
