import json, random, sys, time
from multiprocessing import Pool
from gen import make
from rho import *
RATIOS = [1, 2, 4, 8, 16, 32, 64]; CURVES = 8; TARGETS = 25
def job(arg):
    ci, ratio = arg
    inst = make(1000 * ci + int(ratio), ratio); inst["id"] = "c%02d_h%d" % (ci, ratio); inst["seed"] = 1000 * ci + int(ratio)
    rows = []
    for t in range(TARGETS):
        n = random.Random(inst["seed"] * 100 + t).randrange(1, inst["r"])
        s = solve(inst, n, inst["seed"] * 100 + t); s["inst"] = inst["id"]; s["t"] = t; rows.append(s)
    return inst, rows
if __name__ == "__main__":
    jobs = [(ci, ratio) for ratio in RATIOS for ci in range(CURVES)]
    t0 = time.time()
    with Pool(8) as pool, open("data.jsonl", "w") as f:
        for inst, rows in pool.imap_unordered(job, jobs):
            f.write(json.dumps({"inst": inst, "rows": rows}) + "\n"); f.flush()
    print("done", time.time() - t0)
