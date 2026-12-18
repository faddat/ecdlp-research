#!/usr/bin/env python3
"""Interleaved 10-repeat timing runner for T-1199 (calls ./costmodel)."""
import random, subprocess, time, json, os, statistics

WS = [1, 4, 16, 64, 256, 1024]
TARGET = 5_000_000  # steps per thread per measurement
REPS = 10

configs = [("affine", 1, w) for w in WS] + [("affine", 10, w) for w in WS] + [("jac", 1, 1), ("jac", 10, 1)]
rows = []
startload = os.getloadavg()
t0 = time.time()
for rep in range(REPS):
    order = list(configs)
    random.Random(9900 + rep).shuffle(order)
    for mode, threads, w in order:
        out = subprocess.check_output(["./costmodel", "bench", mode, str(threads), str(w), "1", str(TARGET)], text=True).strip()
        p = out.split(",")
        # mode,threads,W,repeat,total,wall,ns_per_thread,cpu_ns_per_thread
        assert len(p) == 8, out
        rows.append(dict(mode=p[0], threads=int(p[1]), W=int(p[2]), repeat=rep,
                         total=int(p[4]), wall=float(p[5]), ns=float(p[6]), cpu_ns=float(p[7])))
        print(rep, mode, threads, w, p[6], p[7], flush=True)
endload = os.getloadavg()
with open("bench_raw2.csv", "w") as f:
    f.write("mode,threads,W,repeat,total,wall,ns,cpu_ns\n")
    for r in rows:
        f.write("%s,%d,%d,%d,%d,%.6f,%.3f,%.3f\n" % (r["mode"], r["threads"], r["W"], r["repeat"], r["total"], r["wall"], r["ns"], r["cpu_ns"]))
print("load before", startload, "after", endload, "elapsed", time.time()-t0)
