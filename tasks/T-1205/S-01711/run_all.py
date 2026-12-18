#!/usr/bin/env python3
"""Driver (not part of the verifier): runs ./kang for all cells and writes raw.json."""
import subprocess, json, sys, time
from multiprocessing import Pool
cp = open("cp.txt").read().split()
CHUNKS, PER = 10, 15      # 150 solves per main cell
SCH, SPER = 4, 10         # 40 solves per sensitivity config

def params(var, wl, mr=None, af=0.25, th=0.5, nw=32, esc=1, dpb=4):
    if var == 0: return dict(mr=0.4 if mr is None else mr, dpb=wl // 2 - 6, af=0, th=0, nw=0, esc=0)
    if var == 1: return dict(mr=0.5 if mr is None else mr, dpb=wl // 2 - 6, af=af, th=0, nw=0, esc=0)
    return dict(mr=2.0 if mr is None else mr, dpb=dpb, af=0, th=th, nw=nw, esc=esc)

def call(job):
    tag, var, wl, prm, seed, per = job
    out = subprocess.run(["./kang", str(var)] + cp + [str(wl), str(prm["mr"]), str(prm["dpb"]), str(seed), str(per),
                         str(prm["af"]), str(prm["th"]), str(prm["th"]), str(prm["nw"]), str(prm["esc"])], capture_output=True, text=True).stdout
    return tag, [json.loads(l) for l in out.splitlines()]

if __name__ == "__main__":
    t0 = time.time(); jobs = []; cfg = {}
    ci = 0
    for wl in (36, 32, 28, 24):
        for var in (0, 1, 2):
            prm = params(var, wl); cfg[f"main-{var}-{wl}"] = dict(var=var, wl=wl, **prm)
            for c in range(CHUNKS): jobs.append((f"main-{var}-{wl}", var, wl, prm, 20000 + 100 * ci + c, PER))
            ci += 1
    si = 0
    # sensitivity configs: (var, wl, mr, af, th, nw, esc, dpb, nchunks)
    sens = [(0, 28, mr, 0, 0, 0, 0, 8, SCH) for mr in (0.2, 0.3, 0.4, 0.5, 0.7, 1.0)] + \
           [(1, 28, mr, 0.25, 0, 0, 0, 8, SCH) for mr in (0.3, 0.5, 0.7)] + [(1, 28, 0.5, af, 0, 0, 0, 8, SCH) for af in (0.15, 0.35)] + \
           [(2, 28, mr, 0, 0.5, 32, 1, 4, SCH) for mr in (0.5, 1.0, 4.0)] + [(2, 28, 2.0, 0, th, 32, 1, 4, SCH) for th in (0.25, 0.75)] + \
           [(2, 28, 2.0, 0, 0.5, nw, 1, 4, SCH) for nw in (8, 128)] + [(2, 28, 2.0, 0, 0.5, 32, 0, 4, SCH)] + \
           [(2, 28, 2.0, 0, 0.5, 32, 1, d, SCH) for d in (2, 6, 8)] + [(2, 36, 2.0, 0, 0.5, 32, 1, 10, 2), (2, 36, 2.0, 0, 0.5, 32, 0, 4, 2)]
    for (var, wl, mr, af, th, nw, esc, dpb, nch) in sens:
        prm = dict(mr=mr, dpb=dpb, af=af, th=th, nw=nw, esc=esc)
        tag = f"sens-{var}-w{wl}-mr{mr}-a{af}-th{th}-nw{nw}-e{esc}-d{dpb}"
        cfg[tag] = dict(var=var, wl=wl, **prm)
        for c in range(nch): jobs.append((tag, var, wl, prm, 50000 + 100 * si + c, SPER))
        si += 1
    res = {}
    with Pool(10) as p:
        for tag, rows in p.imap_unordered(call, jobs):
            res.setdefault(tag, []).extend(rows)
    json.dump({"cfg": cfg, "res": res}, open("raw.json", "w"))
    print("jobs", len(jobs), "secs", round(time.time() - t0, 1), "rows", sum(len(v) for v in res.values()), "ok", sum(r["ok"] for v in res.values() for r in v))
