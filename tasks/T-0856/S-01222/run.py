import random, math, json, sys, time
from multiprocessing import Pool
from g6cycle import make_curve, cube_root_unity, capacity
LS = (16, 32, 64, 128, 256, 1024)
def build(bits_list, seed=424242):
    curves = []
    for bits in bits_list:
        rng = random.Random(seed + bits)
        p, b, n, P = make_curve(bits, rng)
        beta = cube_root_unity(p, rng)
        curves.append({"bits": bits, "p": p, "b": b, "r": n, "P": list(P), "beta": beta})
    return curves
def tasks(curves, nstarts, chunk):
    out = []
    for ci, c in enumerate(curves):
        for L in LS:
            for la in (True, False):
                for k in range(nstarts // chunk):
                    out.append(((ci, L, la, k), (c["p"], c["r"], c["b"], tuple(c["P"]), c["beta"], L, la, 9000 + 97 * ci + 13 * L + 5 * la + 1000003 * k, chunk, int(2.5 * math.sqrt(c["r"])))))
    return out
def work(t):
    key, args = t
    return key, capacity(args)
if __name__ == "__main__":
    bits_list = (36, 40); nstarts = 200; chunk = 20
    t0 = time.time()
    curves = build(bits_list)
    ts = tasks(curves, nstarts, chunk)
    cells = {}
    with Pool(10) as pool:
        for key, res in pool.imap_unordered(work, ts):
            cells.setdefault(key[:3], []).extend(res)
    out = {"curves": curves, "nstarts": nstarts, "cells": [{"curve": k[0], "L": k[1], "lookahead": k[2], "caps": sorted(v)} for k, v in sorted(cells.items())], "seconds": round(time.time() - t0, 1)}
    json.dump(out, open("results.json", "w"), separators=(",", ":"))
    print(json.dumps({"ok": True, "cells": len(out["cells"]), "seconds": out["seconds"]}))
