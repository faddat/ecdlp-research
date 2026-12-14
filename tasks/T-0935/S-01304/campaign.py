import json, subprocess, math
from concurrent.futures import ThreadPoolExecutor
C = json.load(open('curves.json'))
cells = [(8,1,24,0.05),(8,4,28,0.2),(8,16,32,0.8),(16,1,28,1.2),(16,4,32,0.03),(16,16,24,0.4),
         (32,1,32,0.1),(32,4,24,0.6),(32,16,28,0.3),(64,1,24,1.0),(64,4,28,0.15),(64,16,36,0.5)]
def run(job):
    ci, kind = job
    s, T, bits, bt = cells[ci]; c = C[str(bits)]; r = c['r']; sr = math.sqrt(r)
    d = max(1, round(math.log2(bt * sr / T)))
    seed = (935001 if kind == 'test' else 935501) + ci
    n = 400 if kind == 'test' else 200
    out = subprocess.run(['./rho', str(c['p']), '0', str(c['b']), str(r), str(c['P'][0]), str(c['P'][1]),
                          str(s), str(T), str(d), str(n), str(seed), '200'], capture_output=True, text=True).stdout.split('\n')
    rows = [list(map(int, l.split())) for l in out if l]
    return ci, kind, d, rows
jobs = [(i, k) for i in range(len(cells)) for k in ('test', 'fit')]
jobs.sort(key=lambda j: -cells[j[0]][2])
res = {}
with ThreadPoolExecutor(8) as ex:
    for ci, kind, d, rows in ex.map(run, jobs):
        res[(ci, kind)] = (d, rows)
        print(ci, kind, d, len(rows), sum(x[3] for x in rows), flush=True)
data = {"curves": C, "cells": []}
for i, (s, T, bits, bt) in enumerate(cells):
    d = res[(i, 'test')][0]; r = C[str(bits)]['r']
    data["cells"].append({"s": s, "T": T, "bits": bits, "d": d, "beta": T * 2 ** d / math.sqrt(r),
                          "theta": 2.0 ** -d, "test": res[(i, 'test')][1], "fit": res[(i, 'fit')][1],
                          "seed_test": 935001 + i, "seed_fit": 935501 + i})
json.dump(data, open('data.json', 'w'))
