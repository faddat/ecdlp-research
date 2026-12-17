import json, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
cs = json.load(open("curves.json")); NS = int(sys.argv[1]); CH = 10; VS = [int(x) for x in sys.argv[2].split(',')]; DBO = int(sys.argv[4]) if len(sys.argv) > 4 else 0; KS = [int(x) for x in sys.argv[5].split(',')] if len(sys.argv) > 5 else [24, 28, 32, 36]
jobs = []
for ci, c in enumerate(cs):
    if c['bits'] not in KS: continue
    for v in VS:
        for ch in range(NS // CH):
            jobs.append((ci, v, ch))
jobs.sort(key=lambda j: -cs[j[0]]['bits'] - (j[1] in (0, 2, 6, 7)) * 100)
def run(j):
    ci, v, ch = j; c = cs[ci]
    o = subprocess.run(['./cyc3', str(c['p']), str(c['r']), str(c['beta']), str(c['lam']), str(c['P'][0]), str(c['P'][1]), str(c['b']), str(v), str(CH), str(950000 + ci * 10000 + v * 1000 + ch + (-DBO) * 100000), '64', str(DBO)], capture_output=True, text=True).stdout
    rows = [json.loads(l) for l in o.splitlines()]
    for r_ in rows: r_['curve'] = ci
    return rows
out = []
with ThreadPoolExecutor(8) as ex:
    for rows in ex.map(run, jobs): out += rows
json.dump(dict(curves=cs, rows=out), open(sys.argv[3], "w"), separators=(",", ":"))
print("done", len(out))
