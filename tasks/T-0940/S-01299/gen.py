import subprocess, json
from rule import *
P = [p for p in range(7, 1 << 16) if p % 3 == 1 and isp(p)]
inp = "\n".join(f"{p} {primitive_root(p)}" for p in P)
out = subprocess.run(["./brute"], input=inp, capture_output=True, text=True).stdout.split("\n")
data = {}
for l, line in zip([l for l in out if l], inp.split("\n")):
    p, *trs = map(int, l.split()); data[p] = [int(line.split()[1]), trs]
json.dump(data, open("brute_traces.json", "w"), separators=(",", ":"))
