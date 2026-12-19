#!/usr/bin/env python3
"""reproduce_t1608_g07.py — deterministic stdlib reproduce/verify script.

Usage (sandbox): python3 reproduce_t1608_g07.py
Optionally:      python3 reproduce_t1608_g07.py <inst.txt> <results-or-b64> <analysis.json>

Pipeline: decode results.csv from results.csv.gz.b64 if the plain csv is
absent, re-run the full analysis (certify curves, verify planted targets,
re-check a deterministic sample of recovered scalars by [k]P == Q,
recompute every published aggregate), then print ONE JSON line whose
"ok" flag is derived from the checks (never hardcoded).
"""
import subprocess, sys, os, json, gzip, base64

here = os.path.dirname(os.path.abspath(__file__))
ana = os.path.join(here, "analyze_t1608_g07.py")

if len(sys.argv) >= 3:
    inst, res = sys.argv[1], sys.argv[2]
else:
    inst = os.path.join(here, "inst.txt")
    res = os.path.join(here, "results.csv")
    if not os.path.exists(res):
        b64 = os.path.join(here, "results.csv.gz.b64")
        with open(b64) as f:
            data = gzip.decompress(base64.b64decode(f.read()))
        with open(res, "wb") as f:
            f.write(data)
outj = os.path.join(here, "analysis_out.json")

r = subprocess.run([sys.executable, "-I", ana, inst, res, outj],
                   capture_output=True, text=True, timeout=110)
line = r.stdout.strip().splitlines()[-1]
d = json.loads(line)

a = json.load(open(outj))
ok = bool(d.get("ok")) and r.returncode == 0
ok = ok and a["rows"] == 6000
ok = ok and len(a["cells"]) == 30
ok = ok and all(a["cells"][k]["n"] == 200 for k in a["cells"] if int(k.split("|")[2]) >= 2)
ok = ok and a["recovered"] == 5428 and a["censored"] == 572

print(json.dumps(dict(ok=ok, rows=a["rows"], recovered=a["recovered"],
                      censored=a["censored"],
                      checks=d.get("checks"))))
