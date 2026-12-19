#!/usr/bin/env python3
"""T-1737 run: 3 bits x 3 J x 3 arms x 200 instances, clustered over 6 curves per size."""
import json
import subprocess
import sys

NINST = 300
SEED0 = 77370001
JS = (16, 64, 256)

def main():
    curves = json.load(open("curves2.json"))["curves"]
    by_size = {}
    for c in curves:
        by_size.setdefault(c["r"].bit_length(), []).append(c)
    rows = []
    for bits, cs in sorted(by_size.items()):
        for gi, c in enumerate(cs):
            for arm in (0, 1, 2, 3, 4):
                for J in JS:
                    insts = [i for i in range(NINST) if i % len(cs) == gi]
                    args = ["./blind2", str(c["p"]), str(c["a"]), str(c["r"]),
                            str(c["Px"]), str(c["Py"]), str(arm), str(J), str(len(insts)),
                            str(SEED0 + insts[0])]
                    out = subprocess.run(args, capture_output=True, text=True, timeout=100000)
                    for line in out.stdout.strip().splitlines():
                        if not line.startswith("{"):
                            print("WARN:", line)
                            continue
                        r = json.loads(line)
                        r["bits"] = bits
                        r["curve"] = c["p"]
                        r["r"] = c["r"]
                        rows.append(r)
            print("curve %s bits=%d arms done, rows=%d" % (c["p"], bits, len(rows)), flush=True)
    json.dump({"ninst_per_cell": NINST, "seed0": SEED0, "rows": rows}, open("results2.json", "w"))
    solved = sum(1 for r in rows if r["solved"])
    print("total rows", len(rows), "solved", solved)

if __name__ == "__main__":
    main()
