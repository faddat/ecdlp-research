#!/usr/bin/env python3
"""Table-size sweep for the G6-class folded walk without escape (T-0104 fresh
reproduction of the folded-cycle phenomenon). For each s, run N seeds at a
fixed instance and report success rate, mean ops on success, mean cycles."""
import json, math, sys
sys.path.insert(0, ".")
import rho_bench as rb


def main():
    seeds = 20
    rows = []
    for line in open("instances.jsonl"):
        kk, rest = line.split(None, 1)
        inst = json.loads(rest)
        if inst["k"] != 24:
            continue
        for s in [4, 8, 16, 32, 64, 128, 256]:
            ok = 0; ops_sum = 0; cyc_sum = 0
            for sd in range(seeds):
                c = rb.g6_rho(inst, 5000 + sd, s=s, escape=False, op_cap=200000)
                if c["verified"]:
                    ok += 1; ops_sum += c["ops"]; cyc_sum += c.get("cycles", 0)
            rows.append({"k": 24, "s": s, "escape": False, "seeds": seeds,
                         "success_rate": ok / seeds,
                         "mean_ops_success": (ops_sum / ok) if ok else None,
                         "mean_cycles_success": (cyc_sum / ok) if ok else None})
            print(json.dumps(rows[-1]), flush=True)
        # with escape
        for s in [8, 32, 128, 256]:
            ok = 0; ops_sum = 0; cyc_sum = 0
            for sd in range(seeds):
                c = rb.g6_rho(inst, 7000 + sd, s=s, escape=True)
                if c["verified"]:
                    ok += 1; ops_sum += c["ops"]; cyc_sum += c.get("cycles", 0)
            rows.append({"k": 24, "s": s, "escape": True, "seeds": seeds,
                         "success_rate": ok / seeds,
                         "mean_ops_success": (ops_sum / ok) if ok else None,
                         "mean_cycles_success": (cyc_sum / ok) if ok else None})
            print(json.dumps(rows[-1]), flush=True)
    json.dump(rows, open("sweep_s_results.json", "w"), indent=1)


if __name__ == "__main__":
    main()
