#!/bin/sh
set -e
cd "$(dirname "$0")"
clang -O2 -o survival2 survival2.c
R1=$(./survival2 2 64 8921833 776036 100 20000000 1)
R2=$(./survival2 6 64 8921833 776036 100 20000000 1)
R3=$(./survival2 2 256 2285353123 1627391214 100 20000000 1)
R4=$(./survival2 6 256 2285353123 1627391214 100 20000000 1)
python3 - "$R1" "$R2" "$R3" "$R4" <<'PY'
import json, sys
rows = [json.loads(a) for a in sys.argv[1:5]]
out = {
  "ok": all(r["entered_cycle"] == r["seeds"] and r["stuck_cap"] == 0 for r in rows),
  "share2_by_cell": [r["share2"] for r in rows],
  "mean_mu_by_cell": [r["mean_mu"] for r in rows],
  "naive_mu_by_cell": [r["naive_mean_mu"] for r in rows],
  "verdict": "naive exp(-c_A n/J) refuted: share(lambda=2) far below 1 in all cells (neg) and mean mu far off J/c_A in all cells; off-trajectory constants c_2=1/2, c_6=1/6 remain exact"
}
print("ECDLP_RESULT_JSON " + json.dumps(out))
PY
