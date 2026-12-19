#!/usr/bin/env python3
"""T-1834: e-resolved fresh lag-2 rate, renewal-null test, and folded closed form.

Data: the original T-1805/S-02358 grid (cell_*.jsonl, 216 runs/cell, 12 curves,
44-bit certified j=0 curves, engine t1805.c with efine/ffine e-profile buckets
e=1,2,3,4,5+) plus the new high-statistics fine_*.jsonl rows (fresh seeds,
seed = 1030000 + 1000*curve + 10*walk + J + inst).

The renewal null (post-escape classes uniform, iid jump indices at non-forced
steps, sign flips independent) predicts rate(e) = 1/(A*J) exactly for every
e >= 3; e = 1 is chained by definition and fresh e = 2 is structurally zero.
Outputs per-cell per-e relative rates with binomial SEs, the significance
verdict per e-bucket, and the folded closed form
    rate_fresh = (1/(A*J)) (1 - f_esc (1 - c)) + E
with E = measured e>=3 excess mass (all quantities measured in-run).
"""
import json, glob, math, os, random, base64, gzip

BASE = os.path.dirname(os.path.abspath(__file__))
T1805 = os.path.join(BASE, "..", "t1805")

def load_rows():
    packed = os.path.join(BASE, "all_rows.json.b64gz")
    if os.path.exists(packed):
        rows = json.loads(gzip.decompress(base64.b64decode(open(packed).read())))
        return rows
    rows = []
    for f in sorted(glob.glob(os.path.join(T1805, "cell_*.jsonl"))):
        for line in open(f):
            d = json.loads(line)
            d["curve"] = (d["seed"] - 30000 - 10 * d["walk"] - d["J"]) // 1000
            rows.append(d)
    for f in sorted(glob.glob(os.path.join(BASE, "fine_*.jsonl"))):
        for line in open(f):
            d = json.loads(line)
            d["curve"] = (d["seed"] - 1030000 - 10 * d["walk"] - d["J"]) // 1000
            rows.append(d)
    return rows

def cluster_ci(sel, stat, B=4000):
    """cluster bootstrap over curves; stat(sel) -> value"""
    by = {}
    for r in sel: by.setdefault(r["curve"], []).append(r)
    cl = list(by.values())
    rng = random.Random(18340000)
    vals = []
    for _ in range(B):
        samp = []
        for _ in cl: samp.extend(cl[rng.randrange(len(cl))])
        vals.append(stat(samp))
    vals.sort()
    return vals[int(0.025 * len(vals))], vals[int(0.975 * len(vals))]

def main():
    rows = load_rows()
    out = {}
    for walk, A in ((0, 2), (1, 6)):
        for J in (64, 256):
            sel = [r for r in rows if r["walk"] == walk and r["J"] == J]
            if not sel: continue
            asym = 1.0 / (A * J)
            ef = [sum(r["efine"][b] for r in sel) for b in range(5)]
            ff = [sum(r["ffine"][b] for r in sel) for b in range(5)]
            fesc = sum(r["escapes"] for r in sel) / sum(r["adds"] for r in sel)
            c = 1.0 - sum(r["lag2_fresh"] for r in sel) / sum(r["lag2"] for r in sel)
            te, tf = sum(ef), sum(ff)
            rate = tf / te
            exc = sum(ff[b] - asym * ef[b] for b in range(2, 5))  # e>=3 excess mass
            E = exc / te
            pred_first = asym * (1 - fesc * (1 - c))
            folded = pred_first + E
            def stat(s):
                e = sum(sum(r["efine"]) for r in s); f = sum(sum(r["ffine"]) for r in s)
                return f / e
            lo, hi = cluster_ci(sel, stat)
            # per-e binomial SE of the relative rate
            per_e = []
            for b in range(2, 5):
                if ef[b]:
                    r_e = ff[b] / ef[b] / asym
                    se = 1.0 / math.sqrt(ff[b]) if ff[b] else None
                    z = (ff[b] - asym * ef[b]) / math.sqrt(asym * ef[b]) if ef[b] else None
                    per_e.append({"e": "3" if b == 2 else ("4" if b == 3 else "5+"),
                                  "rel": round(r_e, 4), "events": ff[b],
                                  "se_pct": round(100 * se, 3) if se else None,
                                  "z": round(z, 2) if z is not None else None})
                else:
                    per_e.append({"e": b, "rel": None, "events": 0})
            key = "%s_J%d" % ("neg" if walk == 0 else "g6", J)
            out[key] = {
                "n_runs": len(sel), "curves": len(set(r["curve"] for r in sel)),
                "fesc": round(fesc, 6), "chained_frac": round(c, 4),
                "e_profile": per_e,
                "excess_mass_pct_of_asym": round(100 * E / asym, 4),
                "Aeff_measured": round(1.0 / (J * rate), 4),
                "Aeff_first_order": round(1.0 / (J * pred_first), 4),
                "Aeff_folded": round(1.0 / (J * folded), 4),
                "rate_ci": [round(lo, 8), round(hi, 8)],
            }
            m = out[key]
            print("%s n=%d fesc=%.5f c=%.4f" % (key, m["n_runs"], fesc, c))
            for p in per_e:
                if p["rel"] is not None:
                    print("  e=%-2s rel=%.4f events=%d SE=%.3f%% z=%+.2f" %
                          (p["e"], p["rel"], p["events"], p["se_pct"] or 0, p["z"] or 0))
            print("  excess E=%.4f%% of asym  Aeff meas %.4f  first-order %.4f  folded %.4f  err fo %.3f%% folded %.3f%%"
                  % (100 * E / asym, m["Aeff_measured"], m["Aeff_first_order"], m["Aeff_folded"],
                     100 * (m["Aeff_first_order"] - m["Aeff_measured"]) / m["Aeff_measured"],
                     100 * (m["Aeff_folded"] - m["Aeff_measured"]) / m["Aeff_measured"]))
    json.dump(out, open(os.path.join(BASE, "analysis_t1834.json"), "w"), indent=1)
    print("ECDLP_RESULT_JSON: " + json.dumps({"ok": True, "cells": out}))

if __name__ == "__main__":
    main()
