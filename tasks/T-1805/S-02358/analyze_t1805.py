#!/usr/bin/env python3
"""T-1805 analysis: decompose the fresh-entry lag-2 rate deficit into trail-state
buckets, with cluster bootstrap over the 12 curves.

Buckets (t1805.c, S-02313/T-1649 conventions, lag-2-detectable steps only, rc>=2):
  0: ssr == 2 (first detectable step after spawn)
  1: 3 <= ssr <= 10
  2: ssr > 10, no escape so far in this trail
  3: ssr > 10, at least one escape earlier in this trail
Asymptotic law: rate_fresh = 1/(A*J) in every bucket at leading order.
Curve index recovered from the run seed (seed = 30000 + 1000*curve + 10*walk + J).
"""
import json, glob, random

def load_rows():
    out = []
    for f in sorted(glob.glob("cell_*.jsonl")):
        for line in open(f):
            d = json.loads(line)
            d["curve"] = (d["seed"] - 30000 - 10 * d["walk"] - d["J"]) // 1000
            out.append(d)
    return out

def cell_stats(sel):
    eb = [sum(r["ebuck"][b] for r in sel) for b in range(4)]
    fb = [sum(r["fbuck"][b] for r in sel) for b in range(4)]
    te, tf = sum(eb), sum(fb)
    return eb, fb, tf / te

def main():
    rows = load_rows()
    res = {}
    for walk, A in ((0, 2), (1, 6)):
        for J in (64, 256):
            sel = [r for r in rows if r["walk"] == walk and r["J"] == J]
            if not sel: continue
            eb, fb, rate = cell_stats(sel)
            asym = 1.0 / (A * J)
            deficit = rate - asym
            contrib = [fb[b] - asym * eb[b] for b in range(4)]
            # cluster bootstrap over curves
            bycurve = {}
            for r in sel: bycurve.setdefault(r["curve"], []).append(r)
            cl = list(bycurve.values())
            rng = random.Random(18050000 + J + walk)
            boot = []
            for _ in range(4000):
                samp = []
                for _ in cl:
                    samp.extend(cl[rng.randrange(len(cl))])
                eb2, fb2, r2 = cell_stats(samp)
                boot.append(r2)
            boot.sort()
            lo, hi = boot[int(0.025 * len(boot))], boot[int(0.975 * len(boot))]
            res["%s_J%d" % ("neg" if walk == 0 else "g6", J)] = {
                "n": len(sel), "curves": len(cl),
                "A_eff": 1.0 / (J * rate),
                "rate_fresh": rate, "rate_ci": [lo, hi],
                "asym": asym,
                "deficit_pct": 100 * deficit / asym,
                "bucket_rates": [fb[b] / eb[b] for b in range(4)],
                "bucket_Aeff": [round(eb[b] and 1.0 / (J * fb[b] / eb[b]) or 0, 3) for b in range(4)],
                "bucket_share_of_deficit_pct": [100 * c / deficit for c in contrib],
                "bucket_e": eb}
    for k, v in res.items():
        print(k, "n", v["n"], "A_eff %.4f" % v["A_eff"], "deficit%% %.3f" % v["deficit_pct"],
              "CI [%.6f, %.6f]" % tuple(v["rate_ci"]), "asym", v["asym"])
        print("   bucket rates", [round(x, 6) for x in v["bucket_rates"]],
              "bucket Aeff", v["bucket_Aeff"],
              "shares", [round(x, 1) for x in v["bucket_share_of_deficit_pct"]])
    json.dump(res, open("analysis.json", "w"))
    print("ECDLP_RESULT_JSON: " + json.dumps({
        "ok": True,
        "cells": {k: {"A_eff": round(v["A_eff"], 4), "deficit_pct": round(v["deficit_pct"], 3),
                       "ci_width_pct": round(100 * (v["rate_ci"][1] - v["rate_ci"][0]) / v["asym"], 3)}
                   for k, v in res.items()}}))


def fine(rows):
    """Escape-distance profile: fresh lag-2 rate by e = steps since last escape
    (e = 2,3,4,5+; e = 1 is chained by definition, e = 2 is structurally blocked)."""
    res = {}
    for walk, A in ((0, 2), (1, 6)):
        for J in (64, 256):
            sel = [r for r in rows if r["walk"] == walk and r["J"] == J]
            if not sel: continue
            asym = 1.0 / (A * J)
            ef = [sum(r["efine"][b] for r in sel) for b in range(5)]
            ff = [sum(r["ffine"][b] for r in sel) for b in range(5)]
            # escape rate and chained fraction (measured in-run, no fitting)
            fesc = (sum(r["escapes"] for r in sel)) / (sum(r["adds"] for r in sel))
            c = 1.0 - (sum(r["lag2_fresh"] for r in sel)) / (sum(r["lag2"] for r in sel))
            tot_e = sum(r["ebuck"] for r in sel) if False else sum(sum(r["ebuck"]) for r in sel)
            tot_f = sum(sum(r["fbuck"]) for r in sel)
            rate = tot_f / tot_e
            pred_first_order = asym * (1 - fesc * (1 - c))
            res["%s_J%d" % ("neg" if walk == 0 else "g6", J)] = {
                "efine": ef, "ffine": ff,
                "fine_rates_rel_asym": [round(ff[b] / ef[b] / asym, 4) if ef[b] else None for b in range(5)],
                "fesc": fesc, "chained_frac": c,
                "rate_measured": rate, "rate_pred_first_order": pred_first_order,
                "Aeff_measured": 1.0 / (J * rate),
                "Aeff_pred_first_order": 1.0 / (J * pred_first_order)}
    return res

if __name__ == "__main__":
    main()
    rows = load_rows()
    fr = fine(rows)
    print("--- escape-distance profile (relative to asym) and first-order prediction ---")
    for k, v in fr.items():
        print(k, "fine rel:", v["fine_rates_rel_asym"], "fesc %.5f c %.4f" % (v["fesc"], v["chained_frac"]),
              "Aeff meas %.3f pred %.3f" % (v["Aeff_measured"], v["Aeff_pred_first_order"]))
    out = json.load(open("analysis.json"))
    out["fine"] = {k: {"fine_rates_rel_asym": v["fine_rates_rel_asym"],
                        "fesc": v["fesc"], "chained_frac": v["chained_frac"],
                        "Aeff_measured": round(v["Aeff_measured"], 4),
                        "Aeff_pred_first_order": round(v["Aeff_pred_first_order"], 4)}
                    for k, v in fr.items()}
    json.dump(out, open("analysis.json", "w"))
