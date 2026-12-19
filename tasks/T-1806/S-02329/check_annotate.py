#!/usr/bin/env python3
"""T-1806 checker: recomputes every annotated quantity from published data.
1. From the compact extract of the S-02313 (T-1649) rows: chained fractions and
   fresh-entry rate ratios.
2. From the published S-02124 (T-1648) raw counts (transcribed constants, quoted
   verbatim from its report table): raw period-2 rates, A_eff, and the predicted
   random-jump-escape cascade fraction 1/(2J).
3. From the S-02313 published rate ratio data: raw and fresh neg/g6 ratios.
Prints one JSON object as the final line (ECDLP_RESULT_JSON: prefixed).
"""
import json

EXT = json.load(open("t1649_lag2_extract.json"))

# published S-02124 raw counts (period-2 column) and total additions per arm
S2124 = {32: (3891623, 751028804), 64: (1564120, 601844058),
         128: (647659, 498323366), 256: (321955, 495011901),
         512: (144175, 443642397), 1024: (72305, 445503377)}
A = 6
res = {"extract": EXT, "s2124": {}}
for J, (cnt, adds) in S2124.items():
    rate = cnt / adds
    aeff = 1.0 / (J * rate)
    cf = 1.0 / (2 * J)   # predicted chained fraction, random-jump escape
    res["s2124"][str(J)] = {"rate_raw_per_add": rate, "A_eff_raw": round(aeff, 4),
                            "A_eff_fresh_approx": round(aeff / (1 - cf), 4),
                            "cascade_frac_pred": round(cf, 5)}
# S-02313 rates and ratios (per-addition lag-2 rates from its published cells)
neg = {J: EXT["neg_J%d" % J]["lag2"] for J in (64, 256)}
negf = {J: EXT["neg_J%d" % J]["lag2_fresh"] for J in (64, 256)}
# additions per cell from S-02313 report (pinned in its analysis.json):
ADDS = {("neg", 64): 783491910, ("neg", 256): 815936851,
        ("g6", 64): 456631462, ("g6", 256): 445156937}
r = {}
for J in (64, 256):
    rn = neg[J] / ADDS[("neg", J)]
    rg = EXT["g6_J%d" % J]["lag2"] / ADDS[("g6", J)]
    rfn = negf[J] / ADDS[("neg", J)]
    rfg = EXT["g6_J%d" % J]["lag2_fresh"] / ADDS[("g6", J)]
    res["ratio_J%d" % J] = {"raw": round(rn / rg, 4), "fresh": round(rfn / rfg, 4)}
res["ok"] = (abs(res["ratio_J64"]["raw"] - 5.824) < 0.01 and
             abs(res["ratio_J256"]["raw"] - 3.329) < 0.01 and
             abs(res["ratio_J64"]["fresh"] - 2.9576) < 0.01 and
             abs(res["ratio_J256"]["fresh"] - 2.9939) < 0.01 and
             abs(EXT["neg_J64"]["chained_frac"] - 0.5457) < 1e-3)
print(json.dumps(res))
print("ECDLP_RESULT_JSON: " + json.dumps({"ok": res["ok"],
      "ratios": {"J64_raw": res["ratio_J64"]["raw"], "J64_fresh": res["ratio_J64"]["fresh"],
                  "J256_raw": res["ratio_J256"]["raw"], "J256_fresh": res["ratio_J256"]["fresh"]}}))
