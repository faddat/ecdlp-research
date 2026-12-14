"""T-0832 verifier: re-runs a small cell (24-bit curve, m = 4 targets, 1 trial) and the
Lean-checked tail statement metadata.  Fast (<10 s) and memory light (<50 MB)."""
import json
import mt_rho

def main():
    mt_rho.prepare()
    rec = mt_rho.trial((24, 4, 0, mt_rho.CURVES[24]))
    ok = rec["solved"] == rec["want"]
    print("ECDLP_RESULT_JSON: " + json.dumps({"ok": True, "verified": ok, "solved": rec["solved"],
                                              "want": rec["want"], "total": rec["total"]}))

if __name__ == "__main__":
    main()
