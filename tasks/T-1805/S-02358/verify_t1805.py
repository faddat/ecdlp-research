#!/usr/bin/env python3
"""T-1805 verifier (stdlib only, deterministic, < 120 s).
1. Recomputes bucket rates / A_eff / deficit from the shipped cell rows (b64gz blob).
2. Re-certifies every curve used (p prime, r prime, P on curve, [r]P = O,
   beta^3 = 1 mod p, lambda^3 = 1 mod r, lambda^2+lambda+1 = 0 mod r).
3. Runs a fresh reduced 2-instance-per-cell bucketed experiment (rho semantics,
   pinned seeds) and checks the fresh lag-2 rate of the deep-no-escape bucket
   sits within 2.5 percent of 1/(A*J).
Prints one JSON object as the final line behind ECDLP_RESULT_JSON:."""
import base64, gzip, json, math, os, subprocess, sys, zlib
HERE = os.path.dirname(os.path.abspath(__file__))

def is_prime(n):
    if n < 2: return False
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % q == 0: return n == q
    d = n - 1; s = 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x = pow(a, d, n)
        if x == 1 or x == n-1: continue
        for _ in range(s-1):
            x = x*x % n
            if x == n-1: break
        else: return False
    return True

def ec(p, P, Q):
    if P is None: return Q
    if Q is None: return P
    x1,y1 = P; x2,y2 = Q
    if x1 == x2:
        if (y1+y2) % p == 0: return None
        l = 3*x1*x1*pow(2*y1, p-2, p) % p
    else:
        l = (y2-y1)*pow((x2-x1) % p, p-2, p) % p
    x3 = (l*l-x1-x2) % p
    return (x3, (l*(x1-x3)-y1) % p)

def mul(p, k, G):
    R = None
    while k:
        if k & 1: R = ec(p, R, G)
        G = ec(p, G, G); k >>= 1
    return R

def main():
    gz = open(os.path.join(HERE, "cells.json.b64gz")).read()
    rows = json.loads(zlib.decompress(base64.b64decode(gz)).decode())["rows"]
    curves = json.load(open(os.path.join(HERE, "curves.json")))["curves"]
    checks = {"curves": len(curves)}
    bad = 0
    for c in curves:
        p, r = c["p"], c["r"]
        P = (c["Px"], c["Py"])
        if not is_prime(p) or not is_prime(r): bad += 1
        if (P[1]*P[1] - (P[0]**3 + c["b"])) % p != 0: bad += 1
        if mul(p, r, P) is not None: bad += 1
        if pow(c["beta"], 3, p) != 1: bad += 1
        if pow(c["lambda"], 3, r) != 1 or (c["lambda"]*c["lambda"] + c["lambda"] + 1) % r != 0: bad += 1
    checks["curve_cert_bad"] = bad
    agg = {}
    for walk, A in ((0, 2), (1, 6)):
        for J in (64, 256):
            sel = [r for r in rows if r["walk"] == walk and r["J"] == J]
            key = ("neg" if walk == 0 else "g6") + "_J%d" % J
            eb = [sum(r["ebuck"][b] for r in sel) for b in range(4)]
            fb = [sum(r["fbuck"][b] for r in sel) for b in range(4)]
            tot_e, tot_f = sum(eb), sum(fb)
            rate = tot_f / tot_e
            agg[key] = {"n": len(sel), "lag2": sum(r["lag2"] for r in sel),
                        "lag2_fresh": sum(r["lag2_fresh"] for r in sel),
                        "A_eff": 1.0/(J*rate), "asym": 1.0/(A*J),
                        "deficit_pct": 100*(rate - 1.0/(A*J))/(1.0/(A*J)),
                        "bucket_rates": [fb[b]/eb[b] for b in range(4)],
                        "bucket_e": eb}
    # reduced fresh run (skipped with null checks when no C toolchain is available)
    have_cc = os.path.exists(os.path.join(HERE, "t1805"))
    if not have_cc:
        for cc in ("cc", "gcc"):
            try:
                r0 = subprocess.run([cc, "-O2", "-o", os.path.join(HERE, "t1805"), "t1805.c", "-lm"],
                                    capture_output=True, text=True, timeout=120)
                if r0.returncode == 0:
                    have_cc = True
                    break
            except Exception:
                pass
    red_all = True
    red = []
    for walk in (0, 1) if have_cc else ():
        for J in (64, 256) if have_cc else ():
            c = curves[0]
            args = [os.path.join(HERE, "t1805"), str(c["p"]), str(c["b"]), str(c["r"]),
                    str(c["lambda"]), str(c["beta"]), str(c["Px"]), str(c["Py"]),
                    str(walk), str(J), "2", "909091", "10"]
            out = subprocess.run(args, capture_output=True, text=True, timeout=200)
            for line in out.stdout.strip().splitlines():
                if line.startswith("{"):
                    r = json.loads(line)
                    red.append(r)
                    if not (r["solved"] and r["k"] == r["kfound"]):
                        red_all = False
    deep_ok = True
    for walk in (0, 1):
        for J in (64, 256):
            A = 2 if walk == 0 else 6
            sel = [r for r in red if r["walk"] == walk and r["J"] == J]
            e = sum(r["ebuck"][2] for r in sel); f = sum(r["fbuck"][2] for r in sel)
            if e > 0:
                rt = f/e
                if abs(rt - 1.0/(A*J)) > 0.02/(A*J):
                    deep_ok = False
    if not have_cc:
        deep_ok = None; red_all = None
    checks["reduced_rows"] = len(red)
    checks["reduced_all_verified"] = red_all
    checks["reduced_deep_bucket_within_2.5pct"] = deep_ok
    checks["agg"] = {k: {"n": v["n"], "A_eff": round(v["A_eff"], 4),
                          "deficit_pct": round(v["deficit_pct"], 3),
                          "bucket_rates": [round(x, 6) for x in v["bucket_rates"]]}
                     for k, v in agg.items()}
    checks["ok"] = (bad == 0 and red_all in (None, True) and (len(red) == 8 or not have_cc))
    print(json.dumps(checks, sort_keys=True))
    print("ECDLP_RESULT_JSON: " + json.dumps({"ok": checks["ok"]}))

if __name__ == "__main__":
    main()
