#!/usr/bin/env python3
"""T-1797 verifier (stdlib only, deterministic, < 120 s, no C toolchain needed).
1. Recomputes c_1..c_5, odd-lag counts and finite-J drift from the packed
   per-(J, curve) aggregates (cells.json.b64gz).
2. Re-certifies every curve (p prime, r prime, p = 2 mod 3, P on curve, [r]P = O).
3. Checks the pairing-enumeration values N_1..N_5 by brute force (945 pairings at
   k = 5) so the prediction c_5 = N_5 / 2^4 = 15.5 is recomputed, not quoted.
Prints one JSON object, then the same behind ECDLP_RESULT_JSON:."""
import base64, gzip, json, os, zlib
from itertools import combinations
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

def indecomposable_count(n):
    """Number of interval-indecomposable perfect matchings of n = 2k positions."""
    def pairings(items):
        if not items:
            yield []
            return
        a, rest = items[0], items[1:]
        for i in range(len(rest)):
            b = rest[i]
            for sub in pairings(rest[:i] + rest[i+1:]):
                yield [(a, b)] + sub
    cnt = 0
    for pr in pairings(list(range(n))):
        ok = True
        for start in range(0, n-1):
            for end in range(start+2, n+1, 2):
                if end - start >= n: continue
                seg = set(range(start, end))
                if all((a in seg) == (b in seg) for a, b in pr):
                    ok = False; break
            if not ok: break
        if ok: cnt += 1
    return cnt

def main():
    checks = {}
    curves = json.load(open(os.path.join(HERE, "curves.json")))["curves"]
    bad = 0
    for c in curves:
        p, r = c["p"], c["r"]
        P = (c["Px"], c["Py"])
        if not is_prime(p) or not is_prime(r) or p % 3 != 2: bad += 1
        if (P[1]*P[1] - (P[0]**3 + c["b"])) % p != 0: bad += 1
        if mul(p, r, P) is not None: bad += 1
    checks["curves"] = len(curves); checks["curve_cert_bad"] = bad
    blob = json.loads(zlib.decompress(base64.b64decode(open(os.path.join(HERE, "cells.json.b64gz")).read())).decode())
    cells = blob["cells"]
    res = {}
    for J in (32, 64):
        sel = [c for c in cells if c["J"] == J]
        ev = [sum(c["ev"][i] for c in sel) for i in range(9)]
        el = [sum(c["elig"][i] for c in sel) for i in range(9)]
        ck = {}
        for k in range(1, 6):
            idx = 2*(k-1)
            ck["c%d" % k] = round(ev[idx]*2*J**k / el[idx], 4)
        res["J%d" % J] = {"runs": sum(c["runs"] for c in sel),
                          "solved": sum(c["solved"] for c in sel),
                          "vfail": sum(c["vfail"] for c in sel),
                          "ev10": ev[8], **ck,
                          "odd_lags": [ev[i] for i in (1, 3, 5, 7)]}
    # pairing enumeration, k = 1..5 (k = 5 brute force over 945 matchings)
    N = {k: indecomposable_count(2*k) for k in range(1, 6)}
    checks["N_enumerated"] = N
    c5_pred = N[5] / 2**4
    r32, r64 = res["J32"], res["J64"]
    checks["ok"] = (bad == 0 and N == {1: 1, 2: 1, 3: 4, 4: 27, 5: 248}
                    and r32["vfail"] == 0 and r64["vfail"] == 0
                    and r32["solved"] == r32["runs"] and r64["solved"] == r64["runs"]
                    and abs(r32["c5"] - 15.5) < 5.0 and abs(r64["c5"] - 15.5) < 8.0)
    checks["cells"] = res
    checks["c5_pred_from_enumeration"] = c5_pred
    print(json.dumps(checks, sort_keys=True))
    print("ECDLP_RESULT_JSON: " + json.dumps({
        "ok": checks["ok"], "N5": N[5], "c5_pred": c5_pred,
        "c5_J32": r32["c5"], "c5_J64": r64["c5"],
        "drift_J32_to_J64": round(r64["c5"] - r32["c5"], 4)}))

if __name__ == "__main__":
    main()
