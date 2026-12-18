#!/usr/bin/env python3
"""T-1619 stdlib verifier: re-checks every recovered k against [k]P == Q,
validates curve parameters, and recomputes the summary statistics.
Run: python3 verify1619.py results1619.json  (<120 s)"""
import json, sys

def main(path):
    d = json.load(open(path))
    metas = d["metas"]; insts = d["instances"]
    inst_map = {(i["bits"], i["inst"]): (int(i["Qx"]), int(i["Qy"])) for i in insts}

    def on_curve(P, p):
        x, y = P
        return (y * y - (x * x % p * x + 1)) % p == 0

    def add(P, Q, p):
        if P is None: return Q
        if Q is None: return P
        x1, y1 = P; x2, y2 = Q
        if x1 == x2 and (y1 + y2) % p == 0: return None
        if x1 == x2:
            lam = 3 * x1 * x1 % p * pow(2 * y1, -1, p) % p
        else:
            lam = (y2 - y1) * pow(x2 - x1, -1, p) % p
        x3 = (lam * lam - x1 - x2) % p
        return (x3, (lam * (x1 - x3) - y1) % p)

    def mul(k, P, p):
        R = None; Q = P
        while k:
            if k & 1: R = add(R, Q, p)
            Q = add(Q, Q, p)
            k >>= 1
        return R

    checked = 0
    for bits_s, m in metas.items():
        p = int(m["p"]); r = int(m["r"]); c = m["c"]
        P = (int(m["Px"]), int(m["Py"]))
        assert m["c"] % 12 == 0
        assert p == c * r - 1, "p = c*r-1 violated"
        assert p % 3 == 2, "p must be 2 mod 3 (supersingular y^2=x^3+1)"
        assert p % 4 == 3, "p must be 3 mod 4"
        assert pow(2, p - 1, p) == 1, "p composite?"
        assert pow(2, r - 1, r) == 1, "r composite?"
        assert on_curve(P, p), "P not on curve"
        assert mul(r, P, p) is None, "P does not have order r"
        bits = int(bits_s)
        assert 2 ** (bits - 1) <= r < 2 ** bits, "r not of target bit size"
    for row in d["rows"]:
        if row.get("capped"): continue
        bits = row["bits"]; i = row["inst"]
        m = metas[str(bits)]
        p = int(m["p"]); P = (int(m["Px"]), int(m["Py"]))
        Q = inst_map[(bits, i)]
        assert on_curve(Q, p), "Q not on curve"
        k = int(row["k"])
        assert 0 <= k < p
        assert mul(k, P, p) == Q, f"[k]P != Q for bits={bits} inst={i} DB={row['DB']}"
        checked += 1
    # summary
    import math
    from collections import defaultdict
    agg = defaultdict(list)
    for row in d["rows"]:
        if row.get("capped"): continue
        bits = row["bits"]; m = metas[str(bits)]
        r = int(m["r"])
        agg[(bits, row["DB"])].append(row["adds"] / math.isqrt(r))
    print(f"verified {checked} solves; all [k]P == Q")
    for (bits, db), v in sorted(agg.items()):
        print(f"bits={bits} DB={db}: n={len(v)} mean additions/sqrt(r)={sum(v)/len(v):.4f}")
    print("ECDLP_RESULT_JSON:" + json.dumps({"verified": checked}))

if __name__ == "__main__":
    main(sys.argv[1])
