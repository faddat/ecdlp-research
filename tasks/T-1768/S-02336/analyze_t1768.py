"""Deterministic stdlib verifier/analyser for T-1768 (does the cost depend on the merge-breaking process only through its mean?)."""
import base64, zlib, json, math, random, collections
def is_prime(n):
    if n < 2: return False
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % q == 0: return n == q
    d = n-1; s = 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x = pow(a, d, n)
        if x in (1, n-1): continue
        for _ in range(s-1):
            x = x*x % n
            if x == n-1: break
        else: return False
    return True
def add(P, Q, a, p):
    if P is None: return Q
    if Q is None: return P
    if P[0] == Q[0]:
        if (P[1]+Q[1]) % p == 0: return None
        l = (3*P[0]*P[0]+a)*pow(2*P[1], -1, p) % p
    else: l = (Q[1]-P[1])*pow(Q[0]-P[0], -1, p) % p
    x = (l*l-P[0]-Q[0]) % p; return (x, (l*(P[0]-x)-P[1]) % p)
def mul(k, P, a, p):
    R = None
    while k:
        if k & 1: R = add(R, P, a, p)
        P = add(P, P, a, p); k >>= 1
    return R
TD = {10: 415, 12: 482, 14: 505}
def Tof(arm, db): return {"B": 512, "D0": 512, "D": TD[db]}.get(arm)
def fraction(arm, db, xc, xtot):
    """usable fraction = probability that a trail reaches its DP before its first merge-breaking event"""
    lam = 2.0**-db; gam = xc*lam
    if arm in ("G", "Z"): return 1.0/(1.0+xtot)
    T = Tof(arm, db)
    if arm == "B": return lam/(lam+gam+1.0/T)
    return lam/(lam+gam)*(1.0-math.exp(-(lam+gam)*T))
def boot(fn, cl, B, seed):
    rng = random.Random(seed); m = len(cl); v = []
    for _ in range(B): v.append(fn([rng.randrange(m) for _ in range(m)]))
    v.sort(); return v[int(0.025*B)], v[int(0.975*B)]
def main():
    rows = [l.split() for l in zlib.decompress(base64.b64decode(open("data.b64").read())).decode().split("\n")]
    curves = {}; nver = 0; cells = collections.defaultdict(dict)
    for t in rows:
        arm = t[0]; v = list(map(int, t[1:]))
        db, idx, p, a, r, b, px, py, qx, qy, adds, capc, found, totev, ntr, nbrk, ncyc = v
        key = (p, a, b)
        if key not in curves:
            assert is_prime(p) and is_prime(r) and (4*a**3+27*b*b) % p != 0 and r > 4*math.isqrt(p)+4
            assert (py*py-px**3-a*px-b) % p == 0 and mul(r, (px, py), a, p) is None
            curves[key] = len(curves)
        assert (qy*qy-qx**3-a*qx-b) % p == 0
        ok = found >= 0
        if ok:
            assert mul(found, (px, py), a, p) == (qx, qy); nver += 1
        cells[(arm, db)][idx] = (curves[key], r, adds, capc, ok, totev, ntr, nbrk, ncyc)
    out = {"ok": True, "rows": len(rows), "curves": len(curves), "solved": sum(1 for t in rows if int(t[13]) >= 0), "verified": nver, "cells": {}}
    ARMS = ["G", "B", "D", "D0", "Z"]
    stat = {}
    for key in sorted(cells):
        arm, db = key; R = cells[key]; ids = sorted(R); n = len(ids)
        sq = [math.sqrt(R[i][1]) for i in ids]
        cost = [R[i][2]/sq[j] for j, i in enumerate(ids)]
        cl = collections.defaultdict(list)
        for j, i in enumerate(ids): cl[R[i][0]].append(j)
        cl = list(cl.values())
        mean = sum(cost)/n
        lo, hi = boot(lambda ix: sum(cost[j] for c in ix for j in cl[c])/sum(len(cl[c]) for c in ix), cl, 800, 17*db+len(arm))
        te = sum(R[i][5] for i in ids); nt = sum(R[i][6] for i in ids); nb = sum(R[i][7] for i in ids); nc = sum(R[i][8] for i in ids)
        elo, ehi = boot(lambda ix: sum(R[ids[j]][5] for c in ix for j in cl[c])/sum(R[ids[j]][6] for c in ix for j in cl[c]), cl, 400, 29*db+len(arm))
        st = {"n": n, "solved": sum(1 for i in ids if R[i][4]), "cap_events": sum(R[i][3] for i in ids), "cost": mean, "cost_ci": [lo, hi],
              "events_per_trail": te/nt, "events_ci": [elo, ehi], "breaks_per_trail": nb/nt, "cycle_events_per_trail": nc/nt, "trails": nt}
        st["f"] = fraction(arm, db, nc/nt, te/nt)
        stat[key] = (st, ids, R, cost, cl)
    # calibration: constant c from the no-break arm Z, pooled over DB (all other arms are out-of-sample)
    c_sqrt = sum(stat[("Z", db)][0]["cost"]*math.sqrt(stat[("Z", db)][0]["f"]) for db in (10, 12, 14))/3
    c_lin = sum(stat[("Z", db)][0]["cost"]*stat[("Z", db)][0]["f"] for db in (10, 12, 14))/3
    out["calibration_c_sqrt_law"] = c_sqrt; out["calibration_c_linear_law"] = c_lin
    for key in sorted(stat):
        st = stat[key][0]; arm, db = key
        st["pred_sqrt"] = c_sqrt/math.sqrt(st["f"]); st["pred_linear"] = c_lin/st["f"]
        # mean-only prediction for D-type arms: usable fraction 1/(1+x_events), same law
        st["pred_mean_only"] = c_sqrt/math.sqrt(1.0/(1.0+st["events_per_trail"]))
        lo, hi = st["cost_ci"]
        st["meas_over_pred_sqrt"] = st["cost"]/st["pred_sqrt"]; st["meas_over_pred_sqrt_ci"] = [lo/st["pred_sqrt"], hi/st["pred_sqrt"]]
        st["meas_over_pred_linear"] = st["cost"]/st["pred_linear"]
        st["meas_over_pred_mean_only"] = st["cost"]/st["pred_mean_only"]
        out["cells"]["%s|%d" % key] = st
    # paired ratios D/B and D0/B and B/G ... at each DB
    pr = {}
    for db in (10, 12, 14):
        for A, Bm in (("D", "B"), ("D0", "B")):
            sa = stat[(A, db)]; sb = stat[(Bm, db)]
            ids = sorted(set(sa[1]) & set(sb[1])); cl = collections.defaultdict(list)
            for j, i in enumerate(ids): cl[sa[2][i][0]].append(j)
            cl = list(cl.values())
            a = [sa[2][i][2] for i in ids]; b = [sb[2][i][2] for i in ids]
            f = lambda ix: sum(a[j] for c in ix for j in cl[c])/sum(b[j] for c in ix for j in cl[c])
            lo, hi = boot(f, cl, 800, 3*db+len(A))
            fa = sa[0]["f"]; fb = sb[0]["f"]
            pr["%s/%s|%d" % (A, Bm, db)] = {"measured": sum(a)/sum(b), "ci": [lo, hi], "pred_distribution_sqrt": math.sqrt(fb/fa), "pred_mean_only": 1.0,
                "pred_distribution_linear": fb/fa}
    out["paired_ratios"] = pr
    print(json.dumps(out, sort_keys=True, separators=(",", ":")))
main()
