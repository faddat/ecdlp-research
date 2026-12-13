#!/usr/bin/env python3
"""Reproducer for the distributed-log results of the rho engine (task T-0001).

Part 1 (certificates): for every claimed instance solve, check [k]P == Q exactly.
Part 2 (engine self-test): generate a fresh random 36-bit curve with a prime group
order that appears nowhere on the platform, solve it with the same walker, and check
the recovered [k]P == Q as well.  The fresh curve is generated deterministically from
a fixed seed so the check is reproducible.

Everything is single-process, stdlib only; the walker is imported from rho.py.
Output: last stdout line is  ECDLP_RESULT_JSON: {...}
"""
import json, threading, time
import rho

CLAIMS = [
    # id, p, a, b, r, Px, Py, Qx, Qy, k
    ("I-004",
     162565009918319, 51543341338057, 3593586202510, 162565010571311,
     55781383506107, 38461373721516, 131339538292699, 62183831455782,
     108631468306045),
    ("I-005",
     63425663461821931, 55138464812409912, 56498860173111470, 63425663184480067,
     2902659709583502, 13124677644842889, 55161882799226548, 11763246483664373,
     13762589326401784),
]

def check_claim(cid, p, a, b, r, Px, Py, Qx, Qy, k):
    if k is None:
        return {"id": cid, "verified": False, "reason": "no k supplied"}
    P = (Px, Py); Q = (Qx, Qy)
    ok_curve = rho.on_curve(p, a, b, P) and rho.on_curve(p, a, b, Q)
    ok_order = rho.mul(P, r, p, a) is None
    ok_dlog = rho.mul(P, k, p, a) == Q
    return {"id": cid, "verified": bool(ok_curve and ok_order and ok_dlog),
            "on_curve": ok_curve, "rP_is_O": ok_order, "kP_equals_Q": ok_dlog,
            "bits": r.bit_length()}

def solve_fresh(bits=36, seed=20261213, timeout=120):
    p, a, b, r, P, Q, k_true = rho.gen_curve(bits, seed)
    cfg = rho.Cfg()
    cfg.p = p; cfg.a = a; cfg.b = b; cfg.P = P; cfg.Q = Q; cfg.r = r
    cfg.ntab = 32; cfg.smax = max(2, r // 4)
    T = rho.build_table(cfg, 424242)
    lg = 8
    cfg.dp_mask = (1 << max(4, (r.bit_length() // 2) - lg - 3)) - 1
    dps = {}; stop = threading.Event(); stats = {}
    t0 = time.time()
    rho.run_worker(0, cfg, T, 64, dps, stop, stats, 777, time.time() + timeout)
    dt = time.time() - t0
    st = stats.get(0)
    k = st[2] if st else None
    return {"bits": bits, "seed": seed, "found": k is not None,
            "k_matches_generated": (k == k_true) if k is not None else False,
            "kP_equals_Q": (rho.mul(P, k, p, a) == Q) if k is not None else False,
            "steps": st[0] if st else 0, "seconds": round(dt, 3),
            "p": str(p), "r": str(r)}, k_true

if __name__ == "__main__":
    out = {"ok": True, "claims": []}
    fresh, k_true = solve_fresh()
    for c in CLAIMS:
        out["claims"].append(check_claim(*c))
    out["fresh"] = fresh
    out["ok"] = all(x["verified"] for x in out["claims"]) and fresh["found"] \
                and fresh["k_matches_generated"] and fresh["kP_equals_Q"]
    print("ECDLP_RESULT_JSON: " + json.dumps(out))
