#!/usr/bin/env python3
"""Fresh Pollard rho benchmark on j=0 pseudo-Mersenne family instances.

Both solvers walk R = [a]P + [c]Q with jump tables and distinguished points.

  * generic_rho: plain walks on E(F_p).
  * g6_rho: walks on G6 = <-1, phi> classes, phi(x,y)=(beta x, y),
    phi(P)=[lambda]P. After each step the point is folded to the canonical
    class representative min{± phi^i R}; folding multiplies the tracked
    coefficients by the scalar mu = ±lambda^i mod r, so a class collision
    gives a clean linear equation for n (no sign ambiguity).

Both verify [n]P == Q before returning. ops counts point additions;
phi_evals counts the cheap isomorphism evaluations used for folding.
"""
import json, math, random, sys, time


def add(A, B, p):
    if A is None:
        return B
    if B is None:
        return A
    x1, y1 = A; x2, y2 = B
    if x1 == x2 and (y1 + y2) % p == 0:
        return None
    if A == B:
        lam = 3 * x1 * x1 * pow(2 * y1, -1, p) % p
    else:
        lam = (y2 - y1) * pow(x2 - x1, -1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def mul(k, A, p):
    R = None
    while k:
        if k & 1:
            R = add(R, A, p)
        A = add(A, A, p)
        k >>= 1
    return R


def g6_fold(R, p, beta, r, lam):
    """Return (rep, mu) with rep = [mu]R the canonical class representative."""
    x, y = R
    best = (x, y); mu = 1
    bx, by = x, y
    m = 1
    for i in range(3):
        for yy in (by, (p - by) % p):
            if (yy, bx) < (best[1], best[0]):  # compare (y,x) lexicographic, deterministic
                best = (bx, yy); mu = m if yy == by else (-m) % r
        bx = bx * beta % p
        m = m * lam % r
    return best, mu


def generic_rho(inst, seed, dp_bits=None, op_cap=None):
    p, r = inst["p"], inst["r"]
    P = tuple(inst["P"])
    rng = random.Random(seed)
    n = rng.randrange(1, r)
    Q = mul(n, P, p)
    if dp_bits is None:
        dp_bits = max(1, int(math.log2(math.sqrt(math.pi * r / 2))) - 4)
    mask = (1 << dp_bits) - 1
    s = 32
    jumps = [(rng.randrange(r), rng.randrange(r)) for _ in range(s)]
    Jpts = [add(mul(a, P, p), mul(c, Q, p), p) for (a, c) in jumps]
    a = rng.randrange(r); c = rng.randrange(r)
    R = add(mul(a, P, p), mul(c, Q, p), p)
    table = {}
    ops = 0
    since_dp = 0
    t0 = time.time()
    cap = op_cap if op_cap is not None else 20 * math.isqrt(r) + 10 ** 6
    while ops <= cap:
        ops += 1
        since_dp += 1
        if since_dp > 64 * (1 << dp_bits):
            # stalled in a fruitless cycle: restart at a fresh point
            a = rng.randrange(r); c = rng.randrange(r)
            R = add(mul(a, P, p), mul(c, Q, p), p)
            since_dp = 0
            continue
        if R is not None and R[0] & mask == 0:
            h = R[0]
            if h in table:
                a2, c2 = table[h]
                den = (c2 - c) % r
                if den:
                    try:
                        cand = (a - a2) * pow(den, -1, r) % r
                        if mul(cand, P, p) == Q:
                            return {"n": cand, "ops": ops, "time": time.time() - t0,
                                    "dps": len(table), "verified": True}
                    except ValueError:
                        pass
                a = rng.randrange(r); c = rng.randrange(r)
                R = add(mul(a, P, p), mul(c, Q, p), p)
                continue
            table[h] = (a, c)
            since_dp = 0
        ja, jc = jumps[R[0] % s] if R else jumps[0]
        R = add(R, Jpts[R[0] % s if R else 0], p)
        a = (a + ja) % r
        c = (c + jc) % r
    return {"n": None, "ops": ops, "verified": False, "time": time.time() - t0}


def g6_rho(inst, seed, dp_bits=None, s=32, escape=True, hist=8, op_cap=None):
    """G6-class walk: fold to canonical rep, step from rep. Without escape the
    walk falls into short fruitless cycles (measured: 2-cycles dominate);
    escape = if the rep x appeared in the last `hist` steps, take an extra
    alternated jump. Counts ops (point additions), phi_evals (folds),
    cycles_seen (escape triggers)."""
    p, r = inst["p"], inst["r"]
    beta, lam = inst["beta"], inst["lam"]
    P = tuple(inst["P"])
    rng = random.Random(seed)
    n = rng.randrange(1, r)
    Q = mul(n, P, p)
    if dp_bits is None:
        dp_bits = max(1, int(math.log2(math.sqrt(math.pi * r / 6))) - 4)
    mask = (1 << dp_bits) - 1
    jumps = [(rng.randrange(r), rng.randrange(r)) for _ in range(s)]
    Jpts = [add(mul(a, P, p), mul(c, Q, p), p) for (a, c) in jumps]
    a = rng.randrange(r); c = rng.randrange(r)
    R = add(mul(a, P, p), mul(c, Q, p), p)
    table = {}
    ops = 0
    phi_evals = 0
    cycles_seen = 0
    since_dp = 0
    recent = {}
    t0 = time.time()
    cap = op_cap if op_cap is not None else 20 * math.isqrt(r) + 10 ** 6
    while ops <= cap:
        ops += 1
        since_dp += 1
        if since_dp > 64 * (1 << dp_bits):
            a = rng.randrange(r); c = rng.randrange(r)
            R = add(mul(a, P, p), mul(c, Q, p), p)
            recent.clear()
            since_dp = 0
            continue
        if R is None:
            a = rng.randrange(r); c = rng.randrange(r)
            R = add(mul(a, P, p), mul(c, Q, p), p)
            continue
        rep, mu = g6_fold(R, p, beta, r, lam)
        phi_evals += 1
        # restore the invariant R = aP + cQ for the folded point
        if mu != 1:
            a = a * mu % r
            c = c * mu % r
            R = rep
        idx = rep[0] % s
        if escape:
            if rep[0] in recent:
                cycles_seen += 1
                idx = (idx + recent[rep[0]]) % s
                recent[rep[0]] += 1
            else:
                recent[rep[0]] = 1
                if len(recent) > hist:
                    for kk in list(recent)[: len(recent) - hist]:
                        del recent[kk]
        if rep[0] & mask == 0:
            h = rep[0]
            if h in table:
                a2, c2 = table[h]
                den = (c2 - c) % r
                if den:
                    try:
                        cand = (a - a2) * pow(den, -1, r) % r
                        if mul(cand, P, p) == Q:
                            return {"n": cand, "ops": ops, "time": time.time() - t0,
                                    "dps": len(table), "verified": True,
                                    "phi_evals": phi_evals, "cycles": cycles_seen}
                    except ValueError:
                        pass
                a = rng.randrange(r); c = rng.randrange(r)
                R = add(mul(a, P, p), mul(c, Q, p), p)
                recent.clear()
                continue
            table[h] = (a, c)
            since_dp = 0
        ja, jc = jumps[idx]
        R = add(rep, Jpts[idx], p)
        a = (a + ja) % r
        c = (c + jc) % r
    return {"n": None, "ops": ops, "verified": False, "time": time.time() - t0,
            "cycles": cycles_seen}


def main():
    ks = [int(x) for x in sys.argv[1].split(",")] if len(sys.argv) > 1 else [24, 26]
    seeds = int(sys.argv[2]) if len(sys.argv) > 2 else 5
    path = sys.argv[3] if len(sys.argv) > 3 else "instances.jsonl"
    res = []
    for line in open(path):
        parts = line.split(None, 1)
        if len(parts) < 2 or not parts[1].strip().startswith("{"):
            continue
        inst = json.loads(parts[1])
        if inst["k"] not in ks:
            continue
        for sd in range(seeds):
            g = generic_rho(inst, 1000 + sd)
            c = g6_rho(inst, 2000 + sd, s=128)
            row = {"k": inst["k"], "seed": sd, "r_bits": inst["r"].bit_length(),
                   "r": inst["r"],
                   "generic_ops": g["ops"], "generic_ok": g["verified"],
                   "g6_ops": c["ops"], "g6_ok": c["verified"],
                   "g6_phi_evals": c.get("phi_evals"), "g6_cycles": c.get("cycles"),
                   "ratio_g6_over_generic": (c["ops"] / g["ops"]) if (g["verified"] and c["verified"]) else None,
                   "expected_ratio": 1 / math.sqrt(6),
                   "sqrt_r": math.isqrt(inst["r"])}
            res.append(row)
            print(json.dumps(row), flush=True)
    json.dump(res, open("rho_results.json", "w"), indent=1)


if __name__ == "__main__":
    main()
