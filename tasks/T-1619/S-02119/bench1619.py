#!/usr/bin/env python3
"""T-1619: plain DP-rho DP-density overhead-law calibration at 20/24/28 bits.
Deterministic, stdlib only. Plain r-adding walk, J=256 hash-index jump table,
no negation map, DP-continuing walk, DP test on low DB bits of x (key carries
the y parity so +/-y with equal x are distinct), lag-12 cycle escape,
trail segment cap 8*2^DB with walker restart, global cap 100*sqrt(r) additions."""
import sys, json, random, math, time, argparse

MASK64 = (1 << 64) - 1

def splitmix64(x):
    x = (x + 0x9E3779B97F4A7C15) & MASK64
    x = ((x ^ (x >> 30)) * 0xBF58476D1CE4E5B9) & MASK64
    x = ((x ^ (x >> 27)) * 0x94D049BB133111EB) & MASK64
    return x ^ (x >> 31)

def is_probable_prime(n):
    if n < 2: return False
    for p in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % p == 0: return n == p
    d, s = n - 1, 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x = pow(a, d, n)
        if x in (1, n-1): continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1: break
        else:
            return False
    return True

def find_curve(bits, salt):
    """Prime-order subgroup r of supersingular y^2 = x^3 + 1 over p = c*r - 1,
    c = 0 mod 12 so p = 2 mod 3 and p = 3 mod 4. #E = p+1 = c*r, P = [c]R."""
    rng = random.Random(f"curve-{bits}-{salt}")
    r = (1 << (bits - 1)) + 2 * rng.randrange(1 << (bits - 2)) + 1
    while not is_probable_prime(r): r += 2
    c = 12
    while True:
        p = c * r - 1
        if is_probable_prime(p): break
        c += 12
    while True:
        x = rng.randrange(2, p)
        h = (x * x % p * x + 1) % p
        y = pow(h, (p + 1) // 4, p)
        if y * y % p == h:
            R = (x, y)
            P = jac_to_affine(jac_mul(c, (R[0], R[1], 1), p), p)
            if P is None: continue
            if jac_to_affine(jac_mul(r, (P[0], P[1], 1), p), p) is None:
                return p, r, c, P

# --- Jacobian arithmetic on y^2 = x^3 + 1 (a = 0) ---
def jac_double(Pp, p):
    X1, Y1, Z1 = Pp
    if Z1 == 0 or Y1 == 0: return (0, 1, 0)
    A = X1 * X1 % p                 # A = X1^2
    B = Y1 * Y1 % p                 # B = Y1^2
    C = B * B % p                   # C = B^2
    t = X1 + B
    D = t * t % p - A - C
    D = D % p; D = D + D; D %= p    # D = 2*((X1+B)^2 - A - C)
    E = A + A; E += A; E %= p       # E = 3A
    F = E * E % p
    X3 = (F - D - D) % p
    Y3 = (E * (D - X3) - C * 8) % p
    Z3 = (Y1 * Z1 * 2) % p
    return (X3, Y3, Z3)

def jac_add_affine(Pp, Aq, p):
    """Jacobian + affine (x, y)."""
    X1, Y1, Z1 = Pp
    if Z1 == 0: return (Aq[0], Aq[1], 1)
    x2, y2 = Aq
    Z1Z1 = Z1 * Z1 % p
    U2 = x2 * Z1Z1 % p
    S2 = y2 * Z1Z1 * Z1 % p
    if X1 == U2:
        if (Y1 + S2) % p == 0: return (0, 1, 0)
        return jac_double(Pp, p)
    H = (U2 - X1) % p
    R = (S2 - Y1) * 2 % p
    HH = H * H % p
    HHH = H * HH % p
    V = X1 * HH % p
    X3 = (R * R - HHH - V - V) % p
    Y3 = (R * (V - X3) - Y1 * HHH) % p
    Z3 = Z1 * H % p
    return (X3, Y3, Z3)

def jac_add_jac(P1, P2, p):
    X1, Y1, Z1 = P1; X2, Y2, Z2 = P2
    if Z1 == 0: return P2
    if Z2 == 0: return P1
    Z1Z1 = Z1 * Z1 % p; Z2Z2 = Z2 * Z2 % p
    U1 = X1 * Z2Z2 % p; U2 = X2 * Z1Z1 % p
    S1 = Y1 * Z2 * Z2Z2 % p; S2 = Y2 * Z1 * Z1Z1 % p
    if U1 == U2:
        if (S1 + S2) % p == 0: return (0, 1, 0)
        return jac_double(P1, p)
    H = (U2 - U1) % p
    w = (S2 - S1) % p
    HH = H * H % p; HHH = H * HH % p
    V = U1 * HH % p
    X3 = (w * w - HHH - V - V) % p
    Y3 = (w * (V - X3) - S1 * HHH) % p
    Z3 = Z1 * Z2 * H % p
    return (X3, Y3, Z3)

def jac_mul(k, Pp, p):
    R = (0, 1, 0)
    Q = Pp
    while k:
        if k & 1: R = jac_add_jac(R, Q, p)
        Q = jac_double(Q, p)
        k >>= 1
    return R

def jac_to_affine(Pp, p):
    X, Y, Z = Pp
    if Z == 0: return None
    zi = pow(Z, -1, p)
    zi2 = zi * zi % p
    return (X * zi2 % p, Y * zi2 % p * zi % p)

def pt_add_aff(P, Q, p):
    x1, y1 = P; x2, y2 = Q
    if x1 == x2 and (y1 + y2) % p == 0: return None
    if x1 == x2:
        lam = 3 * x1 * x1 % p * pow(2 * y1, -1, p) % p
    else:
        lam = (y2 - y1) * pow(x2 - x1, -1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    return (x3, (lam * (x1 - x3) - y1) % p)

def build_instance(p, r, P, k, seed, Apts):
    """Jump table: jumps[i] = [xj, yj, da, db]."""
    Q = jac_to_affine(jac_mul(k, (P[0], P[1], 1), p), p)
    rng = random.Random(seed)
    jumps = []
    for i in range(256):
        da, dap = Apts[i]
        db = rng.randrange(1, r)
        bp = jac_to_affine(jac_mul(db, (Q[0], Q[1], 1), p), p)
        xj, yj = pt_add_aff((dap[0], dap[1]), bp, p)
        jumps.append([xj, yj, da, db])
    return P, Q, jumps

def solve(P, Q, p, r, jumps, DB, sq):
    """Plain DP rho, DP-continuing, lag-12 cycle escape, segment cap 8*2^DB
    (walker restart), global cap 100*sqrt(r) additions."""
    global_cap = int(500 * sq)
    seg_cap = 8 << DB
    rng = random.Random(splitmix64((DB * 0x1234 + Q[0] * 31 + p) & MASK64) ^ 0xABCD)
    def new_walker():
        a0 = rng.randrange(r); b0 = rng.randrange(r)
        X = jac_to_affine(jac_mul(a0, (P[0], P[1], 1), p), p)
        X = pt_add_aff(X, jac_to_affine(jac_mul(b0, (Q[0], Q[1], 1), p), p), p)
        return a0, b0, X, 0
    a, b, X, seg = new_walker()
    table = {}
    adds = 0; cycles = 0; restarts = 0; useless = 0
    mask = (1 << DB) - 1
    prev1 = None; prev2 = None
    while adds < global_cap:
        idx = splitmix64(X[0]) & 255
        jj = idx
        while (jumps[jj][0] - X[0]) % p == 0:
            jj = (jj + 1) & 255
        j = jumps[jj]
        xj, yj, da, db = j
        dx = (xj - X[0]) % p
        lam = (yj - X[1]) * pow(dx, -1, p) % p
        x3 = (lam * lam - X[0] - xj) % p
        y3 = (lam * (X[0] - x3) - X[1]) % p
        X0 = X
        X = (x3, y3)
        a = (a + da) % r; b = (b + db) % r
        adds += 1; seg += 1
        if prev2 is not None and x3 == prev2[0] and y3 == prev2[1]:
            # period-2 cycle: escape with a random jump, keep counters
            cycles += 1
            jj = rng.randrange(256)
            while (jumps[jj][0] - X[0]) % p == 0:
                jj = (jj + 1) & 255
            j = jumps[jj]
            dx = (j[0] - X[0]) % p
            lam = (j[1] - X[1]) * pow(dx, -1, p) % p
            x3 = (lam * lam - X[0] - j[0]) % p
            y3 = (lam * (X[0] - x3) - X[1]) % p
            X = (x3, y3)
            a = (a + j[2]) % r; b = (b + j[3]) % r
            adds += 1; seg += 1
            prev1 = None; prev2 = None
        else:
            prev2 = prev1; prev1 = X0
        if x3 & mask == 0:
            key = (x3, y3 & 1)
            ent = table.get(key)
            if ent is None:
                table[key] = (a, b)
            elif ent[1] == b:
                cycles += 1
            else:
                a2, b2 = ent
                k = (a - a2) * pow((b2 - b) % r, -1, r) % r
                return {"adds": adds, "table": len(table), "useless": useless,
                        "cycles": cycles, "restarts": restarts, "k": k}
        if seg >= seg_cap:
            restarts += 1
            a, b, X, seg = new_walker()
            prev1 = None; prev2 = None
    return None

def run(bits, DB_list, n_inst, seed0):
    p, r, c, P = find_curve(bits, seed0)
    rngj = random.Random(f"coef-{bits}-{seed0}")
    Apts = []
    for i in range(256):
        da = rngj.randrange(1, r)
        # a_i*P computed lazily per instance is expensive; P differs per instance.
        # Instead: fix P per size? No: P depends on R (per size) only -> same for all instances!
    # P is identical for every instance (same curve, same generator), so
    # a_i*P can be precomputed once per size.
    Apts = []
    for i in range(256):
        da = rngj.randrange(1, r)
        ap = jac_to_affine(jac_mul(da, (P[0], P[1], 1), p), p)
        Apts.append((da, ap))
    sq = math.isqrt(r)
    rows = []; instances = []; inst_meta = []
    for i in range(n_inst):
        rng = random.Random(f"inst-{bits}-{seed0}-{i}")
        k = rng.randrange(1, r)
        seed = f"jump-{bits}-{seed0}-{i}"
        Pp, Q, jumps = build_instance(p, r, P, k, seed, Apts)
        instances.append((Pp, Q, jumps, k))
        inst_meta.append({"bits": bits, "inst": i, "Qx": str(Q[0]),
                          "Qy": str(Q[1])})
    for DB in DB_list:
        for i, (Pp, Q, jumps, k) in enumerate(instances):
            res = solve(Pp, Q, p, r, jumps, DB, sq)
            if res is None:
                rows.append({"bits": bits, "DB": DB, "inst": i, "capped": 1})
                continue
            ok = jac_to_affine(jac_mul(res["k"], (Pp[0], Pp[1], 1), p), p) == Q
            if not ok:
                raise AssertionError(f"verification failed bits={bits} DB={DB} inst={i}")
            rows.append({"bits": bits, "DB": DB, "inst": i, "capped": 0,
                         "adds": res["adds"], "table": res["table"],
                         "useless": res["useless"], "cycles": res["cycles"],
                         "restarts": res["restarts"], "k": str(res["k"])})
    meta = {"p": str(p), "r": str(r), "c": c,
            "Px": str(P[0]), "Py": str(P[1]),
            "note": "y^2=x^3+1 supersingular, #E=p+1=c*r, P=[c]R of order r"}
    return rows, meta, inst_meta

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--sizes", default="20,24,28")
    ap.add_argument("--dbs", default="2,4,6,8,10,12")
    ap.add_argument("--n", type=int, default=100)
    ap.add_argument("--seed", type=int, default=20261219)
    ap.add_argument("--out", default="results1619.json")
    args = ap.parse_args()
    sizes = [int(s) for s in args.sizes.split(",")]
    dbs = [int(d) for d in args.dbs.split(",")]
    all_rows = []; metas = {}; all_inst = []
    for bits in sizes:
        t0 = time.time()
        rows, meta, inst_meta = run(bits, dbs, args.n, args.seed)
        metas[str(bits)] = meta
        all_rows.extend(rows)
        all_inst.extend(inst_meta)
        solved = sum(1 for x in rows if not x.get("capped"))
        print(f"bits={bits}: {solved}/{len(rows)} solved in {time.time()-t0:.1f}s", flush=True)
    json.dump({"seed": args.seed, "sizes": sizes, "dbs": dbs, "n": args.n,
               "metas": metas, "rows": all_rows, "instances": all_inst},
              open(args.out, "w"))
    print("ECDLP_RESULT_JSON:" + json.dumps({"rows": len(all_rows),
          "solved": sum(1 for x in all_rows if not x.get('capped'))}))
