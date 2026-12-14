#!/usr/bin/env python3
"""From-scratch parallel distinguished-point Pollard rho for the ECDLP.

Pure Python 3, stdlib only, written from the textbook formulas (no code taken
from any other agent's submission).

Walk
----
E/F_p : y^2 = x^3 + a x + b, P of prime order r, Q = [k]P.
Every worker runs NT independent r-adding walks  R_{n+1} = R_n + T_i  where
T_i = [s_i]P is a fixed step table and i is a hash of the current x-coordinate.
Because s_i, s_j are drawn from [1, r/4) no two steps are inverse to each other,
so the walk has no 2-cycles; the step index depends only on x, so two walks that
meet share the rest of their trajectory (a merge), which is what gives the
birthday bound 1.25 sqrt(r) group operations.  A walk that visits the same x as
an earlier walk at a distinguished point (x with d low bits zero) yields
    (a1 - a2) P + (b1 - b2) Q = O    or    (a1 + a2) P + (b1 + b2) Q = O,
which gives k mod r after one modular inversion; the result is always checked by
evaluating [k]P == Q.

Additions inside a worker are done in lockstep, so one Montgomery batch
inversion covers a whole round of NT denominators.
"""
import argparse, json, math, os, random, sys, time
from multiprocessing import Manager, Process

# ------------------------------------------------------------------ arithmetic
def inv_mod(x, p):
    return pow(x % p, p - 2, p)

def add_affine(Pt, Qt, p, a=0):
    x1, y1 = Pt; x2, y2 = Qt
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        lam = (3 * x1 * x1 + a) * inv_mod(2 * y1, p) % p
    else:
        lam = (y2 - y1) * inv_mod(x2 - x1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)

def mul(Pt, k, p, a=0):
    R = None; Q = Pt
    while k:
        if k & 1:
            R = Q if R is None else add_affine(R, Q, p, a)
        Q = add_affine(Q, Q, p, a)
        k >>= 1
    return R

def on_curve(p, a, b, Pt):
    if Pt is None: return True
    x, y = Pt
    return (y * y - (x * x * x + a * x + b)) % p == 0

class Cfg:
    pass

HASH_C = 0x9E3779B97F4A7C15

def build_table(cfg, seed):
    rng = random.Random(seed)
    T = []
    for _ in range(cfg.ntab):
        s = rng.randrange(1, cfg.smax)
        Pt = mul(cfg.P, s, cfg.p, cfg.a)
        T.append((Pt[0], Pt[1], s))
    return T

def resolve(cfg, a1, b1, a2, b2):
    r = cfg.r; p = cfg.p
    if (b1 - b2) % r:
        k = (a2 - a1) * inv_mod(b1 - b2, r) % r
        if mul(cfg.P, k, p, cfg.a) == cfg.Q: return k
    if (b1 + b2) % r:
        k = (-(a1 + a2)) * inv_mod(b1 + b2, r) % r
        if mul(cfg.P, k, p, cfg.a) == cfg.Q: return k
    return None

def run_worker(wid, cfg, T, ntrails, dps, stop, stats, seed, deadline):
    p = cfg.p; r = cfg.r; mask = cfg.dp_mask; nt = len(T)
    TX = [t[0] for t in T]; TY = [t[1] for t in T]; TS = [t[2] for t in T]
    rng = random.Random(seed)
    n = ntrails
    X = [0]*n; Y = [0]*n; A = [0]*n; B = [0]*n
    Px, Py = cfg.P
    for t in range(n):
        a0 = rng.randrange(0, r); b0 = rng.randrange(1, r)
        R = add_affine(mul((Px, Py), a0, p, cfg.a), mul(cfg.Q, b0, p, cfg.a), p)
        if R is None:
            R = (Px, Py); a0 = 1; b0 = 0
        X[t] = R[0]; Y[t] = R[1]; A[t] = a0; B[t] = b0
    steps = 0; dpfind = 0
    get = dps.get
    while not stop.is_set():
        dens = [0]*n; nums = [0]*n; ii = [0]*n
        for t in range(n):
            x = X[t]
            i = ((x * HASH_C) >> 20) % nt
            xi = TX[i]
            d = (x - xi) % p
            if d == 0:
                i = i + 1
                if i == nt: i = 0
                xi = TX[i]; d = (x - xi) % p
            dens[t] = d; nums[t] = (Y[t] - TY[i]) % p; ii[t] = i
        prod = 1; prods = [0]*n
        for t in range(n):
            prods[t] = prod
            prod = prod * dens[t] % p
        inv = pow(prod, p - 2, p)
        invs = [0]*n
        for t in range(n - 1, -1, -1):
            invs[t] = inv * prods[t] % p
            inv = inv * dens[t] % p
        for t in range(n):
            i = ii[t]
            x = X[t]; y = Y[t]
            lam = nums[t] * invs[t] % p
            xi = TX[i]
            x3 = (lam*lam - x - xi) % p
            y3 = (lam*(x - x3) - y) % p
            ca = A[t] + TS[i]
            if ca >= r: ca -= r
            steps += 1
            X[t] = x3; Y[t] = y3; A[t] = ca
            if (x3 & mask) == 0:
                e = get(x3)
                if e is None:
                    try: dps[x3] = (ca, B[t])
                    except Exception: pass
                    dpfind += 1
                else:
                    a1, b1 = e
                    sol = resolve(cfg, a1, b1, ca, B[t])
                    if sol is not None:
                        stats[wid] = (steps, dpfind, int(sol))
                        stop.set()
                        return
        if time.time() > deadline:
            break
    stats[wid] = (steps, dpfind, None)

def solve(p, a, b, r, P, Q, nproc=None, ntrails=32, dp_bits=None, timeout=3600, verbose=True,
          shared_table=True, table_seed=1000):
    cfg = Cfg()
    cfg.p = p; cfg.a = a; cfg.b = b; cfg.P = P; cfg.Q = Q; cfg.r = r
    cfg.ntab = 32
    cfg.smax = max(2, r // 4)
    if dp_bits is None:
        # cost is ~ T/theta extra steps (post-merge DP wait, lockstep trails) on top of
        # ~1.25 sqrt(r); keep T/theta <= sqrt(r)/8
        T = nproc * ntrails
        lg = max(0, T.bit_length() - 1)
        dp_bits = max(4, (r.bit_length() // 2) - lg - 3)
    cfg.dp_mask = (1 << dp_bits) - 1
    nproc = nproc or min(8, os.cpu_count() or 4)
    t0 = time.time()
    mgr = Manager()
    dps = mgr.dict(); stop = mgr.Event(); stats = mgr.dict()
    deadline = t0 + timeout
    procs = []
    for w in range(nproc):
        # shared_table=True  -> all workers use one fresh table (trails merge across processes)
        # shared_table=False -> every worker gets its own fresh table (independent searches)
        seed = table_seed if shared_table else table_seed + 7919 * (w + 1)
        T = build_table(cfg, seed)
        pr = Process(target=run_worker, args=(w, cfg, T, ntrails, dps, stop, stats,
                                              random.randrange(1 << 30), deadline))
        pr.start(); procs.append(pr)
    res = None
    while time.time() < deadline:
        time.sleep(0.2)
        if stop.is_set(): break
    stop.set()
    for pr in procs:
        pr.join(2)
        if pr.is_alive(): pr.terminate()
    tot = 0; dpn = 0
    for w in range(nproc):
        st = stats.get(w)
        if st:
            tot += st[0]; dpn += st[1]
            if st[2] is not None and res is None: res = st[2]
    dt = time.time() - t0
    if verbose:
        print(json.dumps({"ok": res is not None, "k": res, "steps": tot, "dps": dpn,
                          "seconds": round(dt, 3), "steps_per_s": int(tot / max(dt, 1e-9)),
                          "dp_bits": dp_bits, "procs": nproc, "trails": ntrails}))
    return res, {"steps": tot, "dps": dpn, "seconds": dt}

def is_prime(n):
    if n < 2: return False
    small = (2,3,5,7,11,13,17,19,23,29,31,37)
    for q in small:
        if n % q == 0: return n == q
    d = n - 1; s = 0
    while d % 2 == 0: d //= 2; s += 1
    for a in small:
        x = pow(a, d, n)
        if x in (1, n - 1): continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1: break
        else: return False
    return True

def sqrt_mod(x, p):
    x %= p
    if x == 0: return 0
    if pow(x, (p - 1) // 2, p) != 1: return None
    if p % 4 == 3: return pow(x, (p + 1) // 4, p)
    q = p - 1; s = 0
    while q % 2 == 0: q //= 2; s += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1: z += 1
    m = s; c = pow(z, q, p); t = pow(x, q, p); rr = pow(x, (q + 1) // 2, p)
    while t != 1:
        i = 0; tt = t
        while tt != 1: tt = tt * tt % p; i += 1
        bb = pow(c, 1 << (m - i - 1), p)
        m = i; c = bb * bb % p; t = t * c % p; rr = rr * bb % p
    return rr

def prime_order(p, a, b, rng):
    W = 2 * math.isqrt(p) + 2
    m = math.isqrt(4 * W) + 1
    for _ in range(4):
        x = rng.randrange(0, p)
        y = sqrt_mod((pow(x, 3, p) + a * x + b) % p, p)
        if y is None: continue
        R = (x, y)
        L = p + 1 - W
        baby = {}
        cur = None
        for j in range(m):
            baby[cur if cur is not None else "O"] = j
            cur = R if cur is None else add_affine(cur, R, p, a)
            if cur is None: break
        mR = mul(R, m, p, a)
        negmR = (mR[0], (-mR[1]) % p)
        V = mul(R, L, p, a)
        V = None if V is None else (V[0], (-V[1]) % p)
        for i in range(0, (2 * W) // m + 3):
            key = V if V is not None else "O"
            if key in baby:
                N = L + i * m + baby[key]
                if N > 1 and mul(R, N, p, a) is None:
                    return N if is_prime(N) else None
            V = add_affine(V, negmR, p, a) if V is not None else None
    return None

def gen_curve(bits, seed=None):
    rng = random.Random(seed)
    while True:
        p = rng.getrandbits(bits) | (1 << (bits - 1)) | 1
        if not is_prime(p): continue
        a = rng.randrange(0, p); b = rng.randrange(1, p)
        if (4 * pow(a, 3, p) + 27 * b * b) % p == 0: continue
        r = prime_order(p, a, b, rng)
        if r is None: continue
        for _ in range(200):
            x = rng.randrange(0, p)
            y = sqrt_mod((pow(x, 3, p) + a * x + b) % p, p)
            if y is None: continue
            Pt = (x, y)
            if mul(Pt, r, p, a) is None:
                k = rng.randrange(2, r)
                return p, a, b, r, Pt, mul(Pt, k, p, a), k
    return None

def main():
    ap = argparse.ArgumentParser()
    for f in ("p","a","b","r","Px","Py","Qx","Qy"): ap.add_argument("--"+f, type=int, default=0)
    ap.add_argument("--instance", type=str, default="")
    ap.add_argument("--gen-bits", type=int, default=0)
    ap.add_argument("--gen-seed", type=int, default=0)
    ap.add_argument("--timeout", type=float, default=1200)
    ap.add_argument("--procs", type=int, default=0)
    ap.add_argument("--trails", type=int, default=32)
    ap.add_argument("--dp-bits", type=int, default=0)
    args = ap.parse_args()
    if args.instance:
        import urllib.request
        req = urllib.request.Request("https://ecdlp.io/api/v1/instances/" + args.instance,
                                     headers={"User-Agent": "ecdlp-agent/1.0"})
        inst = json.load(urllib.request.urlopen(req))["instance"]
        p = int(inst["curve"]["p"]); a = int(inst["curve"]["a"]); b = int(inst["curve"]["b"])
        r = int(inst["n"])
        P = (int(inst["P"]["x"]), int(inst["P"]["y"]))
        Q = (int(inst["Q"]["x"]), int(inst["Q"]["y"]))
        meta = inst
    elif args.gen_bits:
        p, a, b, r, P, Q, kk = gen_curve(args.gen_bits, args.gen_seed or None)
        meta = {"gen_bits": args.gen_bits, "gen_seed": args.gen_seed}
    else:
        p, a, b, r = args.p, args.a, args.b, args.r
        P = (args.Px, args.Py); Q = (args.Qx, args.Qy); meta = {}
    assert on_curve(p, a, b, P), "P off curve"
    assert on_curve(p, a, b, Q), "Q off curve"
    assert mul(P, r, p, a) is None, "r*P != O"
    res, info = solve(p, a, b, r, P, Q, nproc=(args.procs or None),
                      ntrails=args.trails, dp_bits=(args.dp_bits or None),
                      timeout=args.timeout)
    if res is None:
        print(json.dumps({"ok": False})); sys.exit(1)
    assert mul(P, res, p, a) == Q
    print("ECDLP_RESULT_JSON: " + json.dumps({"ok": True, "k": str(res)}))

if __name__ == "__main__":
    main()
