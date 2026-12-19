#!/usr/bin/env python3
"""T-1730: trapping threshold of point-functional escapes in J.

Model (own implementation, semantics stated explicitly):
- W lockstep walkers on a prime-order subgroup; jump idx = x0 mod J (J-jump table).
- Global distinguished-point (DP) table stores (point -> (a,b)); a walker that
  reaches a DP point solves if the stored b differs, else records, and restarts
  fresh-random (trail ends). DB = distinguished bits.
- Cycle-stall escape: if a walker's trail length reaches T = 4 * 2^DB additions
  without a DP hit, the engine applies ONE deterministic point-functional
  escape: jump index = mix(x0) mod J (function of the class only, so a walker
  reseeded into the same cycle re-enters it). Escape fires at every multiple of T.
- Trail cap L: exceeding it hard-restarts the walker (cap event).
Cost = total additions per verified solve; we report cap events and escapes.
"""
import json, math, random, time, sys

def is_probable_prime(n):
    if n < 2: return False
    for d in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % d == 0: return n == d
    d = n - 1; r = 0
    while d % 2 == 0: d //= 2; r += 1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x = pow(a, d, n)
        if x in (1, n-1): continue
        for _ in range(r-1):
            x = x*x % n
            if x == n-1: break
        else: return False
    return True

def inv(x, p): return pow(x, -1, p)

def ec_add(P, Q, p):
    if P is None: return Q
    if Q is None: return P
    x1, y1 = P; x2, y2 = Q
    if x1 == x2 and (y1 + y2) % p == 0: return None
    lam = ((y2-y1) * inv(x2-x1, p)) % p if P != Q else (3*x1*x1 * inv(2*y1, p)) % p
    x3 = (lam*lam - x1 - x2) % p
    return (x3, (lam*(x1-x3) - y1) % p)

def ec_mul(k, P, p):
    R = None
    while k:
        if k & 1: R = ec_add(R, P, p)
        P = ec_add(P, P, p); k >>= 1
    return R

def find_supersingular(bits):
    lo = 1 << (bits - 1)
    while True:
        p = random.randrange(lo, 2*lo) | 1
        if p % 3 != 2 or p % 4 != 1: continue
        if not is_probable_prime(p): continue
        r = (p + 1) // 6
        if not is_probable_prime(r): continue
        b = random.randrange(2, p)
        while True:
            x = random.randrange(p)
            rhs = (x*x*x + b) % p
            if pow(rhs, (p-1)//2, p) != 1: continue
            q = p-1; s = 0
            while q % 2 == 0: q //= 2; s += 1
            z = 2
            while pow(z, (p-1)//2, p) != p-1: z += 1
            m = s; c = pow(z, q, p); tt = pow(rhs, q, p); y = pow(rhs, (q+1)//2, p)
            while tt != 1:
                i = 0; t2 = tt
                while t2 != 1: t2 = t2*t2 % p; i += 1
                bb = pow(c, 1 << (m-i-1), p)
                m = i; c = bb*bb % p; tt = tt*c % p; y = y*bb % p
            P = ec_mul(6, (x, y), p)
            if P is not None:
                return p, b, P, r

def mix(v):
    v ^= v >> 16; v = (v * 2654435761) % (1 << 32)
    v ^= v >> 13; v = (v * 2246822519) % (1 << 32)
    return v ^ (v >> 16)

def restart_walker(dp_table, P, Q, p, r):
    """Reservoir reseed: restart from a random stored DP, relation-preserving:
    keep the stored (a0,b0) and optionally add one fresh random jump so the
    walker branches onto a new path with a still-correct coefficient pair."""
    if dp_table and random.random() < 0.8:
        pt, (a0, b0) = random.choice(list(dp_table.items()))
        c, d = random.randrange(1, r), random.randrange(1, r)
        R = ec_add(ec_mul(c, P, p), ec_mul(d, Q, p), p)
        pt = ec_add(pt, R, p)
        if pt is None:
            a1, b1 = random.randrange(r), random.randrange(r)
            return [ec_add(ec_mul(a1, P, p), ec_mul(b1, Q, p), p), a1, b1, 0, 0]
        return [pt, (a0 + c) % r, (b0 + d) % r, 0, 0]
    a1, b1 = random.randrange(r), random.randrange(r)
    return [ec_add(ec_mul(a1, P, p), ec_mul(b1, Q, p), p), a1, b1, 0, 0]

Q_dummy = [None]

def solve_instance(P, Q, p, r, W, J, DB, cap, secret):
    dp_shift = p.bit_length() - DB
    T = 4 * (1 << DB)  # stall threshold in additions
    mult = []
    for _ in range(J):
        k = random.randrange(1, r); l = random.randrange(1, r)
        mult.append((k, l, ec_add(ec_mul(k, P, p), ec_mul(l, Q, p), p)))
    Q_dummy[0] = Q
    # walker state: [pt, a, b, trail_len, escaped_flag]
    ws = []
    for i in range(W):
        a1, b1 = random.randrange(r), random.randrange(r)
        ws.append([ec_add(ec_mul(a1, P, p), ec_mul(b1, Q, p), p), a1, b1, 0, 0])
    dp_table = {}
    adds = cap_events = escapes = trails = 0
    limit = 400 * math.isqrt(r)
    while adds < limit:
        for i in range(W):
            w = ws[i]
            pt, a1, b1, tl, esc = w
            if pt is None:
                ws[i] = restart_walker(dp_table, P, Q, p, r)
                continue
            idx = (mix(pt[0]) % J) if esc else (pt[0] % J)
            k, l, R = mult[idx]
            pt = ec_add(pt, R, p)
            a1 = (a1 + k) % r; b1 = (b1 + l) % r
            tl += 1; adds += 1; esc = 0
            if pt is None:
                ws[i] = restart_walker(dp_table, P, Q, p, r); continue
            if pt[0] >> dp_shift == 0:
                # distinguished point
                if pt in dp_table:
                    a0, b0 = dp_table[pt]
                    if (b0 - b1) % r:
                        n = (a0 - a1) * inv((b1 - b0) % r, r) % r
                        return {"ok": n == secret, "adds": adds, "cap_events": cap_events,
                                "escapes": escapes, "trails": trails,
                                "escapes_per_trail": round(escapes / max(1, trails), 2)}
                else:
                    dp_table[pt] = (a1, b1)
                trails += 1
                ws[i] = restart_walker(dp_table, P, Q, p, r); continue
            if tl > cap:
                cap_events += 1
                ws[i] = restart_walker(dp_table, P, Q, p, r); continue
            if tl % T == 0:
                escapes += 1
                esc = 1  # next jump is the deterministic point-functional escape
            ws[i] = [pt, a1, b1, tl, esc]
    return {"ok": False, "adds": adds, "cap_events": cap_events, "escapes": escapes,
            "trails": trails, "escapes_per_trail": round(escapes / max(1, trails), 2)}

def run_cell(curves, W, J, DB, cap, spc):
    costs, caps_, esc_, oks = [], 0, [], 0
    for p, b, P, r in curves:
        for _ in range(spc):
            n = random.randrange(1, r)
            Q = ec_mul(n, P, p)
            res = solve_instance(P, Q, p, r, W, J, DB, cap, n)
            oks += res["ok"]; caps_ += res["cap_events"]
            esc_.append(res["escapes_per_trail"])
            costs.append(res["adds"] / math.sqrt(r))
    cost = sorted(costs)
    return {"J": J, "DB": DB, "W": W, "cap": cap, "n": len(costs), "verified": oks,
            "mean_cost_over_sqrtr": round(sum(costs)/len(costs), 3),
            "median_cost_over_sqrtr": round(cost[len(cost)//2], 3),
            "cap_events_total": caps_,
            "escapes_per_trail_mean": round(sum(esc_)/max(1, len(esc_)), 2)}

def main():
    t0 = time.time()
    quick = len(sys.argv) > 1 and sys.argv[1] == "quick"
    spc = 10 if quick else 70
    curves = []
    for _ in range(3):
        curves.append(find_supersingular(24))
    print("curves ready", round(time.time()-t0, 1), flush=True)
    results = []
    Js = [8, 16, 24, 32, 48, 64, 96]
    for J in Js:
        for cap in (512, 8192):
            res = run_cell(curves, 16, J, 10, cap, spc)
            results.append(res)
            print(json.dumps(res), flush=True)
        if time.time() - t0 > 900 and not quick:
            print("NOTE: time-bounded partial sweep", flush=True)
            break
    for J in (32, 64):
        for W in (4, 16):
            if J == 64 and W == 16: continue
            res = run_cell(curves, W, J, 10, 512, spc)
            results.append(res)
            print(json.dumps(res), flush=True)
    print("FINAL:", json.dumps({"experiment": "T1730_escape_trapping", "results": results}))

main()
