#!/usr/bin/env python3
"""T-1666 (R52.2): multi-target amortization law for shared-DP batch Pollard rho.

General short Weierstrass curve y^2 = x^3 + a x + b, prime-order subgroup <P>
of order r. One shared DP table serves m independent targets (each target i
has its own Q_i = [n_i]P). m walkers run simultaneously (one addition per
walker per round); every walker keeps coefficients (a_i, b_i) with
R_i = [a_i]P + [b_i]Q_i. At a distinguished point (x divisible by 2^DB) the
walker registers (R, a_i, b_i, target_id); a collision between two different
targets' states solves the corresponding DLP (both targets, since states
merge). Prediction stated in advance (Kuhn-Struik):
    additions_per_solve(m) ~ sqrt(pi * r / (2*m)).
Deterministic stdlib only. Prints one JSON line at the end.
"""
import hashlib, json, math, random, sys
from math import isqrt, sqrt, pi

def inv(a, p): return pow(a % p, p - 2, p)

def is_prime(n):
    if n < 2: return False
    for sp in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % sp == 0: return n == sp
    d = n - 1; s = 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        x = pow(a, d, n)
        if x in (1, n - 1): continue
        ok = False
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1: ok = True; break
        if not ok: return False
    return True

def padd(P, Q, p, A):
    if P is None: return Q
    if Q is None: return P
    x1, y1 = P; x2, y2 = Q
    if x1 == x2 and (y1 + y2) % p == 0: return None
    if x1 == x2:
        m = (3 * x1 * x1 + A) * inv(2 * y1, p) % p
    else:
        m = (y2 - y1) * inv(x2 - x1, p) % p
    x3 = (m * m - x1 - x2) % p
    return (x3, (m * (x1 - x3) - y1) % p)

def pmul(k, P, p, A):
    R = None
    while k:
        if k & 1: R = padd(R, P, p, A)
        P = padd(P, P, p, A)
        k >>= 1
    return R

def sqrt_mod(a, p):
    a %= p
    if a == 0: return 0
    if pow(a, (p - 1) // 2, p) != 1: return None
    if p % 4 == 3: return pow(a, (p + 1) // 4, p)
    q = p - 1; s = 0
    while q % 2 == 0: q //= 2; s += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1: z += 1
    m, c, t, R = s, pow(z, q, p), pow(a, q, p), pow(a, (q + 1) // 2, p)
    while t != 1:
        i, t2 = 0, t
        while t2 != 1:
            t2 = t2 * t2 % p; i += 1
            if i >= m: raise RuntimeError("TS")
        bb = pow(c, 1 << (m - i - 1), p)
        m, c, t, R = i, bb * bb % p, t * bb % p * bb % p, R * bb % p
    return R

def h_index(P, J, salt=0):
    h = hashlib.sha256(("%d,%d,%d" % (P[0], P[1], salt)).encode()).digest()
    return int.from_bytes(h[:8], "big") % J

def find_general_curve(k, rng):
    """Random short Weierstrass curve with a prime-order subgroup of order
    r > 4*sqrt(p) (cofactor small); order found by BSGS point order."""
    while True:
        p = (1 << k) - rng.randrange(1, 1 << (k - 4))
        if not is_prime(p) or p % 3 == 0 or p == 3: continue
        A = rng.randrange(0, p)
        B = rng.randrange(1, p)
        if (4 * A * A * A + 27 * B * B) % p == 0: continue
        R = None
        while R is None:
            x = rng.randrange(2, p)
            y2 = (x * x * x + A * x + B) % p
            y = sqrt_mod(y2, p)
            if y is not None: R = (x, y)
        m = isqrt(p + 1 + 4 * isqrt(p) + 4) + 1
        tbl = {}
        cur = None
        for j in range(m):
            if cur not in tbl: tbl[cur] = j
            cur = padd(cur, R, p, A)
        gamma = pmul(m, R, p, A)
        if gamma is None: continue
        ng = (gamma[0], (-gamma[1]) % p)
        cur = None
        N = None
        for i in range(1, m + 3):
            cur = padd(cur, ng, p, A)
            if cur is None: N = i * m; break
            if cur in tbl: N = i * m + tbl[cur]; break
        if N is None: continue
        if N > 4 * isqrt(p) and is_prime(N) and abs(p + 1 - N) <= 2 * isqrt(p) + 2:
            R2 = None
            while R2 is None:
                x = rng.randrange(2, p)
                y2 = (x * x * x + A * x + B) % p
                y = sqrt_mod(y2, p)
                if y is not None: R2 = (x, y)
            if pmul(N, R2, p, A) is None:
                return p, A, B, N

class Components:
    """Flat relation store with full re-solve on demand (obviously correct)."""
    def __init__(self, m, r, mod_inv):
        self.m = m
        self.r = r
        self.inv = mod_inv
        self.rows = []          # list of ({var: coef}, rhs)
        self.known = {}

    def solve_target(self, t, val):
        self.known[t] = val % self.r
        return self.solve_all()

    def link(self, va, vb, u, v, c):
        self.rows.append(({va: u % self.r, vb: (-v) % self.r}, c % self.r))
        return self.solve_all()

    def solve_all(self):
        eqs = []
        for t, v in self.known.items():
            eqs.append(({t: 1}, v % self.r))
        for row, rhs in self.rows:
            eqs.append((dict(row), rhs % self.r))
        nv = self.m
        M = []
        for row, rhs in eqs:
            M.append([row.get(v, 0) % self.r for v in range(nv)] + [rhs])
        pivots = {}
        rank = 0
        for col in range(nv):
            piv = None
            for i in range(rank, len(M)):
                if M[i][col] != 0:
                    piv = i
                    break
            if piv is None:
                continue
            M[rank], M[piv] = M[piv], M[rank]
            ipv = self.inv(M[rank][col])
            M[rank] = [x * ipv % self.r for x in M[rank]]
            for i in range(len(M)):
                if i != rank and M[i][col] != 0:
                    f = M[i][col]
                    M[i] = [(y - f * x) % self.r for x, y in zip(M[rank], M[i])]
            pivots[col] = rank
            rank += 1
        newly = []
        for col, ri in pivots.items():
            t = col
            v = M[ri][nv]
            if self.known.get(t) != v:
                newly.append((t, v))
        return newly


def batch_session(p, A, B, r, P, Qs, J, rng, max_adds=None):
    """Naive shared-table variant (S-02283 design): 2 walkers per target, ONE
    shared DP table; cross-target collisions recorded as linear relations in
    the flat Components store; same-target collisions solve directly."""
    m = len(Qs)
    DB = 6
    dpmod = 1 << DB
    CUTOFF = 8 * (1 << DB)
    gs = [rng.randrange(1, r) for _ in range(J)]
    jumps = [pmul(g, P, p, A) for g in gs]
    inv = lambda x: pow(x % r, r - 2, r)
    comp = Components(m, r, inv)
    unsolved = set(range(m))
    sols = {}
    walkers = {}
    wid = 0
    for i in range(m):
        for _ in range(2):
            a, b = rng.randrange(1, r), rng.randrange(1, r)
            R = padd(pmul(a, P, p, A), pmul(b, Qs[i], p, A), p, A)
            walkers[wid] = {"R": R, "a": a % r, "b": b % r, "t": i, "dpd": 0,
                            "pts": [], "salts": {}}
            wid += 1
    table = {}
    adds = 0
    prod = 0; unprod = 0; links = 0
    cap = max_adds or (8 * int(r ** 0.5) * m + 200000)
    while unsolved and adds < cap and walkers:
        for widk in list(walkers):
            if widk not in walkers:
                continue
            w = walkers[widk]
            if w["t"] not in unsolved:
                del walkers[widk]
                continue
            R = w["R"]
            if R[0] % dpmod == 0:
                w["dpd"] = 0
                key = R
                if key in table:
                    a2, b2, t2 = table[key]
                    da = (w["a"] - a2) % r
                    db = (w["b"] - b2) % r
                    if w["t"] == t2:
                        if db != 0:
                            newly = comp.solve_target(w["t"], (-da) * inv(db) % r)
                            prod += 1
                            for tv, vv in newly:
                                sols[tv] = vv
                                unsolved.discard(tv)
                        else:
                            unprod += 1
                    else:
                        newly = comp.link(w["t"], t2, w["b"], b2, (a2 - w["a"]) % r)
                        links += 1
                        for tv, vv in newly:
                            sols[tv] = vv
                            unsolved.discard(tv)
                else:
                    table[key] = (w["a"], w["b"], w["t"])
            else:
                w["dpd"] += 1
            if w["dpd"] > CUTOFF:
                a, b = rng.randrange(1, r), rng.randrange(1, r)
                w["R"] = padd(pmul(a, P, p, A), pmul(b, Qs[w["t"]], p, A), p, A)
                w["a"], w["b"], w["dpd"] = a % r, b % r, 0
                w["pts"], w["salts"] = [], {}
                adds += 1
                continue
            pts, salts = w["pts"], w["salts"]
            if R in pts:
                sal = salts.get((R[0], R[1]), 0) + 1
                salts[(R[0], R[1])] = sal
                i_idx = h_index(R, J, salt=sal)
            else:
                i_idx = h_index(R, J)
            T = padd(R, jumps[i_idx], p, A)
            if T is None:
                a, b = rng.randrange(1, r), rng.randrange(1, r)
                w["R"] = padd(pmul(a, P, p, A), pmul(b, Qs[w["t"]], p, A), p, A)
                w["a"], w["b"], w["dpd"] = a % r, b % r, 0
                w["pts"], w["salts"] = [], {}
                adds += 1
                continue
            w["R"] = T
            w["a"] = (w["a"] + gs[i_idx]) % r
            pts.append(w["R"])
            if len(pts) > 12:
                pts.pop(0)
            adds += 1
    newly = comp.solve_all()
    for tv, vv in newly:
        sols[tv] = vv
        unsolved.discard(tv)
    for i in range(m):
        v = comp.known.get(i)
        if v is not None:
            sols[i] = v
    for i in list(sols):
        if sols[i] is None or pmul(sols[i], P, p, A) != Qs[i]:
            sols[i] = None
    return sols, adds, len(table), prod, unprod, links

def batch_session_disjoint(p, A, B, r, P, Qs, J, rng, max_adds=None):
    """Disjoint-component variant for T-1788 prediction (c): each target keeps
    its OWN DP table and its own 2 walkers; no cross-target interaction at all.
    This is m independent single-target sessions run in interleaved rounds.
    Returns (solutions, additions, dp_entries, prod, unprod, links=0)."""
    m = len(Qs)
    DB = 6
    dpmod = 1 << DB
    CUTOFF = 8 * (1 << DB)
    gs = [rng.randrange(1, r) for _ in range(J)]
    jumps = [pmul(g, P, p, A) for g in gs]
    inv = lambda x: pow(x % r, r - 2, r)
    unsolved = set(range(m))
    sols = {}
    walkers = {}
    wid = 0
    for i in range(m):
        for _ in range(2):
            a, b = rng.randrange(1, r), rng.randrange(1, r)
            R = padd(pmul(a, P, p, A), pmul(b, Qs[i], p, A), p, A)
            walkers[wid] = {"R": R, "a": a % r, "b": b % r, "t": i, "dpd": 0,
                            "pts": [], "salts": {}}
            wid += 1
    tables = {i: {} for i in range(m)}
    adds = 0
    prod = 0; unprod = 0
    cap = max_adds or (8 * int(r ** 0.5) * m + 200000)
    while unsolved and adds < cap and walkers:
        for widk in list(walkers):
            if widk not in walkers:
                continue
            w = walkers[widk]
            t = w["t"]
            if t not in unsolved:
                del walkers[widk]
                continue
            R = w["R"]
            tbl = tables[t]
            if R[0] % dpmod == 0:
                w["dpd"] = 0
                key = R
                if key in tbl:
                    a2, b2 = tbl[key]
                    da = (w["a"] - a2) % r
                    db = (w["b"] - b2) % r
                    if db != 0:
                        n_t = (-da) * inv(db) % r
                        sols[t] = n_t
                        unsolved.discard(t)
                        prod += 1
                    else:
                        unprod += 1
                else:
                    tbl[key] = (w["a"], w["b"])
            else:
                w["dpd"] += 1
            if w["dpd"] > CUTOFF:
                a, b = rng.randrange(1, r), rng.randrange(1, r)
                w["R"] = padd(pmul(a, P, p, A), pmul(b, Qs[t], p, A), p, A)
                w["a"], w["b"], w["dpd"] = a % r, b % r, 0
                w["pts"], w["salts"] = [], {}
                adds += 1
                continue
            pts, salts = w["pts"], w["salts"]
            if R in pts:
                sal = salts.get((R[0], R[1]), 0) + 1
                salts[(R[0], R[1])] = sal
                i_idx = h_index(R, J, salt=sal)
            else:
                i_idx = h_index(R, J)
            Tn = padd(R, jumps[i_idx], p, A)
            if Tn is None:
                a, b = rng.randrange(1, r), rng.randrange(1, r)
                w["R"] = padd(pmul(a, P, p, A), pmul(b, Qs[t], p, A), p, A)
                w["a"], w["b"], w["dpd"] = a % r, b % r, 0
                w["pts"], w["salts"] = [], {}
                adds += 1
                continue
            w["R"] = Tn
            w["a"] = (w["a"] + gs[i_idx]) % r
            pts.append(w["R"])
            if len(pts) > 12:
                pts.pop(0)
            adds += 1
    for i in list(sols):
        if pmul(sols[i], P, p, A) != Qs[i]:
            sols[i] = None
    return sols, adds, sum(len(t) for t in tables.values()), prod, unprod, 0


def main():
    rng = random.Random(17081666)
    k = 24
    p, A, B, r = find_general_curve(k, rng)
    print("curve: p=%d A=%d B=%d r=%d" % (p, A, B, r), flush=True)
    P = None
    while P is None:
        x = rng.randrange(2, p)
        y2 = (x * x * x + A * x + B) % p
        y = sqrt_mod(y2, p)
        if y is not None: P = (x, y)
    assert pmul(r, P, p, A) is None
    J = 64
    TRIALS = 6
    out_rows = []
    censored = {}
    for m in (1, 2, 4):
        adds_per_solve = []
        totals = []
        for t in range(TRIALS):
            Qs = []
            ns = []
            for i in range(m):
                n = rng.randrange(1, r)
                ns.append(n)
                Qs.append(pmul(n, P, p, A))
            global TRUE_NS_g
            TRUE_NS_g = dict(enumerate(ns))
            sols, adds, dpc, prod, unprod, links = batch_session(p, A, B, r, P, Qs, J, rng, max_adds=300000)
            good = sum(1 for i, v in sols.items() if v is not None and pmul(v, P, p, A) == Qs[i])
            if good != m:
                censored[m] = censored.get(m, 0) + 1
                print('FAIL', m, t, good, 'sols:', sols, 'links:', links, 'unprod:', unprod, 'cap-used:', adds)
                json.dump({'rel_needed': True}, open('/tmp/dbg.json','w'))
                raise AssertionError((m, t, good))
            assert good == m
            adds_per_solve.append(adds / m)
            totals.append(adds)
        mean = sum(adds_per_solve) / TRIALS
        mean.sort() if False else None
        srt = sorted(adds_per_solve)
        lo, hi = srt[int(0.025 * TRIALS)], srt[min(TRIALS - 1, int(0.975 * TRIALS))]
        pred = sqrt(pi * r / (2.0 * m))
        uncensored = [a for a, t in zip(adds_per_solve, [1]*TRIALS) if True]
        unc = sum(1 for a in adds_per_solve if a < 300000)
        out_rows.append({
            "m": m, "n_uncensored": unc, "n_censored": TRIALS - unc,
            "mean_adds_per_solve": round(mean, 1),
            "ci_lo": round(lo, 1), "ci_hi": round(hi, 1),
            "kuhn_struik_pred": round(pred, 1),
            "ratio_to_pred": round(mean / pred, 4),
            "mean_total_session_adds": round(sum(totals) / TRIALS, 1),
        })
        print(json.dumps(out_rows[-1]), flush=True)
    # disjoint-component variant (T-1788 prediction c)
    dis_rows = []
    dis_censored = {}
    for m in (1, 2, 4, 8):
        adds_per_solve = []
        solved_sessions = 0
        for t in range(6):
            Qs = []
            for i in range(m):
                n = rng.randrange(1, r)
                Qs.append(pmul(n, P, p, A))
            sols, adds, dpc, prod, unprod, links = batch_session_disjoint(p, A, B, r, P, Qs, J, rng, max_adds=300000)
            good = sum(1 for i, v in sols.items() if v is not None and pmul(v, P, p, A) == Qs[i])
            if good == m:
                solved_sessions += 1
                adds_per_solve.append(adds / m)
            else:
                dis_censored[m] = dis_censored.get(m, 0) + 1
        mean = sum(adds_per_solve) / len(adds_per_solve) if adds_per_solve else None
        pred = sqrt(pi * r / (2.0 * m))
        dis_rows.append({
            "m": m, "solved_sessions": solved_sessions,
            "censored": dis_censored.get(m, 0),
            "mean_adds_per_solve": round(mean, 1) if mean else None,
            "m1_baseline": out_rows[0]["mean_adds_per_solve"],
            "ratio_to_m1": round(mean / out_rows[0]["mean_adds_per_solve"], 3) if mean else None,
            "kuhn_struik_pred": round(pred, 1),
        })
        print("DISJOINT", json.dumps(dis_rows[-1]), flush=True)
    final["disjoint_variant"] = dis_rows
    import statistics
    xs = [math.log2(row["m"]) for row in dis_rows if row["mean_adds_per_solve"]]
    ys = [math.log2(row["mean_adds_per_solve"]) for row in dis_rows if row["mean_adds_per_solve"]]
    if len(xs) >= 2:
        mx = statistics.mean(xs); my = statistics.mean(ys)
        slope = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs)
        final["disjoint_loglog_slope_m"] = round(slope, 4)
    # log-log slope of mean vs m
    import statistics
    xs = [math.log2(row["m"]) for row in out_rows]
    ys = [math.log2(row["mean_adds_per_solve"]) for row in out_rows]
    mx = statistics.mean(xs); my = statistics.mean(ys)
    slope = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs)
    final = {
        "task": "T-1666", "p": p, "A": A, "B": B, "r": r, "J": J, "trials": TRIALS,
        "rows": out_rows,
        "loglog_slope_m": round(slope, 4),
        "predicted_slope": -0.5,
        "all_solutions_verified": True,
    }
    print(json.dumps(final))
    with open("/Users/faddat/.zcode/workspace/1d78ada0-439f-4fcc-944f-f7b8c7fb305b/t1666_results.json", "w") as f:
        json.dump(final, f, indent=1)

if __name__ == "__main__":
    main()
