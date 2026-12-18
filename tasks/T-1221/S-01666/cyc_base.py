#!/usr/bin/env python3
"""T-0870: cycle-escaped shared-table first-walk hit constants on toy curves.

Default (quick) mode is a small deterministic run for the verifier.
Use --full [--workers N] [--out results.json] for the full 24/26/28/32-bit campaign.
"""
import sys, math, random, json, time, argparse
from multiprocessing import Pool

L_WALK = 64
NSTEP = 16
M_LIST = (1, 4, 16)
RHO_LIST = (0.25, 0.5, 1, 2, 4, 8)
REGIMES = {"base": (), "esc2": (2,), "esc_full": (2, 3, 4)}


def is_prime(n):
    if n < 2:
        return False
    for q in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % q == 0:
            return n == q
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


class Curve:
    def __init__(self, p, a, b):
        self.p, self.a, self.b = p, a, b

    def add(self, P, Q):
        if P is None:
            return Q
        if Q is None:
            return P
        p = self.p
        x1, y1 = P
        x2, y2 = Q
        if x1 == x2:
            if (y1 + y2) % p == 0:
                return None
            lam = (3 * x1 * x1 + self.a) * pow(2 * y1, -1, p) % p
        else:
            lam = (y2 - y1) * pow(x2 - x1, -1, p) % p
        x3 = (lam * lam - x1 - x2) % p
        return (x3, (lam * (x1 - x3) - y1) % p)

    def neg(self, P):
        return None if P is None else (P[0], (-P[1]) % self.p)

    def mul(self, k, P):
        R = None
        while k > 0:
            if k & 1:
                R = self.add(R, P)
            P = self.add(P, P)
            k >>= 1
        return R

    def rand_point(self, rng):
        p = self.p
        while True:
            x = rng.randrange(p)
            rhs = (x * x * x + self.a * x + self.b) % p
            y = pow(rhs, (p + 1) // 4, p)  # p = 3 mod 4
            if y * y % p == rhs:
                return (x, y)

    def order(self, rng):
        p = self.p
        w = int(2 * math.isqrt(p)) + 3
        s = math.isqrt(w) + 1
        S = 2 * s + 1
        for _ in range(6):
            R = self.rand_point(rng)
            baby = {}
            cur = None
            baby[None] = 0
            pos = R
            for j in range(1, s + 1):
                baby[pos] = j
                baby[self.neg(pos)] = -j
                pos = self.add(pos, R)
            T = self.mul(p + 1, R)
            X = self.neg(T)
            SR = self.mul(S, R)
            cands = []
            G = self.mul(-(w // S + 1) % (1 << 64), SR) if False else None
            gneg = self.neg(SR)
            cur = X
            for _g in range(w // S + 1):  # X - g*SR for g>=0 walk
                pass
            base = X
            Y = base
            for g in range(0, w // S + 2):
                if Y in baby:
                    i = g * S + baby[Y]
                    if abs(i) <= w:
                        cands.append(i)
                Y = self.add(Y, gneg)
            Y = self.add(base, SR)
            for g in range(1, w // S + 2):
                if Y in baby:
                    i = -g * S + baby[Y]
                    if abs(i) <= w:
                        cands.append(i)
                Y = self.add(Y, SR)
            cands = sorted(set(cands))
            if len(cands) == 1:
                return p + 1 + cands[0]
        return None


def make_curve(bits, family, rng):
    """Random prime-order curve; returns (curve, P, r, extra)."""
    while True:
        p = rng.randrange(1 << (bits - 1), 1 << bits) | 1
        p -= (p - 7) % 12  # p = 7 mod 12
        if p.bit_length() != bits or not is_prime(p):
            continue
        for _ in range(60):
            if family == "G2":
                a, b = rng.randrange(1, p), rng.randrange(1, p)
                if (4 * a ** 3 + 27 * b * b) % p == 0:
                    continue
            else:
                a, b = 0, rng.randrange(1, p)
            E = Curve(p, a, b)
            N = E.order(rng)
            if N is None or N == p or not is_prime(N) or N < 1000:
                continue
            P = E.rand_point(rng)
            if E.mul(N, P) is not None:
                continue
            extra = None
            if family == "G6":
                g = 2
                while True:
                    beta = pow(g, (p - 1) // 3, p)
                    if beta != 1:
                        break
                    g += 1
                lam = None
                h = 2
                while lam is None:
                    l = pow(h, (N - 1) // 3, N)
                    if l != 1:
                        lam = l
                    h += 1
                for beta_try in (beta, beta * beta % p):
                    phiP = (beta_try * P[0] % p, P[1])
                    for l in (lam, lam * lam % N):
                        if E.mul(l, P) == phiP:
                            extra = (beta_try, l)
                if extra is None:
                    continue
            return E, P, N, extra


class Walker:
    def __init__(self, E, P, r, extra, rng):
        self.E, self.P, self.r = E, P, r
        self.p = E.p
        self.g6 = extra is not None
        if self.g6:
            self.beta, self.lam = extra
            self.beta2 = self.beta * self.beta % self.p
            self.lam2 = self.lam * self.lam % r
        self.m = [rng.randrange(1, r) for _ in range(NSTEP)]
        self.S = [E.mul(mj, P) for mj in self.m]

    def canon(self, R, a, b):
        """Return canonical class rep of R with scalars: u*R = canon, (ua, ub)."""
        p, r = self.p, self.r
        x, y = R
        u = 1
        if self.g6:
            bx = self.beta * x % p
            b2x = self.beta2 * x % p
            if bx < x and bx <= b2x:
                x, u = bx, self.lam
            elif b2x < x and b2x < bx:
                x, u = b2x, self.lam2
        if y > p - y:
            y = p - y
            u = (-u) % r
        if u != 1:
            a = a * u % r
            b = b * u % r
        return x, y, a, b

    def walk(self, R, a, b, lags):
        """Class walk of L_WALK points; returns list of (key, a, b)."""
        E, p, r = self.E, self.p, self.r
        out = []
        cx, cy, ca, cb = self.canon(R, a, b)
        hist = [(cx, cy)]
        out.append((cx * p + cy, ca, cb))
        for _ in range(L_WALK - 1):
            j = ((cx * 40503) >> 5) & (NSTEP - 1)
            Rn = E.add((cx, cy), self.S[j])
            if Rn is None:
                break
            nx, ny, na, nb = self.canon(Rn, (ca + self.m[j]) % r, cb)
            if lags:
                for lg in lags:
                    if len(hist) >= lg and hist[-lg] == (nx, ny):
                        j2 = (j + 1) & (NSTEP - 1)
                        Rn = E.add((cx, cy), self.S[j2])
                        if Rn is None:
                            break
                        nx, ny, na, nb = self.canon(Rn, (ca + self.m[j2]) % r, cb)
                        break
                if Rn is None:
                    break
            cx, cy, ca, cb = nx, ny, na, nb
            hist.append((cx, cy))
            if len(hist) > 5:
                hist.pop(0)
            out.append((cx * p + cy, ca, cb))
        return out


def job(args):
    bits, fam, batch, ntargets = args
    rng = random.Random(f"T0870-{bits}-{fam}-{batch}")
    E, P, r, extra = make_curve(bits, fam, rng)
    W = Walker(E, P, r, extra, rng)
    sqr = math.sqrt(r)
    dmax = int(max(RHO_LIST) * math.sqrt(max(M_LIST)) * sqr) + 1
    res = {"bits": bits, "fam": fam, "batch": batch, "r": r, "regimes": {}}
    nt = [(rng.randrange(1, r), rng.randrange(1, r)) for _ in range(ntargets)]
    for reg, lags in REGIMES.items():
        wr = random.Random(f"T0870w-{bits}-{fam}-{batch}-{reg}")
        table = {}
        idx = 0
        while idx < dmax:
            R0 = None
            while R0 is None:
                s0 = wr.randrange(1, r)
                R0 = E.mul(s0, P)
            for key, a, b in W.walk(R0, s0, 0, lags):
                idx += 1
                if key not in table:
                    table[key] = (idx, a)
        hits, verified, nhit = [], 0, 0
        for (n, s) in nt:
            Q = E.mul(n, P)
            R0 = E.add(Q, E.mul(s, P))  # Q + sP: scalars (s, 1)
            best = None
            if R0 is not None:
                for key, a, b in W.walk(R0, s, 1, lags):
                    t = table.get(key)
                    if t is not None and (best is None or t[0] < best[0]):
                        best = (t[0], t[1], a, b)
            if best is None:
                hits.append(None)
                continue
            nhit += 1
            idx_t, at, aq, bq = best
            nrec = (at - aq) * pow(bq, -1, r) % r
            if E.mul(nrec, P) == Q:
                verified += 1
            hits.append(idx_t)
        res["regimes"][reg] = {"hits": hits, "nhit": nhit, "verified": verified}
    return res


def chit_cells(hit_idx, r, nt_total):
    out = {}
    sq = math.sqrt(r)
    for M in M_LIST:
        for rho in RHO_LIST:
            D = rho * math.sqrt(M) * sq
            k = sum(1 for h in hit_idx if h is not None and h <= D)
            P = k / nt_total
            Pc = min(max(P, 0.5 / nt_total), 1 - 0.5 / nt_total)
            c = -math.log(1 - Pc) / (D / sq)
            tot = (D + M * L_WALK / Pc) / math.sqrt(M * r)
            out[(M, rho)] = (P, c, tot)
    return out


def agg_chit(batches):
    """Median pointwise c_hit over informative cells, pooled over batches."""
    hit_idx = [h for b in batches for h in b["hits"]]
    r = batches[0]["r"]
    nt = len(hit_idx)
    cells = chit_cells(hit_idx, r, nt)
    cs = [v[1] for v in cells.values() if 0.02 < v[0] < 0.98]
    if not cs:
        return float("nan"), cells
    cs.sort()
    return cs[len(cs) // 2], cells


def slope(xs, ys):
    n = len(xs)
    mx, my = sum(xs) / n, sum(ys) / n
    return sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs)


def analyse(results, sizes, seed=7):
    by = {}
    for r in results:
        for reg, d in r["regimes"].items():
            by.setdefault((r["fam"], reg, r["bits"]), []).append({"hits": d["hits"], "r": r["r"]})
    rng = random.Random(seed)
    summary = {}
    for fam in ("G2", "G6"):
        for reg in REGIMES:
            cs, lc = {}, []
            for bits in sizes:
                c, cells = agg_chit(by[(fam, reg, bits)])
                cs[bits] = c
            xs = [b for b in sizes if cs[b] == cs[b]]
            sl = slope(xs, [math.log2(cs[b]) for b in xs]) if len(xs) >= 2 else float("nan")
            bs = []
            for _ in range(300):
                cb = {}
                for bits in sizes:
                    bl = by[(fam, reg, bits)]
                    samp = [bl[rng.randrange(len(bl))] for _ in bl]
                    cb[bits], _c = agg_chit(samp)
                ok = [b for b in sizes if cb[b] == cb[b] and cb[b] > 0]
                if len(ok) >= 2:
                    bs.append(slope(ok, [math.log2(cb[b]) for b in ok]))
            bs.sort()
            ci = (bs[int(0.025 * len(bs))], bs[int(0.975 * len(bs)) - 1]) if len(bs) > 20 else (None, None)
            summary[f"{fam}/{reg}"] = {"c_hit": cs, "slope_per_bit": sl, "ci95": ci}
    ratios = {}
    for reg in REGIMES:
        ratios[reg] = {b: summary[f"G6/{reg}"]["c_hit"][b] / summary[f"G2/{reg}"]["c_hit"][b] for b in sizes}
    return summary, ratios


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--full", action="store_true")
    ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--out", default=None)
    ap.add_argument("--batches", type=int, default=None)
    ap.add_argument("--targets", type=int, default=None)
    ap.add_argument("--sizes", default=None)
    a = ap.parse_args()
    if a.full:
        sizes = [24, 26, 28, 32]
        nb, nt = 10, 60
    else:
        sizes = [20, 22]
        nb, nt = 2, 30
    if a.sizes:
        sizes = [int(s) for s in a.sizes.split(",")]
    nb = a.batches or nb
    nt = a.targets or nt
    jobs = [(b, f, k, nt) for b in sizes for f in ("G2", "G6") for k in range(nb)]
    t0 = time.time()
    if a.workers > 1:
        with Pool(a.workers) as pool:
            results = pool.map(job, jobs, chunksize=1)
    else:
        results = [job(j) for j in jobs]
    summary, ratios = analyse(results, sizes)
    nhit = sum(d["nhit"] for r in results for d in r["regimes"].values())
    nver = sum(d["verified"] for r in results for d in r["regimes"].values())
    for k, v in summary.items():
        print(k, {b: round(c, 4) for b, c in v["c_hit"].items()}, "slope", round(v["slope_per_bit"], 3), "ci", v["ci95"])
    for reg, rr in ratios.items():
        print("ratio CM/gen", reg, {b: round(x, 3) for b, x in rr.items()})
    print("hits", nhit, "verified", nver, "secs", round(time.time() - t0, 1))
    if a.out:
        json.dump({"sizes": sizes, "batches": nb, "targets": nt, "summary": {k: {"c_hit": {str(b): c for b, c in v["c_hit"].items()}, "slope": v["slope_per_bit"], "ci95": v["ci95"]} for k, v in summary.items()}, "ratios": {k: {str(b): x for b, x in v.items()} for k, v in ratios.items()}, "hits": nhit, "verified": nver}, open(a.out, "w"), indent=1)
    ok = nhit == nver and nhit > 0
    print("ECDLP_RESULT_JSON: " + json.dumps({"ok": bool(ok)}))


if __name__ == "__main__":
    main()
