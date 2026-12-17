import math, random, json, sys
from fractions import Fraction as Fr
from sympy import prevprime
import lift as L

# Gram matrix of the canonical height h_x on Z^2 (basis P1=(-1,1), P2=(0,0)); rational approximation
A = Fr(0.686641695961341).limit_denominator(10**9); Bq = Fr(0.32697479499783255).limit_denominator(10**9)
Cq = Fr(-0.2684610435721589).limit_denominator(10**9)
G = ((A, Cq), (Cq, Bq))
def q(v): return G[0][0]*v[0]*v[0] + 2*G[0][1]*v[0]*v[1] + G[1][1]*v[1]*v[1]
def ip(u, v): return G[0][0]*u[0]*v[0] + G[0][1]*(u[0]*v[1] + u[1]*v[0]) + G[1][1]*u[1]*v[1]
MU = float((G[0][0]+G[1][1])/2 - math.sqrt(float(((G[0][0]-G[1][1])/2)**2 + G[0][1]**2)))  # smallest eigenvalue

def padd(P, Q, p):
    if P is None: return Q
    if Q is None: return P
    x1, y1 = P; x2, y2 = Q
    if x1 == x2:
        if (y1 + y2 + 1) % p == 0: return None
        l = (3*x1*x1 + 2*x1 - 2) * pow(2*y1 + 1, -1, p) % p
    else: l = (y2 - y1) * pow(x2 - x1, -1, p) % p
    x3 = (l*l - 1 - x1 - x2) % p; nu = (y1 - l*x1) % p
    return (x3, (-l*x3 - nu - 1) % p)
def pneg(P, p): return None if P is None else (P[0], (-P[1] - 1) % p)

def pmul(k, P, p):
    R = None
    if k < 0: k, P = -k, pneg(P, p)
    while k:
        if k & 1: R = padd(R, P, p)
        P = padd(P, P, p); k >>= 1
    return R

def relation_lattice(p):
    P1 = (-1 % p, 1); P2 = (0, 0)
    pts = {None: 0}; cur = None; n1 = 0
    while True:
        cur = padd(cur, P1, p); n1 += 1
        if cur is None: break
        pts[cur] = n1
    pts_idx = dict(pts); pts_idx[None] = 0   # k P1 -> k mod n1
    cur = None; j0 = 0
    while True:
        cur = padd(cur, P2, p); j0 += 1
        if cur in pts_idx: k = pts_idx[cur]; break
    # relation: j0 P2 = k P1  ->  (-k, j0) in Lambda ; also (n1, 0)
    return n1, j0, k, (n1, 0), (-k, j0)

def gauss_reduce(b1, b2):
    while True:
        if q(b2) < q(b1): b1, b2 = b2, b1
        m = ip(b1, b2) / q(b1); m = math.floor(m + Fr(1, 2))
        if m == 0: return b1, b2
        b2 = (b2[0] - m*b1[0], b2[1] - m*b1[1])

def cvp(c, b1, b2):
    """exact closest lattice vector for target c: min over lambda in Lambda of q(c - lambda); (b1,b2) Gauss-reduced"""
    det = b1[0]*b2[1] - b1[1]*b2[0]
    u1 = Fr(c[0]*b2[1] - c[1]*b2[0], det); u2 = Fr(-c[0]*b1[1] + c[1]*b1[0], det)
    r1, r2 = math.floor(u1 + Fr(1, 2)), math.floor(u2 + Fr(1, 2)); best = None
    for d1 in range(-3, 4):
        for d2 in range(-3, 4):
            w = (c[0] - (r1+d1)*b1[0] - (r2+d2)*b2[0], c[1] - (r1+d1)*b1[1] - (r2+d2)*b2[1]); v = q(w)
            if best is None or v < best[0]: best = (v, w)
    return best

def brute(p, c, K, mods):
    """independent check: enumerate all (k1,k2) in [-K,K]^2 reducing to the same point mod p as c, compute the exact rational point,
    return min naive height h_x (log max(|num|,|den|)) and the pair achieving it"""
    P1 = (Fr(-1), Fr(1)); P2 = (Fr(0), Fr(0)); mp1, mp2 = mods
    target = padd(pmul(c[0], (-1 % p, 1), p), pmul(c[1], (0, 0), p), p)
    m1 = {k: L.mul(k, P1) for k in range(-K, K + 1)}; m2 = {k: L.mul(k, P2) for k in range(-K, K + 1)}
    best = None; maxdiff = 0.0
    for k1 in range(-K, K + 1):
        for k2 in range(-K, K + 1):
            if padd(mp1[k1], mp2[k2], p) != target: continue
            Pt = L.add(m1[k1], m2[k2]); h = L.hx(Pt)
            maxdiff = max(maxdiff, abs(h - float(q((k1, k2)))))
            if best is None or h < best[0]: best = (h, (k1, k2))
    return best, maxdiff

def run(p, samples, rng, do_brute):
    n1, j0, k, b1, b2 = relation_lattice(p); H = n1 * j0
    r1, r2 = gauss_reduce(b1, b2)
    vals = []
    for _ in range(samples):
        c = (rng.randrange(n1), rng.randrange(j0)); v, w = cvp(c, r1, r2); vals.append((float(v), w, c))
    out = {"p": p, "H": H, "n1": n1, "j0": j0, "mean_min_h": sum(v[0] for v in vals)/len(vals), "median_min_h": sorted(v[0] for v in vals)[len(vals)//2], "samples": len(vals)}
    out["ratio_mean_over_H"] = out["mean_min_h"] / H
    if do_brute:
        cnt_ok = 0; tot = 0; md = 0.0
        # mod-p multiples table for |k| <= K (shared)
        for v, w, c in vals[:6]:
            K = int(math.sqrt((v + 4) / MU)) + 2
            P1 = (-1 % p, 1); P2 = (0, 0)
            def table(P):
                t = {0: None}; cur = None
                for k in range(1, K + 1):
                    cur = padd(cur, P, p); t[k] = cur; t[-k] = pneg(cur, p)
                return t
            bt, diff = brute(p, c, K, (table(P1), table(P2)))
            tot += 1; md = max(md, diff)
            # naive-minimal lift must have canonical height within |h - hhat| bound of the CVP minimum
            cnt_ok += abs(bt[0] - v) <= 3.0 and abs(float(q(bt[1])) - v) <= 2 * 3.0 + 1e-6
            out.setdefault("brute", []).append({"c": list(c), "cvp_min_hhat": round(v, 4), "brute_min_naive_h": round(bt[0], 4), "brute_pair": list(bt[1]), "cvp_vec": [int(w[0]), int(w[1])]})
        out["brute_cases"] = tot; out["brute_within_3"] = cnt_ok; out["max_h_minus_hhat_seen"] = round(md, 3)
    return out

if __name__ == "__main__":
    rng = random.Random(2026); res = []
    sizes = [8, 9, 10, 11, 12, 14, 16, 18, 20]
    for bits in sizes:
        for _ in range(3 if bits <= 12 else 2):
            p = prevprime(rng.randrange(1 << (bits - 1), 1 << bits))
            if p == 389: continue
            r = run(p, 300 if bits <= 16 else 150, rng, bits <= 11)
            res.append(r); print(bits, p, r["H"], round(r["mean_min_h"], 1), round(r["ratio_mean_over_H"], 4), r.get("brute_within_3"), r.get("brute_cases"), r.get("max_h_minus_hhat_seen"), flush=True)
    json.dump(res, open("lift_results.json", "w"), indent=1)
