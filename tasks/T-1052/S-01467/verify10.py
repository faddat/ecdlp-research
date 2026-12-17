import math, random, json
from fractions import Fraction as Fr
# E: y^2 + y = x^3 + x^2 - 2x   (389a1, rank 2, regulator 0.152460...)
def on(P): x, y = P; return y*y + y == x**3 + x**2 - 2*x
def add(P, Q):
    if P is None: return Q
    if Q is None: return P
    x1, y1 = P; x2, y2 = Q
    if x1 == x2:
        if y1 + y2 + 1 == 0: return None
        l = (3*x1*x1 + 2*x1 - 2) / (2*y1 + 1)
    else: l = (y2 - y1) / (x2 - x1)
    x3 = l*l - 1 - x1 - x2; nu = y1 - l*x1
    return (x3, -l*x3 - nu - 1)
def neg(P): return None if P is None else (P[0], -P[1] - 1)
def mul(k, P):
    if k < 0: return mul(-k, neg(P))
    R = None
    while k:
        if k & 1: R = add(R, P)
        P = add(P, P); k >>= 1
    return R
def hx(P):
    if P is None: return 0.0
    x = Fr(P[0]); a, b = abs(x.numerator), x.denominator
    return math.log(max(a, b, 1)) if (a or b) else 0.0
def hhat(P, m=7):  # h_x normalisation: hhat(2P)=4 hhat(P)
    Q = P
    for _ in range(m): Q = add(Q, Q)
    return hx(Q) / 4**m

import math, random, json, sys
from fractions import Fraction as Fr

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
    m1 = {k: mul(k, P1) for k in range(-K, K + 1)}; m2 = {k: mul(k, P2) for k in range(-K, K + 1)}
    best = None; maxdiff = 0.0
    for k1 in range(-K, K + 1):
        for k2 in range(-K, K + 1):
            if padd(mp1[k1], mp2[k2], p) != target: continue
            Pt = add(m1[k1], m2[k2]); h = hx(Pt)
            maxdiff = max(maxdiff, abs(h - float(q((k1, k2)))))
            if best is None or h < best[0]: best = (h, (k1, k2))
    return best, maxdiff


DELTA = 2.5   # empirical bound on |h_x - hhat| (largest seen 1.004), used only to size the candidate ellipse
def lattice_min_naive(p, w0, r1, r2, vmin):
    """naive minimum over ALL lifts with canonical height <= vmin + 2*DELTA, enumerated through the reduced relation basis"""
    P1 = (Fr(-1), Fr(1)); P2 = (Fr(0), Fr(0)); B = vmin + 2 * DELTA
    m = int(math.sqrt(float(B) / min(float(q(r1)), float(q(r2))))) + 3
    best = None; cache = {}
    def mult(k, P):
        key = (k, P)
        if key not in cache: cache[key] = mul(k, P)
        return cache[key]
    # points c + u1*r1 + u2*r2  (lift vectors are w = c - lambda; sign irrelevant, enumerate both orientations via range)
    for u1 in range(-m, m + 1):
        for u2 in range(-m, m + 1):
            w = (w0[0] + u1*r1[0] + u2*r2[0], w0[1] + u1*r1[1] + u2*r2[1])
            if q(w) > B: continue
            Pt = add(mult(w[0], P1), mult(w[1], P2)); h = hx(Pt)
            if best is None or h < best[0]: best = (h, (int(w[0]), int(w[1])))
    return best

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
            K = int(math.sqrt((v + 2 * DELTA) / MU)) + 2
            bt, diff = brute(p, c, K, (table(P1), table(P2)))
            lm = lattice_min_naive(p, w, r1, r2, v)
            out.setdefault("exact_equal", []).append(abs(lm[0] - bt[0]) < 1e-9 and abs(float(q(lm[1])) - float(q(bt[1]))) < 1e-6 or abs(lm[0] - bt[0]) < 1e-9)
            tot += 1; md = max(md, diff)
            # naive-minimal lift must have canonical height within |h - hhat| bound of the CVP minimum
            cnt_ok += abs(bt[0] - v) <= 3.0 and abs(float(q(bt[1])) - v) <= 2 * 3.0 + 1e-6
            out.setdefault("brute", []).append({"c": list(c), "cvp_min_hhat": round(v, 4), "brute_min_naive_h": round(bt[0], 4), "brute_pair": list(bt[1]), "cvp_vec": [int(w[0]), int(w[1])]})
        out["brute_cases"] = tot; out["brute_within_3"] = cnt_ok; out["max_h_minus_hhat_seen"] = round(md, 3)
    return out


def isprime(n):
    if n < 2: return False
    i = 2
    while i * i <= n:
        if n % i == 0: return False
        i += 1
    return True
if __name__ == "__main__":
    import time; t0 = time.time()
    P1 = (Fr(-1), Fr(1)); P2 = (Fr(0), Fr(0)); assert on(P1) and on(P2)
    a = hhat(P1); b = hhat(P2); c = hhat(add(P1, P2))
    reg = a*b - ((c - a - b)/2)**2
    assert abs(reg - 0.152460) < 2e-3, reg           # regulator of 389a1 = 0.15246..., so P1,P2 generate E(Q)
    rng = random.Random(2026); rows = []; ok = True; brute_total = 0; brute_ok = 0; eq_total = 0; eq_ok = 0; maxdiff = 0.0
    LOW = math.sqrt(float(G[0][0]*G[1][1] - G[0][1]**2)) / (2 * math.pi)   # proved lower bound on E[min h]/|H| = sqrt(det G)/(2 pi)
    for p in (157, 191, 193, 271, 509, 293, 839, 941, 1543, 1669, 3469, 2297, 4051, 11329, 60383):
        assert isprime(p) and p != 389
        r = run(p, 300, rng, p < 4096); rows.append(r)
        if p < 4096:
            brute_total += r["brute_cases"]; brute_ok += r["brute_within_3"]; maxdiff = max(maxdiff, r["max_h_minus_hhat_seen"]); eq_total += len(r["exact_equal"]); eq_ok += sum(r["exact_equal"])
        if r["H"] >= 800: ok &= r["ratio_mean_over_H"] >= 0.9 * LOW   # sampling noise allowance 10 percent
    ok &= brute_ok == brute_total and eq_ok == eq_total
    print("ECDLP_RESULT_JSON: " + json.dumps({"ok": bool(ok), "regulator": round(float(reg), 4), "lower_bound_const": round(LOW, 4), "primes": len(rows), "brute_cases": brute_total, "brute_agree": brute_ok, "exact_min_naive_equal": eq_ok, "exact_min_naive_cases": eq_total, "max_naive_minus_canonical": maxdiff, "seconds": round(time.time() - t0, 1)}))
