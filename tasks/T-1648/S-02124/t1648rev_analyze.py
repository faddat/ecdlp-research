#!/usr/bin/env python3
"""T-1648 verifier + analysis (stdlib). curves.txt: id p b r Px Py beta lam (20 certified prime-order j = 0 curves, 44 bits); inst.txt: line i = (curve id, planted k) for 200 instances
(10 targets per curve); data.b64 = gzip+base64 text, rows 'NJL idx adds escapes cap_restarts ok ev2 .. ev12' (NJL = log2 J; idx = original instance index 200-399; ok = 1: scalar recovered and
equal to the planted k; ev<g> = cycle events detected at lag g, window L = 12, g = period)."""
import json, math, random, gzip, base64, collections
SIZES = (40, 44, 48); LS = (0, 2, 4, 8, 12)
def isprime(n):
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
def add(P, Q, p):
    if P is None: return Q
    if Q is None: return P
    if P[0] == Q[0]:
        if (P[1]+Q[1]) % p == 0: return None
        m = 3*P[0]*P[0]*pow(2*P[1], -1, p) % p
    else: m = (Q[1]-P[1])*pow(Q[0]-P[0], -1, p) % p
    x = (m*m-P[0]-Q[0]) % p
    return (x, (m*(P[0]-x)-P[1]) % p)
def mul(k, P, p):
    R = None
    while k:
        if k & 1: R = add(R, P, p)
        P = add(P, P, p); k >>= 1
    return R
JS = (5, 6, 7, 8, 9, 10)
def cboot(f, cl, B, seed):
    rng = random.Random(seed); v = []
    for _ in range(B):
        ix = [j for c in (rng.randrange(len(cl)) for _ in cl) for j in cl[c]]
        v.append(f(ix))
    v.sort(); return v[int(.025*B)], v[int(.975*B)-1]
def slope(xs, ys):
    n = len(xs); mx = sum(xs)/n; my = sum(ys)/n
    return sum((x-mx)*(y-my) for x, y in zip(xs, ys))/sum((x-mx)**2 for x in xs)
def main():
    curves = []
    for l in open("t1648_curves.txt"):
        t = list(map(int, l.split())); curves.append(dict(p=t[1], b=t[2], r=t[3], P=(t[4], t[5]), beta=t[6], lam=t[7]))
    inst = [tuple(map(int, l.split())) for l in open("t1648_inst.txt")]; assert len(inst) == 200
    for c in curves:
        p, b, r, P = c["p"], c["b"], c["r"], c["P"]
        assert isprime(p) and isprime(r) and p % 12 == 7 and (P[1]**2-P[0]**3-b) % p == 0 and mul(r, P, p) is None
        assert pow(c["beta"], 3, p) == 1 and c["beta"] != 1 and (c["lam"]**2+c["lam"]+1) % r == 0 and mul(c["lam"], P, p) == (c["beta"]*P[0] % p, P[1])
    for ci, k in inst:
        c = curves[ci]; assert 0 < k < c["r"]; Q = mul(k, c["P"], c["p"]); assert Q is not None and (Q[1]**2-Q[0]**3-c["b"]) % c["p"] == 0
    D = {}; nrow = 0; nok = 0
    for l in gzip.decompress(base64.b64decode(open("t1648_data.b64").read())).decode().split("\n"):
        t = list(map(int, l.split())); D[(t[0], t[1]-200)] = t[2:]; nrow += 1; nok += t[5]
    out = {"ok": True, "curves": len(curves), "instances": len(inst), "rows": nrow, "recovered": nok, "censored": nrow-nok}
    ids = list(range(200)); cl = collections.defaultdict(list)
    for j, i in enumerate(ids): cl[inst[i][0]].append(j)
    cl = list(cl.values())
    # row: adds escapes capc ok ev2..ev12 ; ev_g at 4+g-2 = 2+g
    adds = {nj: [D[(nj, i)][0] for i in ids] for nj in JS}
    ev = {(nj, g): [D[(nj, i)][2+g] for i in ids] for nj in JS for g in range(2, 13)}
    cells = {}
    for nj in JS:
        J = 2**nj; tot = sum(adds[nj])
        c = dict(J=J, cens=sum(1-D[(nj, i)][3] for i in ids), adds=tot, counts={str(g): sum(ev[(nj, g)]) for g in range(2, 13)},
                 cap_restarts=sum(D[(nj, i)][2] for i in ids))
        a = [adds[nj][j]/math.sqrt(curves[inst[j][0]]["r"]) for j in ids]
        m = sum(a)/len(a); lo, hi = cboot(lambda ix: sum(a[j] for j in ix)/len(ix), cl, 500, nj)
        c["mean_additions_over_sqrt_r"] = [round(m, 4), round(lo, 4), round(hi, 4)]
        e2 = ev[(nj, 2)]
        aeff = tot/sum(e2)/J
        lo, hi = cboot(lambda ix: sum(adds[nj][j] for j in ix)/sum(e2[j] for j in ix)/J, cl, 500, 100+nj)
        c["A_eff"] = [round(aeff, 4), round(lo, 4), round(hi, 4)]
        c["rate2_per_1e5"] = round(1e5*sum(e2)/tot, 3)
        cells[str(J)] = c
    base = 5
    for nj in JS:
        J = 2**nj; c = cells[str(J)]; exp = {}
        for g, sl in ((3, -2), (4, -2), (5, -3), (6, -3)):
            exp[str(g)] = round(sum(ev[(base, g)])*sum(adds[nj])/sum(adds[base])*(2**(nj-base))**sl, 2)
        c["expected_counts_from_J32"] = exp
    out["cells"] = cells
    fits = {}
    PRED = {2: -1, 3: -2, 4: -2, 5: -3, 6: -3}
    def pois(ys, ns):
        # Poisson regression y_j ~ Poisson(n_j exp(a + b x_j)), x_j = ln J_j - mean; returns slope b (Newton), None if fewer than 10 events
        xs = [nj*math.log(2) for nj in JS]; mx = sum(xs)/len(xs); xs = [x-mx for x in xs]
        if sum(ys) < 10: return None
        a = math.log(sum(ys)/sum(ns)); b = -1.0
        for _ in range(60):
            mu = [n*math.exp(a+b*x) for n, x in zip(ns, xs)]
            g0 = sum(y-m for y, m in zip(ys, mu)); g1 = sum((y-m)*x for y, m, x in zip(ys, mu, xs))
            h00 = sum(mu); h01 = sum(m*x for m, x in zip(mu, xs)); h11 = sum(m*x*x for m, x in zip(mu, xs))
            det = h00*h11-h01*h01
            if det <= 0: return None
            da = (h11*g0-h01*g1)/det; db = (-h01*g0+h00*g1)/det
            da = max(-1.0, min(1.0, da)); db = max(-1.0, min(1.0, db))
            a += da; b += db
            if abs(da)+abs(db) < 1e-12: break
        return b
    for g in range(2, 13):
        tot = {nj: sum(ev[(nj, g)]) for nj in JS}
        f = dict(counts={str(2**nj): tot[nj] for nj in JS}, total_events=sum(tot.values()))
        ys = [tot[nj] for nj in JS]; ns = [sum(adds[nj]) for nj in JS]
        pt = pois(ys, ns)
        if pt is not None:
            rng = random.Random(1000+g); vals = []
            for _ in range(500):
                ix = [j for c in (rng.randrange(len(cl)) for _ in cl) for j in cl[c]]
                yb = [sum(ev[(nj, g)][j] for j in ix) for nj in JS]; nb = [sum(adds[nj][j] for j in ix) for nj in JS]
                v = pois(yb, nb)
                if v is not None: vals.append(v)
            vals.sort(); lo, hi = vals[int(.025*len(vals))], vals[int(.975*len(vals))-1]
            f["slope"] = [round(pt, 3), round(lo, 3), round(hi, 3)]
            if g in PRED: f["predicted"] = PRED[g]; f["prediction_inside_ci"] = (lo <= PRED[g] <= hi)
        fits[str(g)] = f
    out["fits"] = fits
    out["headline_counts"] = [[sum(ev[(nj, g)]) for g in range(2, 13)] for nj in JS]
    out["headline_total_additions"] = [sum(adds[nj]) for nj in JS]
    print(json.dumps(out, sort_keys=True, separators=(",", ":")))
if __name__ == "__main__": main()
