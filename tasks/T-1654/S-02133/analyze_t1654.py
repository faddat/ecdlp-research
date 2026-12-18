#!/usr/bin/env python3
"""T-1654 verifier + analysis (stdlib). curves.txt: id p a b r Px Py (8 certified 44-bit general prime-order curves); inst.txt: line i = (curve id, planted k) for 200 instances
(25 targets per curve); data.b64 = gzip+base64 text, rows 'NJL DB idx adds escapes cap_restarts dps ok' (J = 2^NJL; idx = original instance index 250-449; ok = 1: scalar
recovered and equal to the planted k; 0: run stopped at the 30 sqrt(r) additions cap)."""
import json, math, random, gzip, base64, collections
JS = (4, 6, 8, 10); SIZES = (40, 44, 48)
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
def add(P, Q, a, p):
    if P is None: return Q
    if Q is None: return P
    if P[0] == Q[0]:
        if (P[1]+Q[1]) % p == 0: return None
        m = (3*P[0]*P[0]+a)*pow(2*P[1], -1, p) % p
    else: m = (Q[1]-P[1])*pow(Q[0]-P[0], -1, p) % p
    x = (m*m-P[0]-Q[0]) % p
    return (x, (m*(P[0]-x)-P[1]) % p)
def mul(k, P, a, p):
    R = None
    while k:
        if k & 1: R = add(R, P, a, p)
        P = add(P, P, a, p); k >>= 1
    return R
CELLS = [(6, 5), (6, 7), (6, 9), (8, 7), (8, 9), (8, 11), (10, 9), (10, 11), (10, 13)]
A = 2
def cboot(f, cl, B, seed):
    rng = random.Random(seed); v = []
    for _ in range(B):
        ix = [j for c in (rng.randrange(len(cl)) for _ in cl) for j in cl[c]]
        v.append(f(ix))
    v.sort(); return v[int(.025*B)], v[int(.975*B)-1]
def lsq(xs, ys, ws):
    # weighted least squares y = a + b x
    sw = sum(ws); mx = sum(w*x for w, x in zip(ws, xs))/sw; my = sum(w*y for w, y in zip(ws, ys))/sw
    b = sum(w*(x-mx)*(y-my) for w, x, y in zip(ws, xs, ys))/sum(w*(x-mx)**2 for w, x in zip(ws, xs)); a = my-b*mx
    return a, b
def main():
    curves = []
    for l in open("curves.txt"):
        t = list(map(int, l.split())); curves.append(dict(p=t[1], a=t[2], b=t[3], r=t[4], P=(t[5], t[6])))
    inst = [tuple(map(int, l.split())) for l in open("inst.txt")]; assert len(inst) == 200
    for c in curves:
        p, a, b, r, P = c["p"], c["a"], c["b"], c["r"], c["P"]
        assert isprime(p) and isprime(r) and (4*a**3+27*b*b) % p != 0 and (P[1]**2-P[0]**3-a*P[0]-b) % p == 0 and (p+1-r)**2 <= 4*p and mul(r, P, a, p) is None
    for ci, k in inst:
        c = curves[ci]; assert 0 < k < c["r"]; Q = mul(k, c["P"], c["a"], c["p"]); assert Q is not None
    sq = [math.sqrt(curves[ci]["r"]) for ci, k in inst]
    D = {}; nrow = 0; nok = 0
    for l in gzip.decompress(base64.b64decode(open("data.b64").read())).decode().split("\n"):
        t = list(map(int, l.split())); D[(t[0], t[1], t[2]-250)] = t[3:]; nrow += 1; nok += t[7]
    out = {"ok": True, "curves": len(curves), "instances": len(inst), "rows": nrow, "recovered": nok, "censored": nrow-nok}
    ids = list(range(200)); cl = collections.defaultdict(list)
    for j, i in enumerate(ids): cl[inst[i][0]].append(j)
    cl = list(cl.values())
    cells = {}; ci_ = {}
    for nj, db in CELLS:
        J = 2**nj; x = 2**db/(A*J)
        R = [D[(nj, db, i)] for i in ids]   # adds escapes capc dps ok
        a = [R[j][0]/sq[j] for j in ids]; n = len(ids)
        m = sum(a)/n; lo, hi = cboot(lambda ix: sum(a[j] for j in ix)/len(ix), cl, 1000, 3*nj+db)
        cens = sum(1-r[4] for r in R)
        trails = sum(r[3]+r[2] for r in R)
        c = dict(J=J, DB=db, x=x, n=n, cens=cens, mean=round(m, 4), lo=round(lo, 4), hi=round(hi, 4),
                 events_per_trail=round(sum(r[1] for r in R)/trails, 4), dps_per_solve=round(sum(r[3] for r in R)/n, 1),
                 cap_restarts_per_solve=round(sum(r[2] for r in R)/n, 3), cap_bound=(sum(r[2] for r in R)/n > 1.0 or cens > 0))
        cells["%d|%d" % (J, db)] = c; ci_[(nj, db)] = (lo, hi, m)
    out["cells"] = cells
    triples = {}
    for xv in (0.25, 1.0, 4.0):
        mem = [(nj, db) for nj, db in CELLS if 2**db/(A*2**nj) == xv]
        pairs = {}
        for u in range(3):
            for v in range(u+1, 3):
                a1 = ci_[mem[u]]; b1 = ci_[mem[v]]
                pairs["%d-%d" % (2**mem[u][0], 2**mem[v][0])] = (max(a1[0], b1[0]) <= min(a1[1], b1[1]))
        triples[str(xv)] = dict(members=["J%d_DB%d" % (2**nj, db) for nj, db in mem], means=[round(ci_[m_][2], 4) for m_ in mem],
                                all_pairs_overlap=all(pairs.values()), pairs=pairs, common_intersection=(max(ci_[m_][0] for m_ in mem) <= min(ci_[m_][1] for m_ in mem)))
    out["triples"] = triples
    # shape: fit pooled per-cell means against x with several forms, weights 1/var from CI half-width
    xs = []; ys = []; ws = []
    for nj, db in CELLS:
        c = cells["%d|%d" % (2**nj, db)]; xs.append(c["x"]); ys.append(c["mean"]); ws.append(1/(((c["hi"]-c["lo"])/3.92)**2))
    fits = {}
    for name, f in (("a+b*x", lambda x: x), ("a+b*sqrt(x)", math.sqrt), ("a+b*log2(x)", math.log2)):
        a, b = lsq([f(x) for x in xs], ys, ws)
        res = [y-(a+b*f(x)) for x, y in zip(xs, ys)]
        chi2 = sum(w*r*r for w, r in zip(ws, res))
        fits[name] = dict(a=round(a, 4), b=round(b, 4), chi2=round(chi2, 2), dof=len(xs)-2, max_abs_residual=round(max(abs(r) for r in res), 4))
    # power law log-log: log y = a + g log x
    a, g = lsq([math.log(x) for x in xs], [math.log(y) for y in ys], ws)
    res = [y-math.exp(a+g*math.log(x)) for x, y in zip(xs, ys)]
    fits["c*x^g"] = dict(c=round(math.exp(a), 4), g=round(g, 4), max_abs_residual=round(max(abs(r) for r in res), 4))
    out["fits"] = fits
    print(json.dumps(out, sort_keys=True, separators=(",", ":")))
if __name__ == "__main__": main()
