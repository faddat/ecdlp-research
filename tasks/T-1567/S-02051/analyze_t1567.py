#!/usr/bin/env python3
"""T-1567 verifier + analysis (stdlib). curves.txt: id p b r Px Py beta lam; inst.txt: line i = (curve id, planted k); data.b64 = gzip+base64 text,
rows 'S idx additions cycle_events precompute_ops ok' (S = jump coefficient bits, 0 = full; ok = 1: scalar recovered and equal to the planted k).
Instances 0-599 are 40-bit, 600-1199 44-bit, 1200-1799 48-bit; 24 curves per size, 25 targets per curve (instance i: curve (i % 600) // 25 of its size)."""
import json, math, random, gzip, base64, collections
SV = (8, 12, 16, 20, 24, 0); SIZES = (40, 44, 48)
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
def clusters(ids):
    cl = collections.defaultdict(list)
    for j, i in enumerate(ids): cl[(i % 600)//25].append(j)
    return list(cl.values())
def cboot(f, cl, B, seed):
    rng = random.Random(seed); v = []
    for _ in range(B):
        ix = [j for c in (rng.randrange(len(cl)) for _ in cl) for j in cl[c]]
        v.append(f(ix))
    v.sort(); return v[int(.025*B)], v[int(.975*B)-1]
def main():
    curves = []
    for l in open("curves.txt"):
        t = list(map(int, l.split())); curves.append(dict(p=t[1], b=t[2], r=t[3], P=(t[4], t[5]), beta=t[6], lam=t[7]))
    inst = [tuple(map(int, l.split())) for l in open("inst.txt")]; assert len(inst) == 1800
    for c in curves:
        p, b, r, P = c["p"], c["b"], c["r"], c["P"]
        assert isprime(p) and isprime(r) and p % 12 == 7 and (P[1]**2-P[0]**3-b) % p == 0 and mul(r, P, p) is None
        assert pow(c["beta"], 3, p) == 1 and c["beta"] != 1 and (c["lam"]**2+c["lam"]+1) % r == 0 and mul(c["lam"], P, p) == (c["beta"]*P[0] % p, P[1])
    for ci, k in inst:
        c = curves[ci]; assert 0 < k < c["r"]; Q = mul(k, c["P"], c["p"]); assert Q is not None and (Q[1]**2-Q[0]**3-c["b"]) % c["p"] == 0
    sq = [math.sqrt(curves[ci]["r"]) for ci, k in inst]
    D = {}
    nrow = 0; nok = 0
    for l in gzip.decompress(base64.b64decode(open("data.b64").read())).decode().split("\n"):
        t = list(map(int, l.split())); D[(t[0], t[1])] = t[2:]; nrow += 1; nok += t[5]
    out = {"ok": True, "curves": len(curves), "instances": len(inst), "rows": nrow, "recovered": nok, "censored": nrow-nok}
    cells = {}
    for si, s in enumerate(SIZES):
        lo_i, hi_i = si*600, (si+1)*600
        ids = [i for i in range(lo_i, hi_i) if all((sv, i) in D for sv in SV)]
        cl = clusters(ids); n = len(ids)
        full_a = [D[(0, i)][0]/sq[i] for i in ids]; full_raw = [D[(0, i)][0] for i in ids]; full_pre = [D[(0, i)][2] for i in ids]
        for sv in SV:
            a = [D[(sv, i)][0]/sq[i] for i in ids]; raw = [D[(sv, i)][0] for i in ids]; cyc = [D[(sv, i)][1] for i in ids]; pre = [D[(sv, i)][2] for i in ids]
            ratio = sum(a)/sum(full_a); rlo, rhi = cboot(lambda ix: sum(a[j] for j in ix)/sum(full_a[j] for j in ix), cl, 1000, 11*s+sv)
            m = sum(a)/n; mlo, mhi = cboot(lambda ix: sum(a[j] for j in ix)/len(ix), cl, 1000, 13*s+sv)
            cr = 1e5*sum(cyc)/sum(raw); clo, chi = cboot(lambda ix: 1e5*sum(cyc[j] for j in ix)/sum(raw[j] for j in ix), cl, 1000, 17*s+sv)
            pm = sum(pre)/n; plo, phi = cboot(lambda ix: sum(pre[j] for j in ix)/len(ix), cl, 1000, 19*s+sv)
            tw = [raw[j]+pre[j] for j in range(n)]; twf = [full_raw[j]+full_pre[j] for j in range(n)]
            tr = sum(tw)/sum(twf); tlo, thi = cboot(lambda ix: sum(tw[j] for j in ix)/sum(twf[j] for j in ix), cl, 1000, 23*s+sv)
            cells["%d|%d" % (s, sv)] = dict(n=n, mean=round(m, 4), lo=round(mlo, 4), hi=round(mhi, 4), ratio=round(ratio, 4), rlo=round(rlo, 4), rhi=round(rhi, 4),
                cyc=round(cr, 2), clo=round(clo, 2), chi=round(chi, 2), pre=round(pm), plo=round(plo), phi=round(phi), twr=round(tr, 4), twlo=round(tlo, 4), twhi=round(thi, 4))
    out["cells"] = cells
    print(json.dumps(out, sort_keys=True, separators=(",", ":")))
if __name__ == "__main__": main()
