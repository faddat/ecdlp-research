#!/usr/bin/env python3
"""T-1623 verifier + analysis (stdlib). curves.txt: id p b r Px Py beta lam; inst.txt: line i = (curve id, planted k) for 600 instances (0-199 40-bit,
200-399 44-bit, 400-599 48-bit); data.b64 = gzip+base64 text, rows 'rule idx adds escapes cap_restarts ok ev2 ev3 ev4' (rule 1 = random different jump, rule 2 = index + 1 mod J;
ok = 1: scalar recovered and equal to the planted k; 0: run stopped at the additions cap; ev<g> = cycle events at lag g)."""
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
def size_of(i): return 40 if i < 200 else (44 if i < 400 else 48)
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
    inst = [tuple(map(int, l.split())) for l in open("inst.txt")]; assert len(inst) == 600
    for c in curves:
        p, b, r, P = c["p"], c["b"], c["r"], c["P"]
        assert isprime(p) and isprime(r) and p % 12 == 7 and (P[1]**2-P[0]**3-b) % p == 0 and mul(r, P, p) is None
        assert pow(c["beta"], 3, p) == 1 and c["beta"] != 1 and (c["lam"]**2+c["lam"]+1) % r == 0 and mul(c["lam"], P, p) == (c["beta"]*P[0] % p, P[1])
    for ci, k in inst:
        c = curves[ci]; assert 0 < k < c["r"]; Q = mul(k, c["P"], c["p"]); assert Q is not None and (Q[1]**2-Q[0]**3-c["b"]) % c["p"] == 0
    sq = [math.sqrt(curves[ci]["r"]/6.0) for ci, k in inst]
    D = {}; nrow = 0; nok = 0
    for l in gzip.decompress(base64.b64decode(open("data.b64").read())).decode().split("\n"):
        t = list(map(int, l.split())); D[(t[0], t[1])] = t[2:]; nrow += 1; nok += t[5]
    out = {"ok": True, "curves": len(curves), "instances": len(inst), "rows": nrow, "recovered": nok, "censored": nrow-nok}
    cells = {}
    for s in (40, 44, 48):
        ids = [i for i in range(600) if size_of(i) == s and (1, i) in D and (2, i) in D]
        cl = collections.defaultdict(list)
        for j, i in enumerate(ids): cl[inst[i][0]].append(j)
        cl = list(cl.values()); n = len(ids)
        base = [D[(1, i)][0]/sq[i] for i in ids]
        for e in (1, 2):
            a = [D[(e, i)][0]/sq[i] for i in ids]; raw = [D[(e, i)][0] for i in ids]
            m = sum(a)/n; mlo, mhi = cboot(lambda ix: sum(a[j] for j in ix)/len(ix), cl, 1000, 3*s+e)
            ratio = sum(a)/sum(base); rlo, rhi = cboot(lambda ix: sum(a[j] for j in ix)/sum(base[j] for j in ix), cl, 1000, 5*s+e)
            cens = sum(1-D[(e, i)][3] for i in ids)
            capv = [D[(e, i)][2] for i in ids]
            capm = sum(capv)/max(1, n-cens)
            caplo, caphi = cboot(lambda ix: sum(capv[j] for j in ix)/len(ix), cl, 1000, 11*s+e)
            c = dict(n=n, curves=len(cl), mean=round(m, 4), lo=round(mlo, 4), hi=round(mhi, 4), ratio=round(ratio, 4), rlo=round(rlo, 4), rhi=round(rhi, 4), cens=cens,
                     cap_per_solve=round(capm, 2), cap_lo=round(caplo, 4), cap_hi=round(caphi, 4), esc_per_1e5=round(1e5*sum(D[(e, i)][1] for i in ids)/sum(raw), 2))
            for g in (2, 3, 4):
                ev = [D[(e, i)][2+g] for i in ids]
                rate = 1e5*sum(ev)/sum(raw); lo, hi = cboot(lambda ix: 1e5*sum(ev[j] for j in ix)/sum(raw[j] for j in ix), cl, 300, 7*s+e+g)
                c["lag%d" % g] = [round(rate, 3), round(lo, 3), round(hi, 3)]
            cells["%d|%d" % (s, e)] = c
    out["cells"] = cells
    print(json.dumps(out, sort_keys=True, separators=(",", ":")))
if __name__ == "__main__": main()
