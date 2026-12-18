#!/usr/bin/env python3
"""T-1609 verifier + analysis (stdlib). curves.txt: id p a b r Px Py; inst.txt: line i = (curve id, planted k) for 600 instances
(0-199 40-bit, 200-399 44-bit, 400-599 48-bit; 8 curves per size, 25 targets each); data.b64 = gzip+base64 text, rows
'rule idx adds escapes cap_restarts escape_restarts ok ev2 ev3 ev4' (rule 0 random different jump, 1 index+1, 2 restart from a fresh random point,
3 jump index + J/2; idx = original instance index 0-199, 250-449, 500-699; ok=1: scalar recovered and equal to the planted k; 0: stopped at the additions cap)."""
import math, random, gzip, base64, collections, json
RULES = (0, 1, 2, 3, 4); SIZES = (40, 44, 48)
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
def cboot(f, cl, B, seed):
    rng = random.Random(seed); v = []
    for _ in range(B):
        ix = [j for c in (rng.randrange(len(cl)) for _ in cl) for j in cl[c]]
        v.append(f(ix))
    v.sort(); return v[int(.025*B)], v[int(.975*B)-1]
def main():
    curves = []
    for l in open("curves.txt"):
        t = list(map(int, l.split())); curves.append(dict(p=t[1], a=t[2], b=t[3], r=t[4], P=(t[5], t[6])))
    inst = [tuple(map(int, l.split())) for l in open("inst.txt")]; assert len(inst) == 600
    for c in curves:
        p, a, b, r, P = c["p"], c["a"], c["b"], c["r"], c["P"]
        assert isprime(p) and isprime(r) and (4*a**3+27*b*b) % p != 0 and (P[1]**2-P[0]**3-a*P[0]-b) % p == 0 and (p+1-r)**2 <= 4*p and mul(r, P, a, p) is None
    for ci, k in inst:
        c = curves[ci]; assert 0 < k < c["r"]; Q = mul(k, c["P"], c["a"], c["p"]); assert Q is not None
    pos = {}
    for n, i in enumerate(list(range(0, 200))+list(range(250, 450))+list(range(500, 700))): pos[i] = n
    sq = [math.sqrt(curves[ci]["r"]) for ci, k in inst]
    cost = [3*math.ceil(math.log2(curves[ci]["r"])) for ci, k in inst]
    D = {}; nrow = 0; nok = 0
    for l in gzip.decompress(base64.b64decode(open("data.b64").read())).decode().split("\n"):
        t = list(map(int, l.split())); D[(t[0], pos[t[1]])] = t[2:]; nrow += 1; nok += t[6]
    out = {"ok": True, "curves": len(curves), "instances": len(inst), "rows": nrow, "recovered": nok, "censored": nrow-nok}
    cells = {}
    # row: adds escapes capc escrs ok ev2 ev3 ev4
    for si, s in enumerate(SIZES):
        ids = [i for i in range(si*200, (si+1)*200) if all((e, i) in D for e in RULES)]
        cl = collections.defaultdict(list)
        for j, i in enumerate(ids): cl[inst[i][0]].append(j)
        cl = list(cl.values()); n = len(ids)
        def ch(e, i): return D[(e, i)][0]+cost[i]*D[(e, i)][3]
        base = [D[(0, i)][0]/sq[i] for i in ids]; basec = [ch(0, i)/sq[i] for i in ids]
        for e in RULES:
            a = [D[(e, i)][0]/sq[i] for i in ids]; ac = [ch(e, i)/sq[i] for i in ids]; raw = [D[(e, i)][0] for i in ids]
            m = sum(a)/n; mlo, mhi = cboot(lambda ix: sum(a[j] for j in ix)/len(ix), cl, 1000, 3*s+e)
            ratio = sum(a)/sum(base); rlo, rhi = cboot(lambda ix: sum(a[j] for j in ix)/sum(base[j] for j in ix), cl, 1000, 5*s+e)
            ratioc = sum(ac)/sum(basec); clo, chi = cboot(lambda ix: sum(ac[j] for j in ix)/sum(basec[j] for j in ix), cl, 1000, 11*s+e)
            cens = sum(1-D[(e, i)][4] for i in ids)
            c = dict(n=n, mean=round(m, 4), lo=round(mlo, 4), hi=round(mhi, 4), ratio=round(ratio, 4), rlo=round(rlo, 4), rhi=round(rhi, 4),
                     meanc=round(sum(ac)/n, 4), ratioc=round(ratioc, 4), clo=round(clo, 4), chi=round(chi, 4), cens=cens,
                     cap_per_solve=round(sum(D[(e, i)][2] for i in ids)/max(1, n-cens), 2), restarts_per_solve=round(sum(D[(e, i)][3] for i in ids)/max(1, n-cens), 2))
            for g in (2, 3, 4):
                ev = [D[(e, i)][4+g-1] for i in ids]
                rate = 1e5*sum(ev)/sum(raw); lo, hi = cboot(lambda ix: 1e5*sum(ev[j] for j in ix)/sum(raw[j] for j in ix), cl, 300, 7*s+e+g)
                c["lag%d" % g] = [round(rate, 3), round(lo, 3), round(hi, 3)]
            cells["%d|%d" % (s, e)] = c
    out["cells"] = cells
    print(json.dumps(out, sort_keys=True, separators=(",", ":")))
if __name__ == "__main__": main()
