#!/usr/bin/env python3
"""T-1616 verifier + analysis (stdlib). curves.txt: id p b r Px Py beta lam (40 certified prime-order j = 0 curves); inst.txt: line i = (curve id, planted k)
for 400 instances (0-199 44-bit, 200-399 48-bit; 20 curves per size, 10 targets each); data.b64 = gzip+base64 text, rows
'rule nj idx adds escapes cap_restarts ok ev2 ev3 ev4' (rule 1 = random different jump, rule 2 = index + 1 mod J; nj = log2 J; idx = original instance index 200-599;
ok = 1: scalar recovered and equal to the planted k; ev<g> = cycle events at lag g)."""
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
def cboot(f, cl, B, seed):
    rng = random.Random(seed); v = []
    for _ in range(B):
        ix = [j for c in (rng.randrange(len(cl)) for _ in cl) for j in cl[c]]
        v.append(f(ix))
    v.sort(); return v[int(.025*B)], v[int(.975*B)-1]
JS = (8, 10, 12)
def main():
    curves = []
    for l in open("curves.txt"):
        t = list(map(int, l.split())); curves.append(dict(p=t[1], b=t[2], r=t[3], P=(t[4], t[5]), beta=t[6], lam=t[7]))
    inst = [tuple(map(int, l.split())) for l in open("inst.txt")]; assert len(inst) == 400
    for c in curves:
        p, b, r, P = c["p"], c["b"], c["r"], c["P"]
        assert isprime(p) and isprime(r) and p % 12 == 7 and (P[1]**2-P[0]**3-b) % p == 0 and mul(r, P, p) is None
        assert pow(c["beta"], 3, p) == 1 and c["beta"] != 1 and (c["lam"]**2+c["lam"]+1) % r == 0 and mul(c["lam"], P, p) == (c["beta"]*P[0] % p, P[1])
    for ci, k in inst:
        c = curves[ci]; assert 0 < k < c["r"]; Q = mul(k, c["P"], c["p"]); assert Q is not None and (Q[1]**2-Q[0]**3-c["b"]) % c["p"] == 0
    sq = [math.sqrt(curves[ci]["r"]) for ci, k in inst]
    D = {}; nrow = 0; nok = 0
    for l in gzip.decompress(base64.b64decode(open("data.b64").read())).decode().split("\n"):
        t = list(map(int, l.split())); D[(t[0], t[1], t[2]-200)] = t[3:]; nrow += 1; nok += t[6]
    out = {"ok": True, "curves": len(curves), "instances": len(inst), "rows": nrow, "recovered": nok, "censored": nrow-nok}
    cells = {}
    for si, s in enumerate((44, 48)):
        ids = list(range(si*200, (si+1)*200))
        cl = collections.defaultdict(list)
        for j, i in enumerate(ids): cl[inst[i][0]].append(j)
        cl = list(cl.values())
        A = {}
        for e in (1, 2):
            for nj in JS: A[(e, nj)] = [D[(e, nj, i)][0]/sq[i] for i in ids]
        for e in (1, 2):
            for nj in JS:
                a = A[(e, nj)]; raw = [D[(e, nj, i)][0] for i in ids]; n = len(ids)
                c = dict(n=n, curves=len(cl), mean=round(sum(a)/n, 4), cens=sum(1-D[(e, nj, i)][3] for i in ids),
                         restarts_per_solve=round(sum(D[(e, nj, i)][2] for i in ids)/n, 2))
                lo, hi = cboot(lambda ix: sum(a[j] for j in ix)/len(ix), cl, 1000, 3*s+nj+e); c["lo"] = round(lo, 4); c["hi"] = round(hi, 4)
                for nb in JS:
                    if nb == nj: continue
                    base = A[(e, nb)]; r_ = sum(a)/sum(base)
                    lo, hi = cboot(lambda ix: sum(a[j] for j in ix)/sum(base[j] for j in ix), cl, 1000, 5*s+nj*7+nb+e)
                    c["ratio_J%d" % (2**nb)] = [round(r_, 4), round(lo, 4), round(hi, 4)]
                if e == 2:
                    base = A[(1, nj)]; r_ = sum(a)/sum(base)
                    lo, hi = cboot(lambda ix: sum(a[j] for j in ix)/sum(base[j] for j in ix), cl, 1000, 11*s+nj)
                    c["ratio_random_escape"] = [round(r_, 4), round(lo, 4), round(hi, 4)]
                for g in (2, 3, 4):
                    ev = [D[(e, nj, i)][4+g-2] for i in ids]
                    rate = 1e5*sum(ev)/sum(raw); lo, hi = cboot(lambda ix: 1e5*sum(ev[j] for j in ix)/sum(raw[j] for j in ix), cl, 300, 7*s+e+g+nj)
                    c["lag%d" % g] = [round(rate, 3), round(lo, 3), round(hi, 3)]
                cells["%d|%d|%d" % (s, e, 2**nj)] = c
    out["cells"] = cells
    print(json.dumps(out, sort_keys=True, separators=(",", ":")))
if __name__ == "__main__": main()
