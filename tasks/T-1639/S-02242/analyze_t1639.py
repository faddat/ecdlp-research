#!/usr/bin/env python3
"""T-1639 verifier + analysis (stdlib). curves.txt: id p a b r Px Py (24 certified general prime-order curves); inst.txt: line i = (curve id, planted k) for the
600 instances (0-199 40-bit, 200-399 44-bit, 400-599 48-bit; 8 curves per size, 25 targets each). data.b64 = gzip+base64 text, rows 'NJL idx adds ev2 ev3 ev4... ' see below;
data_t1596.b64 = the random-escape runs of T-1596 on the same instances (rows 'NJL idx adds lag2 lag3 lag4 cap_restarts ok').
New rows (index + 1 escape): 'NJL idx adds escapes cap_restarts ok ev2 ev3 ev4'. idx = original instance index 0-199, 250-449, 500-699; ok = 1: scalar recovered and
equal to the planted k; 0: run stopped at the 30 sqrt(r) additions cap."""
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
def cboot(f, cl, B, seed):
    rng = random.Random(seed); v = []
    for _ in range(B):
        ix = [j for c in (rng.randrange(len(cl)) for _ in cl) for j in cl[c]]
        v.append(f(ix))
    v.sort(); return v[int(.025*B)], v[int(.975*B)-1]
def load(fn):
    return gzip.decompress(base64.b64decode(open(fn).read())).decode().split("\n")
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
    N = {}; O = {}; nrow = 0; nok = 0
    for l in load("data.b64"):
        t = list(map(int, l.split())); N[(t[0], pos[t[1]])] = t[2:]; nrow += 1; nok += t[5]
        if t[5]: assert t[9] == inst[pos[t[1]]][1]   # recovered scalar equals the planted scalar, hence [k]P == Q for the planted Q
    for l in load("data_t1596.b64"):
        t = list(map(int, l.split())); O[(t[0], pos[t[1]])] = t[2:]
    out = {"ok": True, "curves": len(curves), "instances": len(inst), "rows": nrow, "recovered": nok, "censored": nrow-nok}
    cells = {}
    for si, s in enumerate(SIZES):
        for nj in JS:
            ids = [i for i in range(si*200, (si+1)*200) if (nj, i) in N]
            if not ids: continue
            cl = collections.defaultdict(list)
            for j, i in enumerate(ids): cl[inst[i][0]].append(j)
            cl = list(cl.values()); n = len(ids)
            a = [N[(nj, i)][0]/sq[i] for i in ids]; raw = [N[(nj, i)][0] for i in ids]
            m = sum(a)/n; mlo, mhi = cboot(lambda ix: sum(a[j] for j in ix)/len(ix), cl, 1000, 3*s+nj)
            cens = sum(1-N[(nj, i)][3] for i in ids)
            c = dict(n=n, mean=round(m, 4), lo=round(mlo, 4), hi=round(mhi, 4), cens=cens,
                     cap_per_solve=round(sum(N[(nj, i)][2] for i in ids)/max(1, n-cens), 2))
            capv = [N[(nj, i)][2] for i in ids]
            clo, chi = cboot(lambda ix: sum(capv[j] for j in ix)/len(ix), cl, 300, 11*s+nj)
            c["cap_per_run_ci"] = [round(clo, 2), round(chi, 2)]
            oi = [j for j, i in enumerate(ids) if (nj, i) in O]
            if oi:
                o = [O[(nj, ids[j])][0]/sq[ids[j]] for j in oi]
                ocens = sum(1-O[(nj, ids[j])][5] for j in oi)
                cl2 = collections.defaultdict(list)
                for q, j in enumerate(oi): cl2[inst[ids[j]][0]].append(q)
                cl2 = list(cl2.values()); aa = [a[j] for j in oi]
                r_ = sum(aa)/sum(o); lo, hi = cboot(lambda ix: sum(aa[j] for j in ix)/sum(o[j] for j in ix), cl2, 1000, 5*s+nj)
                c["random_mean"] = round(sum(o)/len(o), 4); c["random_cens"] = ocens; c["random_n"] = len(oi)
                c["ratio_random"] = [round(r_, 4), round(lo, 4), round(hi, 4)]
            for g in (2, 3, 4):
                ev = [N[(nj, i)][5+g-2+1-1] for i in ids] if False else [N[(nj, i)][2+g] for i in ids]
                rate = 1e5*sum(ev)/sum(raw); lo, hi = cboot(lambda ix: 1e5*sum(ev[j] for j in ix)/sum(raw[j] for j in ix), cl, 300, 7*s+nj+g)
                c["lag%d" % g] = [round(rate, 3), round(lo, 3), round(hi, 3)]
            cells["%d|%d" % (s, 2**nj)] = c
    out["cells"] = cells
    print(json.dumps(out, sort_keys=True, separators=(",", ":")))
if __name__ == "__main__": main()
