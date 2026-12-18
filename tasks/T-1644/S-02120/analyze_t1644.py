#!/usr/bin/env python3
"""T-1644 verifier + analysis (stdlib). curves.txt: id p a b r Px Py (16 certified general prime-order curves, 8 per size); inst.txt: line i = (curve id, planted k) for 400
instances (0-199: 40-bit, 200-399: 48-bit; 25 targets per curve). data.b64 = gzip+base64 text, rows 'DB idx adds escapes cap_restarts dps ok ev2 .. ev16' (idx = original instance index
0-199, 500-699; ok = 1: scalar recovered and equal to the planted k; ev<g> = cycle events at lag g, window L = 16)."""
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
J = 256; DBS = (8, 12); SIZES = (40, 48)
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
    inst = [tuple(map(int, l.split())) for l in open("inst.txt")]; assert len(inst) == 400
    for c in curves:
        p, a, b, r, P = c["p"], c["a"], c["b"], c["r"], c["P"]
        assert isprime(p) and isprime(r) and (4*a**3+27*b*b) % p != 0 and (P[1]**2-P[0]**3-a*P[0]-b) % p == 0 and (p+1-r)**2 <= 4*p and mul(r, P, a, p) is None
    for ci, k in inst:
        c = curves[ci]; assert 0 < k < c["r"]; Q = mul(k, c["P"], c["a"], c["p"]); assert Q is not None
    pos = {}
    for n, i in enumerate(list(range(0, 200))+list(range(500, 700))): pos[i] = n
    sq = [math.sqrt(curves[ci]["r"]) for ci, k in inst]
    D = {}; nrow = 0; nok = 0
    for l in gzip.decompress(base64.b64decode(open("data.b64").read())).decode().split("\n"):
        t = list(map(int, l.split())); D[(t[0], pos[t[1]])] = t[2:]; nrow += 1; nok += t[6]
    out = {"ok": True, "curves": len(curves), "instances": len(inst), "rows": nrow, "recovered": nok, "censored": nrow-nok}
    cells = {}; cis = {}
    # row: adds escapes capc dps ok ev2..ev16 ; ev_g at index 4+g-1 = 3+g
    for si, s in enumerate(SIZES):
        ids = list(range(si*200, (si+1)*200))
        cl = collections.defaultdict(list)
        for j, i in enumerate(ids): cl[inst[i][0]].append(j)
        cl = list(cl.values())
        for db in DBS:
            R = [D[(db, i)] for i in ids]; n = len(ids)
            adds = [r[0] for r in R]; tot = sum(adds)
            a = [R[j][0]/sq[ids[j]] for j in range(n)]
            m = sum(a)/n; lo, hi = cboot(lambda ix: sum(a[j] for j in ix)/len(ix), cl, 1000, 3*s+db)
            c = dict(n=n, curves=len(cl), cens=sum(1-r[4] for r in R), adds=tot, mean=round(m, 4), lo=round(lo, 4), hi=round(hi, 4),
                     trail_events_expected=2**db/(2*J), events_per_dp=round(sum(r[1] for r in R)/sum(r[3] for r in R), 4),
                     cap_per_solve=round(sum(r[2] for r in R)/n, 3))
            counts = {g: sum(r[3+g] for r in R) for g in range(2, 17)}
            c["counts"] = {str(g): counts[g] for g in counts if counts[g]}
            for k in (1, 2, 3, 4):
                g = 2*k; ev = [r[3+g] for r in R]; ncount = sum(ev)
                ck = ncount/tot*2*J**k
                lo, hi = cboot(lambda ix: sum(ev[j] for j in ix)/sum(adds[j] for j in ix)*2*J**k, cl, 500, 7*s+db+k)
                c["c%d" % k] = [round(ck, 4), round(lo, 4), round(hi, 4)]; c["n_c%d" % k] = ncount
                cis[(s, db, k)] = (lo, hi, ncount)
            cells["%d|%d" % (s, db)] = c
    for si, s in enumerate(SIZES):
        ids = list(range(si*200, (si+1)*200)); cl = collections.defaultdict(list)
        for j, i in enumerate(ids): cl[inst[i][0]].append(j)
        cl = list(cl.values())
        x12 = [D[(12, i)][0]/sq[i] for i in ids]; x8 = [D[(8, i)][0]/sq[i] for i in ids]
        lo, hi = cboot(lambda ix: sum(x12[j] for j in ix)/sum(x8[j] for j in ix), cl, 1000, 13*s)
        cells["%d|ratio_DB12_over_DB8" % s] = [round(sum(x12)/sum(x8), 4), round(lo, 4), round(hi, 4)]
    keys = [(s, db) for s in SIZES for db in DBS]
    overlap = {}
    for k in (1, 2, 3, 4):
        pairs = {}
        for x in range(4):
            for y in range(x+1, 4):
                a1 = cis[keys[x]+(k,)]; b1 = cis[keys[y]+(k,)]
                pairs["%d%d|%d%d" % (keys[x]+keys[y])] = (max(a1[0], b1[0]) <= min(a1[1], b1[1])) if (a1[2] >= 30 and b1[2] >= 30) else None
        few = [("%d|%d" % kk) for kk in keys if cis[kk+(k,)][2] < 30]
        tested = [v for v in pairs.values() if v is not None]
        overlap["c%d" % k] = dict(all_tested_pairs_overlap=(all(tested) if tested else None), pairs_tested=len(tested), pairs=pairs, cells_with_fewer_than_30_events=few)
    out["cells"] = cells; out["overlap"] = overlap
    print(json.dumps(out, sort_keys=True, separators=(",", ":")))
if __name__ == "__main__": main()
