#!/usr/bin/env python3
"""T-1533 analysis + verifier (stdlib only). Reads inst_sel.txt (curves/points) and results.txt; certifies every curve and
every recovered scalar ([found]P == Q), then builds all tables with bootstrap CIs. Usage: python3 analyze_t1533.py [--full]"""
import sys, json, math, random
GX = (8, 20, 64, 256, 1024, 4096)
SIZES = (40, 44, 48)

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

def load():
    inst = {}
    for l in open("inst_sel.txt"):
        t = l.split(); inst[int(t[0])] = dict(p=int(t[1]), b=int(t[2]), r=int(t[3]), P=(int(t[4]), int(t[5])), Q=(int(t[6]), int(t[7])), beta=int(t[8]), lam=int(t[9]))
    rows = []
    for l in open("results.txt"):
        t = l.split(); rows.append(dict(idx=int(t[0]), J=int(t[2]), DB=int(t[4]), r=int(t[5]), adds=int(t[6]), esc=int(t[7]), resc=int(t[8]), dps=int(t[9]), bad=int(t[10]), secs=float(t[11]), found=int(t[12])))
    return inst, rows
def bits_of(i): return 40 if i < 200 else (44 if i < 400 else 48)
def boot(f, n, B=2000, seed=1):
    rng = random.Random(seed); v = sorted(f([rng.randrange(n) for _ in range(n)]) for _ in range(B)); return (v[int(.025*B)], v[int(.975*B)-1])

def main():
    inst, rows = load()
    ids = sorted(inst); assert len(ids) == 300 and len(rows) == 300*len(GX)
    nver = 0
    for i in ids:
        c = inst[i]; p, b, r = c["p"], c["b"], c["r"]
        assert isprime(p) and isprime(r) and p % 12 == 7 and (c["P"][1]**2-c["P"][0]**3-b) % p == 0 and mul(r, c["P"], p) is None
        assert (c["Q"][1]**2-c["Q"][0]**3-b) % p == 0
    for x in rows:
        c = inst[x["idx"]]; assert x["found"] >= 0 and x["bad"] == 0 and x["r"] == c["r"]
        assert mul(x["found"], c["P"], c["p"]) == c["Q"]; nver += 1
    # arrays a[size][J] = per-instance additions / sqrt(r)
    A = {s: {J: [] for J in GX} for s in SIZES}; S = {s: {J: [] for J in GX} for s in SIZES}
    byk = {(x["idx"], x["J"]): x for x in rows}
    for s in SIZES:
        for i in [i for i in ids if bits_of(i) == s]:
            for J in GX:
                x = byk[(i, J)]; A[s][J].append(x["adds"]/math.sqrt(x["r"])); S[s][J].append(x["secs"])
    SQ = {s_: [math.sqrt(inst[i]["r"]) for i in ids if bits_of(i) == s_] for s_ in SIZES}
    out = {"ok": True, "curves": len(ids), "verified_scalars": nver, "n_per_cell": 100}
    mean = lambda v: sum(v)/len(v)
    tab = {}
    for s in SIZES:
        n = len(A[s][GX[0]])
        for J in GX:
            v = A[s][J]; lo, hi = boot(lambda ix: mean([v[i] for i in ix]), n, seed=s*10+J)
            tab["%d|%d" % (s, J)] = dict(mean=round(mean(v), 4), lo=round(lo, 4), hi=round(hi, 4), nsstep=round(1e9*sum(S[s][J])/sum(byk[(i, J)]["adds"] for i in ids if bits_of(i) == s), 1))
    out["table"] = tab
    # ratio J=20 / J=4096 per size (ratio of means, bootstrap over instances), Bonferroni 3 sizes -> report 95% and 98.33%
    ratios = {}
    for s in SIZES:
        n = 100; a = A[s][20]; c = A[s][4096]
        f = lambda ix: sum(a[i] for i in ix)/sum(c[i] for i in ix)
        r0 = sum(a)/sum(c); lo, hi = boot(f, n, B=4000, seed=700+s)
        rng = random.Random(900+s); v = sorted(f([rng.randrange(n) for _ in range(n)]) for _ in range(4000))
        ratios[s] = dict(ratio=round(r0, 4), lo=round(lo, 4), hi=round(hi, 4), lo_b=round(v[int(.0083*4000)], 4), hi_b=round(v[int(.9917*4000)-1], 4))
    # pooled over sizes (per-instance additions/sqrt r), index resample within size
    def fpool(ixs):
        num = 0; den = 0
        for s, ix in zip(SIZES, ixs): num += sum(A[s][20][i] for i in ix); den += sum(A[s][4096][i] for i in ix)
        return num/den
    rng = random.Random(77); v = sorted(fpool([[rng.randrange(100) for _ in range(100)] for _ in SIZES]) for _ in range(4000))
    out["pooled"] = dict(ratio=round(fpool([range(100)]*3), 4), lo=round(v[100], 4), hi=round(v[3899], 4))
    out["ratio_20_4096"] = ratios
    # all J versus J=4096 and best-J analysis (per size): ratio of means vs J=4096 with CI; equivalence to 5% band
    allr = {}
    for s in SIZES:
        for J in GX:
            a = A[s][J]; c = A[s][4096]; f = lambda ix: sum(a[i] for i in ix)/sum(c[i] for i in ix)
            lo, hi = boot(f, 100, B=2000, seed=s+J); allr["%d|%d" % (s, J)] = [round(sum(a)/sum(c), 3), round(lo, 3), round(hi, 3)]
    out["ratio_vs_4096"] = allr
    # J* estimands. (a) raw additions argmin with bootstrap probability; (b) total work = additions + precompute (J*(3 bits+1) ops)
    jstar = {}
    for s in SIZES:
        cst = 3*s+1
        for name, extra in (("adds", 0), ("work", cst)):
            cnt = {J: 0 for J in GX}; rng = random.Random(4000+s+extra)
            for _ in range(2000):
                ix = [rng.randrange(100) for _ in range(100)]
                best = min(GX, key=lambda J: sum(A[s][J][i] for i in ix)/100 + extra*J/(sum(SQ[s][i] for i in ix)/100))
                cnt[best] += 1
            pt = min(GX, key=lambda J: mean(A[s][J]) + extra*J/mean(SQ[s]))
            jstar["%s|%d" % (name, s)] = dict(argmin=pt, prob={J: cnt[J]/2000 for J in GX})
    out["jstar"] = jstar
    # one-octave test: probability that max/min of bootstrap argmins across sizes <= 2 (adds-only, work incl. precompute)
    for name, extra in (("adds", False), ("work", True)):
        ok = 0; rng = random.Random(555 if not extra else 556)
        for _ in range(2000):
            bs = []
            for s in SIZES:
                ix = [rng.randrange(100) for _ in range(100)]; cst = (3*s+1) if extra else 0
                bs.append(min(GX, key=lambda J: sum(A[s][J][i] for i in ix)/100 + cst*J/(sum(SQ[s][i] for i in ix)/100)))
            ok += (max(bs) == min(bs))   # neighbouring grid points differ by a factor 2.5-4 > 2, so 'within one octave' means the same grid point
        out["same_jstar_prob_"+name] = ok/2000
    print(json.dumps(out, sort_keys=True))
if __name__ == "__main__": main()
