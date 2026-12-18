#!/usr/bin/env python3
"""T-1565 verifier + analysis (stdlib). curves.txt: id p b r Px Py beta lam; inst.txt: line i = (curve id, planted k); data.b64 = gzip+base64 text,
one row per run: 'NJ L idx additions escapes cap_restarts dps msec found_flag lag2 .. lag12' (found_flag 1 = scalar recovered and equal to the planted k,
0 = run stopped by the 60 sqrt(r) additions cap). Every recovered scalar was verified in C ([found]P == Q) and again against the planted k at packing."""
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
def bci(f, n, B, seed):
    rng = random.Random(seed); v = sorted(f([rng.randrange(n) for _ in range(n)]) for _ in range(B)); return v[int(.025*B)], v[int(.975*B)-1]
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
    sq = [math.sqrt(curves[ci]["r"]) for ci, k in inst]
    R = collections.defaultdict(dict)   # (NJ, L) -> idx -> row
    nrow = 0; nfound = 0
    for l in gzip.decompress(base64.b64decode(open("data.b64").read())).decode().split("\n"):
        t = list(map(int, l.split())); nj, L, idx = t[0], t[1], t[2]
        R[(nj, L)][idx] = dict(adds=t[3], esc=t[4], resc=t[5], dps=t[6], ms=t[7], ok=t[8], lag=t[9:20]); nrow += 1; nfound += t[8]
    out = {"ok": True, "curves": len(curves), "instances": len(inst), "rows": nrow, "recovered": nfound, "censored": nrow-nfound}
    cells = {}
    for si, s in enumerate(SIZES):
        ids = [i for i in range(600) if size_of(i) == s]
        base = R[(256, 12)]
        for L in LS:
            X = R[(256, L)]; ii = [i for i in ids if i in X and i in base]
            a = [X[i]["adds"]/sq[i] for i in ii]; u = [base[i]["adds"]/sq[i] for i in ii]; n = len(ii)
            ratio = sum(a)/sum(u); rlo, rhi = bci(lambda ix: sum(a[j] for j in ix)/sum(u[j] for j in ix), n, 2000, 17*s+L)
            m = sum(a)/n; lo, hi = bci(lambda ix: sum(a[j] for j in ix)/len(ix), n, 1000, 3*s+L)
            resc = [X[i]["resc"] for i in ii]; esc = [X[i]["esc"] for i in ii]
            rl, rh = bci(lambda ix: sum(resc[j] for j in ix)/len(ix), n, 1000, 5*s+L)
            tot_ad = sum(X[i]["adds"] for i in ii)
            lag = [sum(X[i]["lag"][g-2] for i in ii) for g in range(2, 13)]
            cells["%d|%d" % (s, L)] = dict(n=n, cens=sum(1-X[i]["ok"] for i in ii), mean=round(m, 4), lo=round(lo, 4), hi=round(hi, 4), ratio=round(ratio, 4), rlo=round(rlo, 4), rhi=round(rhi, 4),
                resc=round(sum(resc)/n, 2), resc_lo=round(rl, 2), resc_hi=round(rh, 2), esc=round(sum(esc)/n, 1), esc_per_1e5=round(1e5*sum(esc)/tot_ad, 2),
                lag=lag, nsstep=round(1e6*sum(X[i]["ms"] for i in ii)/tot_ad, 1))
    out["cells"] = cells
    spec = {}
    for nj in (32, 64, 256):
        for L in (12,):
            X = R.get((nj, L), {})
            if not X: continue
            for s in (40, 44, 48) if nj == 256 else (40, 44):
                ii = [i for i in X if size_of(i) == s]; tot = sum(X[i]["adds"] for i in ii)
                spec["%d|%d" % (nj, s)] = dict(n=len(ii), adds=tot, lag=[sum(X[i]["lag"][g-2] for i in ii) for g in range(2, 13)], cens=sum(1-X[i]["ok"] for i in ii))
        X4 = R.get((nj, 4), {})
        if X4:
            for s in (40, 44):
                ii = [i for i in X4 if size_of(i) == s]; X12 = R[(nj, 12)]; jj = [i for i in ii if i in X12]
                a = [X4[i]["adds"]/sq[i] for i in jj]; u = [X12[i]["adds"]/sq[i] for i in jj]
                lo, hi = bci(lambda ix: sum(a[j] for j in ix)/sum(u[j] for j in ix), len(jj), 1000, 1000*nj+s)
                spec["%d|%d|L4_over_L12" % (nj, s)] = [round(sum(a)/sum(u), 4), round(lo, 4), round(hi, 4)]
    out["spectrum"] = spec
    print(json.dumps(out, sort_keys=True, separators=(",", ":")))
if __name__ == "__main__": main()
