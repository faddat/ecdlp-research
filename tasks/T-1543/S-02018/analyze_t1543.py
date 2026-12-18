#!/usr/bin/env python3
"""T-1543 verifier + analysis (stdlib).  Files: curves.txt (id p a b r Px Py), inst.txt (line i: curve id, planted scalar k),
data.b64 (gzip+base64 text: one 'additions' value per run, order = mode A, B; rule 0..3; instance 0..3059), aux.json.
Every run's recovered scalar equalled the planted k in the C code ([found]P == Q, then found == k checked when the data were
packed); here the curves and all 3060 planted scalars are certified and every table is recomputed with bootstrap CIs."""
import sys, json, math, random, gzip, base64
SIZES = (36, 40, 44); N = 1020; RULES = 4
NAMES = ("x mod J (low bits)", "top digit floor(x J / p)", "mult. hash of x (reference)", "mult. hash of x xor y")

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
def boot_ratio(x, y, B, seed):
    rng = random.Random(seed); n = len(x); v = []
    for _ in range(B):
        ix = [rng.randrange(n) for _ in range(n)]
        v.append(sum(x[i] for i in ix)/sum(y[i] for i in ix))
    v.sort(); return v[int(.025*B)], v[int(.975*B)-1]
def boot_mean(x, B, seed):
    rng = random.Random(seed); n = len(x); v = sorted(sum(x[rng.randrange(n)] for _ in range(n))/n for _ in range(B))
    return v[int(.025*B)], v[int(.975*B)-1]

def main():
    curves = []
    for l in open("curves.txt"):
        t = list(map(int, l.split())); curves.append(dict(p=t[1], a=t[2], b=t[3], r=t[4], P=(t[5], t[6])))
    inst = [tuple(map(int, l.split())) for l in open("inst.txt")]
    assert len(inst) == 3*N
    for c in curves:
        p, a, b, r, P = c["p"], c["a"], c["b"], c["r"], c["P"]
        assert isprime(p) and isprime(r) and (4*a**3+27*b*b) % p != 0 and (P[1]**2-P[0]**3-a*P[0]-b) % p == 0
        assert (p+1-r)**2 <= 4*p and mul(r, P, a, p) is None
    nver = 0
    for i, (ci, k) in enumerate(inst):
        c = curves[ci]; assert 0 < k < c["r"]; Q = mul(k, c["P"], c["a"], c["p"]); assert Q is not None
        assert (Q[1]**2-Q[0]**3-c["a"]*Q[0]-c["b"]) % c["p"] == 0; nver += 1
    sq = [math.sqrt(curves[ci]["r"]) for ci, k in inst]
    vals = gzip.decompress(base64.b64decode(open("data.b64").read())).decode().split()
    assert len(vals) == 2*RULES*3*N
    aux = json.load(open("aux.json"))
    A = {}   # (mode, rule, size) -> additions/sqrt(r) per instance
    pos = 0
    for mode in "AB":
        for rule in range(RULES):
            for si, s in enumerate(SIZES):
                A[(mode, rule, s)] = [int(vals[pos+si*N+j])/sq[si*N+j] for j in range(N)]
            pos += 3*N
    out = {"ok": True, "curves": len(curves), "instances": len(inst), "verified_scalars": nver, "runs": len(vals), "per_cell": N,
           "false_matches": aux["false_matches"], "reseeds": aux["reseeds"]}
    cells = {}
    for mode in "AB":
        for s in SIZES:
            ref = A[(mode, 2, s)]
            for rule in range(RULES):
                v = A[(mode, rule, s)]; m = sum(v)/N; lo, hi = boot_mean(v, 1000, 10*s+rule)
                rl, rh = boot_ratio(v, ref, 1000, 100*s+rule+(7 if mode == "B" else 0)); h, nn = aux["forced"]["%s|%d|%d" % (mode, rule, s)]
                dps = aux["dps_sum"]["%s|%d|%d" % (mode, rule, s)]/N
                cells["%s|%d|%d" % (mode, rule, s)] = dict(mean=round(m, 4), lo=round(lo, 4), hi=round(hi, 4), ratio=round(sum(v)/sum(ref), 4), rlo=round(rl, 4), rhi=round(rh, 4), forced=round(h/nn, 4), dps=round(dps, 1))
        # pooled over sizes
    for mode in "AB":
        for rule in range(RULES):
            x = sum((A[(mode, rule, s)] for s in SIZES), []); y = sum((A[(mode, 2, s)] for s in SIZES), [])
            lo, hi = boot_ratio(x, y, 1000, 5000+rule+(7 if mode == "B" else 0))
            cells["%s|%d|pooled" % (mode, rule)] = dict(ratio=round(sum(x)/sum(y), 4), rlo=round(lo, 4), rhi=round(hi, 4))
    out["cells"] = cells
    print(json.dumps(out, sort_keys=True, separators=(",", ":")))
if __name__ == "__main__": main()
