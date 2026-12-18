#!/usr/bin/env python3
"""T-1552 verifier + analysis (stdlib). curves.txt: id p a b r Px Py; inst.txt: line i = (curve id, planted k); data.b64 = gzip+base64 text,
one line per run 'additions dps cap_reseeds repeated_dp precompute_ops' in the order s in (8,12,16,20,24,full), instance 0..599
(instances 0-1019 are 40-bit, 1020-2039 are 44-bit). Every run's recovered scalar equalled the planted k (checked in C and again at packing)."""
import json, math, random, gzip, base64
SV = (8, 12, 16, 20, 24, 0); SIZES = (40, 44); N = 1020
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
def bci(f, n, B, seed, cl=None):
    rng = random.Random(seed); v = []
    for _ in range(B):
        if cl is None: ix = [rng.randrange(n) for _ in range(n)]
        else:
            cs = [rng.randrange(len(cl)) for _ in range(len(cl))]; ix = [i for c in cs for i in cl[c]]
        v.append(f(ix))
    v.sort(); return v[int(.025*B)], v[int(.975*B)-1]
def main():
    curves = []
    for l in open("curves.txt"):
        t = list(map(int, l.split())); curves.append(dict(p=t[1], a=t[2], b=t[3], r=t[4], P=(t[5], t[6])))
    inst = [tuple(map(int, l.split())) for l in open("inst.txt")]; assert len(inst) == 2*N
    for c in curves:
        p, a, b, r, P = c["p"], c["a"], c["b"], c["r"], c["P"]
        assert isprime(p) and isprime(r) and (4*a**3+27*b*b) % p != 0 and (P[1]**2-P[0]**3-a*P[0]-b) % p == 0 and (p+1-r)**2 <= 4*p and mul(r, P, a, p) is None
    for ci, k in inst:
        c = curves[ci]; assert 0 < k < c["r"]; Q = mul(k, c["P"], c["a"], c["p"]); assert Q is not None
    sq = [math.sqrt(curves[ci]["r"]) for ci, k in inst]
    rows = [list(map(int, l.split())) for l in gzip.decompress(base64.b64decode(open("data.b64").read())).decode().split("\n")]
    assert len(rows) == len(SV)*2*N
    out = {"ok": True, "curves": len(curves), "instances": len(inst), "verified_scalars": len(inst), "runs": len(rows), "per_cell": N,
           "cap_reseeds_total": sum(r[2] for r in rows), "repeated_dp_total": sum(r[3] for r in rows)}
    cells = {}
    for si, s in enumerate(SIZES):
        sl = slice(si*N, (si+1)*N)
        cl = {}
        for j, (ci, k) in enumerate(inst[sl]): cl.setdefault(ci, []).append(j)
        clv = list(cl.values())
        def col(sv, c, norm=False):
            k = SV.index(sv); base = k*2*N + si*N; return [rows[base+j][c]/(sq[si*N+j] if norm else 1) for j in range(N)]
        full = col(0, 0, True); fullpre = col(0, 4)
        for sv in SV:
            a = col(sv, 0, True); pre = col(sv, 4); res = col(sv, 2); rep = col(sv, 3)
            m = sum(a)/N; lo, hi = bci(lambda ix: sum(a[i] for i in ix)/len(ix), N, 1000, 10*si+sv)
            ratio = sum(a)/sum(full); rlo, rhi = bci(lambda ix: sum(a[i] for i in ix)/sum(full[i] for i in ix), N, 2000, 100*si+sv+1)
            clo, chi = bci(lambda ix: sum(a[i] for i in ix)/sum(full[i] for i in ix), N, 1000, 7*si+sv+3, cl=clv)
            pm = sum(pre)/N; plo, phi = bci(lambda ix: sum(pre[i] for i in ix)/len(ix), N, 1000, 5*si+sv+2)
            # total work = additions (mean raw) + precompute ops
            raw = col(sv, 0); rawfull = col(0, 0)
            tw = [raw[i]+pre[i] for i in range(N)]; twf = [rawfull[i]+fullpre[i] for i in range(N)]
            tr = sum(tw)/sum(twf); tlo, thi = bci(lambda ix: sum(tw[i] for i in ix)/sum(twf[i] for i in ix), N, 1000, 11*si+sv+4)
            cells["%d|%d" % (s, sv)] = dict(mean=round(m, 4), lo=round(lo, 4), hi=round(hi, 4), ratio=round(ratio, 4), rlo=round(rlo, 4), rhi=round(rhi, 4),
                clo=round(clo, 4), chi=round(chi, 4), pre=round(pm, 1), plo=round(plo, 1), phi=round(phi, 1), cap=sum(res), rep=sum(rep),
                twr=round(tr, 4), twlo=round(tlo, 4), twhi=round(thi, 4), dps=round(sum(col(sv, 1))/N, 1))
    out["cells"] = cells
    print(json.dumps(out, sort_keys=True, separators=(",", ":")))
if __name__ == "__main__": main()
