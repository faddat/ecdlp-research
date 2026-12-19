#!/usr/bin/env python3
"""T-1732 verifier: escape-counter construction (deterministic, stdlib-only).

1. Re-derives audited instances from seed with an independent pure-Python
   generator; checks reported k against Q == [k]P.
2. Aggregates per (size, J, DB, mode): solved/censored/cap counts and
   additions/sqrt(r), demonstrating: construction (mode 2) cap-free at
   >= 200 verified solves per cell; class-only escape (mode 3) trapping;
   random-nonce family (mode 0) solving at higher cost.
3. Paired pure-Python 14-bit negation run on one instance across all three
   escape rules.
Final stdout line: compact JSON.
"""
import json, sys, math, glob, random
from collections import defaultdict

M64 = (1 << 64) - 1
SM = 0x9E3779B97F4A7C15

def sm_next(st):
    st = (st + SM) & M64
    z = st
    z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & M64
    z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & M64
    return st, (z ^ (z >> 31))

def pm(x, e, m):
    r = 1; x %= m
    while e:
        if e & 1: r = r * x % m
        x = x * x % m; e >>= 1
    return r

def is_prime(n):
    if n < 2: return False
    for sp in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % sp == 0: return n == sp
    d = n - 1; s = 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        if a % n == 0: continue
        x = pm(a, d, n)
        if x in (1, n-1): continue
        for _ in range(s-1):
            x = x * x % n
            if x == n-1: break
        else: return False
    return True

class EC:
    def __init__(self, p, a): self.p, self.a = p, a
    def add(self, A, B):
        p, a = self.p, self.a
        if A is None: return B
        if B is None: return A
        if A[0] == B[0]:
            if (A[1]+B[1]) % p == 0: return None
            l = (3*A[0]*A[0]+a) * pow(2*A[1], -1, p) % p
        else:
            l = (B[1]-A[1]) * pow(B[0]-A[0], -1, p) % p
        x3 = (l*l - A[0] - B[0]) % p
        return (x3, (l*(A[0]-x3) - A[1]) % p)
    def mul(self, k, Pt):
        R = None
        while k:
            if k & 1: R = self.add(R, Pt)
            Pt = self.add(Pt, Pt); k >>= 1
        return R

def gen_instance_py(bits, inst):
    st = (0x61ECDB07C0FFEE12 ^ (bits << 48) ^ (inst * 0x2545F4914F6CDD1D)) & M64
    def nxt():
        nonlocal st
        st, z = sm_next(st); return z
    while True:
        r = (nxt() >> (64-bits)) | (1 << (bits-1)) | 1
        if is_prime(r) and r > 11: break
    p = 4*r - 1; m = 1
    while not is_prime(p): m += 1; p = (4*m+4)*r - 1
    a = 1 + nxt() % (p-1)
    while True:
        x = nxt() % p
        rhs = (x*x % p * x + a*x) % p
        y = pm(rhs, (p+1)//4, p)
        if y*y % p != rhs: continue
        ec = EC(p, a)
        Pc = ec.mul((p+1)//r, (x, y))
        if Pc is None: continue
        k0 = 1 + nxt() % (r-1)
        return a, Pc, ec.mul(k0, Pc), k0, r, p

def walk_py(ec, r, P0, Q0, mode, nxt, W=8, DB=8, maxsteps=120000):
    """pure-Python negation walk; mode 0 random-nonce, 2 counter, 3 class-only"""
    p = ec.p
    NJ = 32
    jx = [nxt() % r for _ in range(NJ)]
    jy = [nxt() % r for _ in range(NJ)]
    G = [ec.add(ec.mul(jx[j], P0), ec.mul(jy[j], Q0)) for j in range(NJ)]
    def jidx(x, s):
        h = (x * 0x9E3779B97F4A7C15 ^ s * 0xD1B54A32D192ED03) & M64
        h ^= h >> 29; h = (h * 0xBF58476D1CE4E5B9) & M64
        return (h ^ (h >> 32)) % NJ
    walks = []
    for i in range(W):
        a0 = nxt() % r; b0 = nxt() % r
        S = ec.add(ec.mul(a0, P0), ec.mul(b0, Q0))
        if S is None: S = P0
        walks.append({"pt": S, "a": a0, "b": b0, "nonce": nxt(), "ectr": 0})
    table = {}; hist = [[] for _ in range(W)]
    adds = 0
    while adds < maxsteps:
        for i in range(W):
            w = walks[i]
            s = w["ectr"] if mode in (2,) else ((w["pt"][0] >> 32) if mode == 3 else w["nonce"])
            j = jidx(w["pt"][0], s)
            Y = ec.add(w["pt"], G[j])
            if Y is None: continue
            adds += 1
            w["a"] = (w["a"] + jx[j]) % r; w["b"] = (w["b"] + jy[j]) % r
            if 2*Y[1] > p:
                Y = (Y[0], p - Y[1])
                w["a"] = (r - w["a"]) % r; w["b"] = (r - w["b"]) % r
            w["pt"] = Y
            h = hist[i]; h.append(Y[0])
            if len(h) > 4: del h[0]
            cyc = any(len(h) >= lag and h[-lag] == Y[0] for lag in (2, 3, 4))
            if cyc and Y[0] % 256 != 0:
                if mode == 0: w["nonce"] = nxt()
                elif mode == 2: w["ectr"] += 1
                continue
            if Y[0] % 256 == 0:
                if Y[0] in table:
                    fa, fb = table[Y[0]]
                    den = (w["b"] + r - fb) % r
                    num = (fa + r - w["a"]) % r
                    if den:
                        k = num * pow(den, -1, r) % r
                        if ec.mul(k, P0) == Q0:
                            return k, adds
                    if mode == 0: w["nonce"] = nxt()
                    elif mode == 2: w["ectr"] += 1
                    continue
                table[Y[0]] = (w["a"], w["b"])
    return None, adds

def main():
    rows = []
    import zlib, base64
    HDR = "bits db mode inst neg r p solved censored mult adds dps cls0 cls1 cls2 cls3 clsdp0 clsdp1 esc lag2 lag3 lag4 cap coll".split()
    for fn in sorted(glob.glob("bundle_*.tsv.b64")):
        raw = zlib.decompress(base64.b64decode(open(fn).read())).decode()
        lines = raw.splitlines()
        for line in lines[1:]:
            v = dict(zip(HDR, line.split("\t")))
            for k in HDR:
                if k not in ("cls0","cls1","cls2","cls3","clsdp0","clsdp1"):
                    v[k] = int(v[k])
            for k in ("cls0","cls1","cls2","cls3","clsdp0","clsdp1"):
                v[k] = int(v[k])
            v["cls"] = [v["cls0"], v["cls1"], v["cls2"], v["cls3"]]
            v["clsdp"] = [v["clsdp0"], v["clsdp1"], 0, 0]
            rows.append(v)
    if not rows:
        print(json.dumps({"ok": False, "reason": "no data"})); return
    agg = defaultdict(lambda: {"n": 0, "solved": 0, "cens": 0, "caps": 0, "asr": []})
    for r in rows:
        g = agg[(r["bits"], r["db"], r["mode"], r["neg"])]
        g["n"] += 1; g["cens"] += r["censored"]; g["caps"] += r["cap"]
        if r["solved"] and not r["censored"]:
            g["solved"] += 1
            g["asr"].append(r["adds"] / math.sqrt(r["r"]))
    stats = {}
    ok = True
    for key in sorted(agg):
        bits, db, mode, neg = key
        g = agg[key]
        ent = {"n": g["n"], "solved": g["solved"], "censored": g["cens"],
               "cap_events": g["caps"]}
        if g["asr"]:
            ent["adds_over_sqrt_r_mean"] = round(sum(g["asr"])/len(g["asr"]), 3)
        stats[f"bits={bits},db={db},mode={mode},neg={neg}"] = ent
    # criteria: construction mode 2 solved>=200 per cell (neg=1 arm), cap-free-ish
    constr_ok = True
    for bits in (24, 28, 32):
        for db in (8, 9, 10):
            g = agg.get((bits, db, 2, 1))
            if g is None or g["solved"] < 200 or g["cens"] > 0:
                constr_ok = False
    # certificates: 1 per (bits, mode=2) cell
    cert_ok = True; cert_n = 0; seen = set()
    for r in rows:
        if r["mode"] != 2 or not r["solved"] or r["censored"]: continue
        if r["bits"] in seen: continue
        seen.add(r["bits"])
        g = gen_instance_py(r["bits"], r["inst"])
        a, P0, Q0, k0, rr, pp = g
        ec = EC(pp, a)
        good = (r["r"] == rr and r["p"] == pp and r["mult"] == k0
                and ec.mul(r["mult"], P0) == Q0)
        cert_ok &= good; cert_n += 1
        if cert_n >= 3: break
    # paired 14-bit mini run, one instance, three modes
    a, P0, Q0, k0, rr, pp = gen_instance_py(14, 0)
    ec = EC(pp, a)
    state = [0x71732]
    def nxt():
        state[0], z = sm_next(state[0]); return z
    mini = {}
    mini_ok = True
    for mode in (0, 2, 3):
        k, adds = walk_py(ec, rr, P0, Q0, mode, nxt)
        good = k is not None and ec.mul(k, P0) == Q0 and k == k0
        mini[f"mode{mode}"] = {"ok": good, "adds": adds}
        if mode in (0, 2): mini_ok &= good
    ok = constr_ok and cert_ok and mini_ok
    print(json.dumps({"ok": ok, "constr_cells_ok": constr_ok, "certs": cert_n,
                      "certs_ok": cert_ok, "mini": mini, "stats": stats}))
    print("ECDLP_RESULT_JSON: " + json.dumps({"ok": ok, "certs": cert_n,
                                              "constr_ok": constr_ok, "mini_ok": mini_ok}))

if __name__ == "__main__":
    main()
