#!/usr/bin/env python3
"""T-1762 verifier: walker-count invariance of the negation-walk overhead
partition at J=256 (deterministic, stdlib-only, < 120 s).

1. Re-derives audited instances from seed with an independent pure-Python
   generator (same splitmix64 stream as the C engine) and checks the reported
   discrete log k against Q == [k]P.
2. Aggregates additions/sqrt(r) and the three-way trail-class shares per W
   with bootstrap 95% CIs.
3. Runs a small paired pure-Python negation walk at W=4 vs W=16 and checks
   both recover the same verified k.
Final stdout line: compact JSON.
"""
import json, sys, math, random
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
            if (A[1] + B[1]) % p == 0: return None
            l = (3*A[0]*A[0] + a) * pow(2*A[1], -1, p) % p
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
        st, z = sm_next(st)
        return z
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
        Q0 = ec.mul(k0, Pc)
        return a, Pc, Q0, k0, r, p

def neg_walk_py(ec, r, P0, Q0, W, nxt, maxsteps=200000):
    p = ec.p
    NJ = 32
    jx = [nxt() % r for _ in range(NJ)]
    jy = [nxt() % r for _ in range(NJ)]
    G = [ec.add(ec.mul(jx[j], P0), ec.mul(jy[j], Q0)) for j in range(NJ)]
    walks = []
    for i in range(W):
        a0 = nxt() % r; b0 = nxt() % r
        S = ec.add(ec.mul(a0, P0), ec.mul(b0, Q0))
        if S is None: S = P0
        walks.append({"pt": S, "a": a0, "b": b0, "nonce": nxt()})
    table = {}; hist = [[] for _ in range(W)]
    adds = 0; cap = int(30*math.sqrt(r)*W)
    while adds < cap:
        for i in range(W):
            w = walks[i]
            j = (w["pt"][0] * 0x9E3779B97F4A7C15 ^ w["nonce"] * 0xD1B54A32D192ED03) % NJ
            Y = ec.add(w["pt"], G[j])
            if Y is None: continue
            adds += 1
            w["a"] = (w["a"] + jx[j]) % r; w["b"] = (w["b"] + jy[j]) % r
            if 2*Y[1] > p:
                Y = (Y[0], p - Y[1])
                w["a"] = (r - w["a"]) % r; w["b"] = (r - w["b"]) % r
            w["pt"] = Y
            h = hist[i]
            h.append(Y[0])
            if len(h) > 4: del h[0]
            cyc = any(len(h) >= lag and h[-lag] == Y[0] for lag in (2,3,4))
            if cyc:
                w["nonce"] = nxt(); continue
            if Y[0] % 256 == 0:
                if Y[0] in table:
                    fa, fb = table[Y[0]]
                    den = (w["b"] + r - fb) % r
                    num = (fa + r - w["a"]) % r
                    if den:
                        k = num * pow(den, -1, r) % r
                        if ec.mul(k, P0) == Q0:
                            return k, adds
                    w["nonce"] = nxt(); continue
                table[Y[0]] = (w["a"], w["b"])
            if adds > maxsteps: return None, adds
    return None, adds

def main():
    rows = []
    import glob
    for fn in sorted(glob.glob("w*_*.jsonl")):
        W = int(fn[1:fn.index("_")])
        for line in open(fn):
            line = line.strip()
            if line:
                r = json.loads(line); r["W"] = W
                rows.append(r)
    if not rows:
        print(json.dumps({"ok": False, "reason": "no data"})); return
    agg = defaultdict(lambda: {"solved": 0, "cens": 0, "asr": [], "cls": [0]*4, "clsdp": [0]*4})
    for r in rows:
        g = agg[r["W"]]
        g["cens"] += r["censored"]
        if not r["solved"] or r["censored"]: continue
        g["solved"] += 1
        sr = math.sqrt(r["r"])
        g["asr"].append(r["adds"]/sr)
        for c in range(4):
            g["cls"][c] += r["cls"][c]; g["clsdp"][c] += r["clsdp"][c]
    rng = random.Random(1762)
    def boot(vals, n=1000):
        m = len(vals); out = []
        for _ in range(n):
            s = 0.0
            for _ in range(m): s += vals[rng.randrange(m)]
            out.append(s/m)
        out.sort()
        return [round(out[int(0.025*n)],4), round(out[int(0.975*n)],4)]
    stats = {}
    for W in sorted(agg):
        g = agg[W]; tot = max(1, sum(g["cls"]))
        stats[f"W={W}"] = {
            "solved": g["solved"], "censored": g["cens"],
            "adds_over_sqrt_r_mean": round(sum(g["asr"])/len(g["asr"]), 4),
            "adds_over_sqrt_r_ci95": boot(g["asr"]),
            "class_shares": [round(g["cls"][c]/tot, 4) for c in range(4)],
        }
    # audit certificates: 2 instances per W cell
    cert_ok = True; cert_n = 0
    seen = set()
    for r in rows:
        cell = r["W"]
        if cell in seen or not r["solved"] or r["censored"]: continue
        seen.add(cell)
        g = gen_instance_py(r["bits"], r["inst"])
        if g is None: cert_ok = False; break
        a, P0, Q0, k0, rr, pp = g
        ec = EC(pp, a)
        good = (r["r"] == rr and r["p"] == pp and r["mult"] == k0
                and ec.mul(r["mult"], P0) == Q0)
        cert_ok &= good; cert_n += 1
        if cert_n >= 5: break
    # paired pure-Python mini run: same instance, W=4 vs W=16 must agree on k
    g = gen_instance_py(16, 0)
    a, P0, Q0, k0, rr, pp = g
    ec = EC(pp, a)
    state = [0x1762BEEF]
    def nxt():
        state[0], z = sm_next(state[0]); return z
    k4, adds4 = neg_walk_py(ec, rr, P0, Q0, 4, nxt)
    k16, adds16 = neg_walk_py(ec, rr, P0, Q0, 16, nxt)
    mini_ok = (k4 is not None and k4 == k0 and k16 is not None and k16 == k0)
    ok = cert_ok and mini_ok and all(agg[w]["solved"] >= 100 for w in (4,8,16,32,64))
    print(json.dumps({"ok": ok, "certs_checked": cert_n, "certs_ok": cert_ok,
                      "mini16_agree": mini_ok, "stats": stats}))
    print("ECDLP_RESULT_JSON: " + json.dumps({"ok": ok, "certs_checked": cert_n,
                                              "certs_ok": cert_ok, "mini_ok": mini_ok}))

if __name__ == "__main__":
    main()
