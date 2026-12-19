#!/usr/bin/env python3
"""Stdlib port of model2.c (abstract class walk on Z_N with canonical sign by hash bit).
Rule 0: history-based random-jump escape (not a class function). Rule 4, K: class-function lookahead rule.
Prints one JSON line. Pure Python, no network, about 60 s."""
import json, sys
M64 = (1 << 64) - 1
N = 17592186044399
def mix(z):
    z = (z + 0x9E3779B97F4A7C15) & M64
    z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & M64
    z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & M64
    return z ^ (z >> 31)
class Rng:
    def __init__(s, seed): s.s = (88172645463325252 ^ ((seed * 0x9E3779B97F4A7C15) & M64)); [s.r() for _ in range(10)]
    def r(s):
        x = s.s; x ^= (x << 13) & M64; x ^= x >> 7; x ^= (x << 17) & M64; s.s = x; return x
def run(NJL, DB, rule, K, steps, capf, seed):
    rg = Rng(seed); NJ = 1 << NJL; M = [1 + rg.r() % (N - 1) for _ in range(NJ)]
    mask = (1 << DB) - 1; cap = capf << DB
    def mk(v):
        m = v if v < N - v else N - v
        return (m if (mix(m ^ 0x5555) >> 63) else N - m), m
    def idx(m): return mix(m) >> (64 - NJL)
    def stepj(c, j):
        v = c[0] + M[j]
        if v >= N: v -= N
        return mk(v)
    adds = dps = capr = esc = since = trapdp = tn = 0; tdp = [0] * 16; hist = []; ovr = -1
    c = mk(1 + rg.r() % (N - 1))
    while adds < steps:
        j = idx(c[1])
        if rule == 4:
            tries = 0
            while True:
                z = stepj(c, j); b = 0
                for i in range(1, K):
                    if z[1] == c[1]: b = 1; break
                    z = stepj(z, idx(z[1]))
                if z[1] == c[1] and not b: b = 1
                if not b or tries >= NJ: break
                j = (j + 1) % NJ; tries += 1; adds += K
            if tries: esc += 1
        elif ovr >= 0:
            j = ovr; ovr = -1
        y = stepj(c, j); adds += 1; since += 1
        if rule == 0:
            hit = 0
            for g in range(2, 5):
                if g - 1 <= len(hist) and hist[g - 2] == y[1]: hit = g; break
            hist.insert(0, c[1]); del hist[8:]
            if hit:
                esc += 1; hist = []; ovr = (j + 1 + rg.r() % (NJ - 1)) % NJ
        c = y
        if (mix(c[1] ^ 0xABCD) & mask) == 0:
            if c[1] in tdp[:min(tn, 16)]:
                trapdp += 1; since = 0; c = mk(1 + rg.r() % (N - 1)); hist = []; ovr = -1; adds += 11; tn = 0
            else:
                dps += 1; tdp[tn & 15] = c[1]; tn += 1; since = 0
                if rule == 0: hist = []
        elif since > cap:
            capr += 1; tn = 0; since = 0; c = mk(1 + rg.r() % (N - 1)); hist = []; ovr = -1; adds += 11
    return {"adds": adds, "dps": dps, "caprestarts": capr, "trapdp": trapdp, "esc": esc}
if __name__ == "__main__":
    out = {}
    runs = [("r0_J64_DB8_s1", (6, 8, 0, 0, 400000, 1000000, 1)), ("r4K6_J64_DB8_s1", (6, 8, 4, 6, 400000, 1000000, 1)),
            ("r0_J64_DB12_s1", (6, 12, 0, 0, 1000000, 1000000, 1)), ("r4K6_J64_DB12_s1", (6, 12, 4, 6, 1000000, 1000000, 1)),
            ("r4K6_J64_DB12_s4", (6, 12, 4, 6, 1000000, 1000000, 4))]
    for name, a in runs:
        r = run(*a)
        out[name + "_dps"] = r["dps"]; out[name + "_esc"] = r["esc"]; out[name + "_trapdp"] = r["trapdp"]
    print(json.dumps(out, sort_keys=True))
