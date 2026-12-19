#!/usr/bin/env python3
"""T-1797 analyzer: aggregate lag-2k event rates from oj{32,64}_s<seed>.txt files.
c_k = (events/eligible) * 2 * J^k, cluster (per-instance) bootstrap 95% CIs.
Every k is verified against the planted n derived from the seed. Deterministic."""
import json, sys, random

M = (1 << 64) - 1
def mix64(x):
    x = (x + 0x9E3779B97F4A7C15) & M
    x = ((x ^ (x >> 30)) * 0xBF58476D1CE4E5B9) & M
    x = ((x ^ (x >> 27)) * 0x94D049BB133111EB) & M
    return x ^ (x >> 31)

cs = json.load(open('curves48.json'))
LAGS = [2, 4, 6, 8, 10]

def verify(rec, seed):
    c = cs[rec['curve']]
    p, P, r = c['p'], tuple(c['P']), c['r']
    iseed = mix64(seed ^ mix64(rec['curve'] * 7919 + rec['target'] + 13))
    n = (iseed % (r - 2)) + 1
    def add(A, B):
        if A is None: return B
        if B is None: return A
        x1, y1 = A; x2, y2 = B
        if x1 == x2 and (y1 + y2) % p == 0: return None
        l = ((y2 - y1) * pow(x2 - x1, -1, p) if A != B else 3 * x1 * x1 * pow(2 * y1, -1, p)) % p
        x = (l * l - x1 - x2) % p
        return (x, (l * (x1 - x) - y1) % p)
    def mul(k, Pt):
        R = None
        while k:
            if k & 1: R = add(R, Pt)
            Pt = add(Pt, Pt); k >>= 1
        return R
    Q = mul(n, P)
    return mul(rec['k'], P) == Q

def run(prefix, J):
    inst = []
    kok = kbad = 0
    for line in open('data1797.csv'):
        parts = line.strip().split(',')
        if parts[0] == 'file' or not parts[0].startswith(prefix):
            continue
        d = {"curve": int(parts[1]), "target": int(parts[2]), "solved": int(parts[3]),
             "censored": int(parts[4]), "k": int(parts[5]), "add": int(parts[6]),
             "lag2": int(parts[10]), "lag4": int(parts[11]), "lag6": int(parts[12]),
             "lag8": int(parts[13]), "lag10": int(parts[14]),
             "el2": int(parts[15]), "el4": int(parts[16]), "el6": int(parts[17]),
             "el8": int(parts[18]), "el10": int(parts[19]), "sqrtr": int(parts[20])}
        seed = int(parts[0].split('_s')[1].split('.')[0])
        if d['solved'] and verify(d, seed):
            kok += 1
            inst.append(d)
        else:
            kbad += 1
    ev = {L: sum(r[f'lag{L}'] for r in inst) for L in LAGS}
    el = {L: sum(r[f'el{L}'] for r in inst) for L in LAGS}
    c = {L: (ev[L] / el[L]) * 2 * J ** (L // 2) if el[L] else None for L in LAGS}
    # cluster bootstrap over instances
    rng = random.Random(999)
    reps = 2000
    cis = {}
    for L in LAGS:
        if ev[L] == 0 or el[L] == 0:
            cis[L] = None; continue
        stats = []
        for _ in range(reps):
            e = 0; q = 0
            for _ in range(len(inst)):
                r = inst[rng.randrange(len(inst))]
                e += r[f'lag{L}']; q += r[f'el{L}']
            if q: stats.append((e / q) * 2 * J ** (L // 2))
        stats.sort()
        cis[L] = [stats[int(0.025 * reps)], stats[int(0.975 * reps)]]
    return {"instances": len(inst), "solved_verified": kok, "unresolved": kbad,
            "additions": sum(r['add'] for r in inst),
            "events": {L: ev[L] for L in LAGS},
            "eligible": {L: el[L] for L in LAGS},
            "c": {L: (round(c[L], 4) if c[L] is not None else None) for L in LAGS},
            "ci": {L: ([round(v, 4) for v in cis[L]] if cis[L] else None) for L in LAGS}}

def main():
    j32 = run('oj32', 32)
    j64 = run('oj64', 64)
    out = {"J32": j32, "J64": j64,
           "prediction": {"N": [1, 1, 4, 27, 248], "c5": 15.5,
                          "c": {2: 1.0, 4: 0.5, 6: 1.0, 8: 3.375, 10: 15.5}}}
    print("RESULT " + json.dumps(out))

if __name__ == '__main__':
    main()
