#!/usr/bin/env python3
"""T-1788 grid: batch rho with m targets, three designs.
Sessions are paired across variants: the engine seed depends only on (bits, m, session), so
the same session index at the same size runs the identical targets and the identical jump
coefficients under all three designs.  Target scalars come from the rule in TARGET_RULE and
are recomputed independently by verify.py."""
import json, math, os, subprocess, sys
from concurrent.futures import ProcessPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__))
M64 = (1 << 64) - 1
SIZES = (24, 28, 32)
MS = (1, 2, 4, 8, 16)
VARIANTS = (0, 1, 2)
J = 64
# DB = 6 is the replication arm fixed by the task; DB = 2 is the control that shrinks the
# merge-detection delay, which costs 2*m*2^DB additions per relation and therefore grows
# like m^2 in the total while the useful work grows like sqrt(m).
ARMS = [(6, {24: 200, 28: 150, 32: 150}), (2, {24: 200, 28: 150, 32: 150})]
NCURVES = 6

def splitmix(z):
    z = (z + 0x9E3779B97F4A7C15) & M64
    z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & M64
    z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & M64
    return z ^ (z >> 31)

# TARGET_RULE: the scalar of target k of session s at size bits on curve ci
def target_scalar(bits, ci, s, k, r):
    return 1 + splitmix(bits * 1000003 + ci * 7919 + s * 131071 + k * 17) % (r - 1)

def seed_of(bits, m, s):
    return (bits * 1000003 + m * 7919 + s * 61) & 0xFFFFFFFF

def maxadds_of(r, m):
    return int(40 * math.sqrt(r * m) * math.log(8 * m)) + 100000

CURVES = {b: json.load(open(os.path.join(HERE, 'curves%d.json' % b)))['curves'] for b in SIZES}

def ec_add(P, Q, p, a):
    if P is None: return Q
    if Q is None: return P
    x1, y1 = P; x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0: return None
        lam = (3 * x1 * x1 + a) % p * pow(2 * y1 % p, -1, p) % p
    else:
        lam = (y2 - y1) * pow((x2 - x1) % p, -1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    return (x3, (lam * (x1 - x3) - y1) % p)

def ec_mul(k, P, p, a):
    R = None; Q = P
    while k:
        if k & 1: R = ec_add(R, Q, p, a)
        Q = ec_add(Q, Q, p, a); k >>= 1
    return R

def one(job):
    bits, m, variant, DB, s = job
    d = CURVES[bits][s % NCURVES]
    p, a, b, r = d['p'], d['a'], d['b'], d['r']
    P = (d['Px'], d['Py'])
    ns = [target_scalar(bits, s % NCURVES, s, k, r) for k in range(m)]
    Qs = [ec_mul(x, P, p, a) for x in ns]
    args = [os.path.join(HERE, 'br'), str(p), str(a), str(b), str(r), str(P[0]), str(P[1]),
            str(m), str(J), str(DB), str(variant), str(seed_of(bits, m, s)),
            str(maxadds_of(r, m))]
    for q in Qs: args += [str(q[0]), str(q[1])]
    t = subprocess.run(args, capture_output=True, text=True).stdout.split()
    if len(t) != 8 + m: return None
    rec = [int(v) for v in t[8:8 + m]]
    ok = 1 if (t[0] == '1' and rec == ns) else 0
    chk = sum((k + 1) * rec[k] for k in range(m)) % (1 << 32)
    return '\t'.join([str(bits), str(variant), str(m), str(DB), str(s), str(s % NCURVES),
                      str(ok), str(chk)] + t[:8])

def main():
    path = os.path.join(HERE, 'runs.tsv')
    have = set()
    if os.path.exists(path):
        for l in open(path):
            t = l.split('\t')
            if len(t) > 5: have.add(tuple(t[:5]))
    jobs = []
    for (DB, sess) in ARMS:
        for bits in SIZES:
            for m in MS:
                for variant in VARIANTS:
                    for s in range(sess[bits]):
                        if (str(bits), str(variant), str(m), str(DB), str(s)) in have:
                            continue
                        jobs.append((bits, m, variant, DB, s))
    print('have %d rows; queued %d jobs' % (len(have), len(jobs)), flush=True)
    done = 0
    with open(path, 'a') as f, ProcessPoolExecutor(max_workers=int(sys.argv[1])) as ex:
        for res in ex.map(one, jobs, chunksize=1):
            done += 1
            if res: f.write(res + '\n')
            if done % 200 == 0:
                print('done %d of %d' % (done, len(jobs)), flush=True); f.flush()
    print('finished', done, flush=True)

if __name__ == '__main__': main()
