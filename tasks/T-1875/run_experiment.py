#!/usr/bin/env python3
"""T-1875 driver: curve-to-curve variance of the rho walk constant.

For each size (36/40/44 bits), 200 certified CM curves, 20 targets per curve,
arms A=6 and A=2 (deterministic index+1 escape, emode 2, matching the corpus),
J=256, 16 walkers, escw=4, capmult=8, DB=round(log2(sqrt(r/6)/3200)).

Targets: Q = [n]P with n from a Python RNG seeded by (bits, curve index, target).
Every row records the engine's recovered scalar; verification of [k]P == Q and of
all curve certifications is done separately by verify_t1875.py.

Output: runs_t1875.tsv with one row per (size, curve, arm, target).
Usage: run_experiment.py <nworkers> [bits ...]
"""
import json, math, os, random, subprocess, sys
from concurrent.futures import ProcessPoolExecutor

HERE = '/tmp/t1875'
NF = 15 + 15  # tg n solved kout adds dps entries useless escapes capped restarts degen + lag2..16 + lage2..16 + match
A_, J, CAPM, ESCW = 6, 256, 8, 4
NT = 20


def load_curves(bits):
    d = json.load(open(os.path.join(HERE, 'cm_curves%d.json' % bits)))
    return d['curves'], None


def targets_for(bits, ci, curve, p):
    rng = random.Random((bits * 1000003 + ci * 61 + 7) & 0xFFFFFFFFFFFF)
    out = []
    for t in range(NT):
        n = rng.randrange(1, curve['r'])
        Q = emul(n, tuple(curve['P']), p)
        if Q is None:
            raise RuntimeError('degenerate target')
        out.append((Q[0], Q[1], n))
    return out


def eadd(P, Q, p):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        l = 3 * x1 * x1 % p * pow(2 * y1, -1, p) % p
    else:
        l = (y2 - y1) % p * pow((x2 - x1) % p, -1, p) % p
    x3 = (l * l - x1 - x2) % p
    return (x3, (l * (x1 - x3) - y1) % p)


def emul(k, P, p):
    if k == 0:
        return None
    R = None
    A = P
    while k:
        if k & 1:
            R = eadd(R, A, p)
        A = eadd(A, A, p)
        k >>= 1
    return R


def one(job):
    bits, ci, path = job
    curves, _ = load_curves(bits)
    c = curves[ci]
    p = c['p']
    tgs = targets_for(bits, ci, c, p)
    tf = os.path.join(path, 'tgt_%d_%d.txt' % (bits, ci))
    with open(tf, 'w') as f:
        for qx, qy, n in tgs:
            f.write('%d %d %d\n' % (qx, qy, n))
    DB = round(math.log2(math.sqrt(c['r'] / 6) / 3200))
    maxadds = 30 * math.isqrt(c['r'] // 6)
    rows = []
    arms = [int(x) for x in os.environ.get('ARMS', '6,2').split(',')]
    for A in arms:
        out = subprocess.run([os.path.join(HERE, 'g6m'), str(A), '2', str(p), '0',
                              str(c['b']), str(c['beta']), str(c['r']), str(c['lam']),
                              str(c['P'][0]), str(c['P'][1]), tf, str(J), str(DB),
                              str(CAPM), str(ESCW), str(1000 + ci), str(maxadds)],
                             capture_output=True, text=True)
        for l in out.stdout.strip().split('\n'):
            t = l.split('\t')
            if len(t) < 16:
                continue
            rows.append('\t'.join([str(bits), str(ci), str(A), c['b'].__str__()] + t))
    os.remove(tf)
    return rows


def main():
    workers = int(sys.argv[1])
    bitss = [int(a) for a in sys.argv[2:]] or [36, 40, 44]
    outp = os.path.join(HERE, 'runs_t1875.tsv')
    have = set()
    if os.path.exists(outp):
        for l in open(outp):
            t = l.split('\t')
            if len(t) > 4:
                have.add((t[0], t[1], t[2]))
    jobs = []
    for bits in bitss:
        curves, p = load_curves(bits)
        wpath = os.path.join(HERE, 'work%d' % bits)
        os.makedirs(wpath, exist_ok=True)
        for ci in range(len(curves)):
            want = [str(a) for a in [int(x) for x in os.environ.get('ARMS', '6,2').split(',')]]
            if any((str(bits), str(ci), a) not in have for a in want):
                jobs.append((bits, ci, wpath))
    print('queued %d curve-jobs' % len(jobs), flush=True)
    done = 0
    with open(outp, 'a') as f, ProcessPoolExecutor(max_workers=workers) as ex:
        for res in ex.map(one, jobs, chunksize=1):
            done += 1
            for r in res:
                f.write(r + '\n')
            if done % 20 == 0:
                print('done %d of %d' % (done, len(jobs)), flush=True)
                f.flush()
    print('finished', done, flush=True)


if __name__ == '__main__':
    main()
