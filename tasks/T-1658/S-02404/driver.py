#!/usr/bin/env python3
"""T-1658 grid: order-6 class walk (A = 6) with the deterministic index+1 escape, J = 256,
16 walkers, cycle-detection lags 2 to 4, trail cap 8*2^DB steps per walker, censor cap
30*sqrt(r/6) additions.  DB = round(log2(sqrt(r/6)/c0)) for c0 in {800, 1600, 3200, 6400},
at 40, 44 and 48 bits.  The random different-jump escape is run on the identical instances
as a control.  The seed depends only on (bits, instance), so every c0 and both escape rules
see the same instance with the same jump table and the same walker starts."""
import json, math, os, subprocess, sys
from concurrent.futures import ProcessPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__))
SETS = {b: json.load(open(os.path.join(HERE, 'inst%d.json' % b)))['instances']
        for b in (40, 44, 48)}
A, J, CAPM, ESCW = 6, 256, 8, 4
C0S = (800, 1600, 3200, 6400)
CELLS = [(bits, c0, e) for bits in (40, 44, 48) for c0 in C0S for e in (2, 1)]
if os.environ.get('REVERSE'): CELLS = list(reversed(CELLS))
NF = 40
def one(job):
    bits, c0, emode, i, d = job
    DB = round(math.log2(math.sqrt(d['r'] / 6) / c0))
    seed = (i * 1000003 + bits * 61) & 0xFFFFFFFF
    maxadds = 30 * math.isqrt(d['r'] // 6)
    cmd = [os.path.join(HERE, 'g6'), str(A), str(emode), str(d['p']), '0', str(d['b']),
           str(d['beta']), str(d['r']), str(d['lam']), str(d['Px']), str(d['Py']),
           str(d['Qx']), str(d['Qy']), str(J), str(DB), str(CAPM), str(ESCW), str(seed),
           str(maxadds)]
    t = subprocess.run(cmd, capture_output=True, text=True).stdout.split()
    if len(t) != NF: return None
    ok = 1 if (int(t[0]) == 1 and int(t[1]) == d['n']) else 0
    return '\t'.join([str(bits), str(c0), str(emode), str(i), str(d['curve']), str(ok),
                      str(DB), str(seed), str(maxadds)] + t)
def main():
    path = os.path.join(HERE, 'runs.tsv')
    have = set()
    if os.path.exists(path):
        for l in open(path):
            t = l.split('\t')
            if len(t) > 4: have.add(tuple(t[:4]))
    jobs = []
    for (bits, c0, emode) in CELLS:
        for i, d in enumerate(SETS[bits]):
            if (str(bits), str(c0), str(emode), str(i)) in have: continue
            jobs.append((bits, c0, emode, i, d))
    print('have %d rows; queued %d jobs' % (len(have), len(jobs)), flush=True)
    done = 0
    with open(path, 'a') as f, ProcessPoolExecutor(max_workers=int(sys.argv[1])) as ex:
        for res in ex.map(one, jobs, chunksize=1):
            done += 1
            if res: f.write(res + '\n')
            if done % 100 == 0:
                print('done %d of %d' % (done, len(jobs)), flush=True); f.flush()
    print('finished', done, flush=True)
if __name__ == '__main__': main()
