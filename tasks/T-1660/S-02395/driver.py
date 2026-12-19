#!/usr/bin/env python3
"""T-1660 grid on the certified T-1596 curves: negation-map DP walk (A = 2), J = 256, lags 2 to 4, trail cap 40*2^DB
additions without a DP, overall cap 30*sqrt(r), DB sweep at two sizes, deterministic escape
(index+1 mod J) against random escape on the identical instances.
The seed depends only on (bits, instance), so every cell runs the same instance with the
same 1024-entry jump table and the two escape rules are paired run by run."""
import json, math, os, subprocess, sys
from concurrent.futures import ProcessPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__))
SETS = {b: json.load(open(os.path.join(HERE, 'inst%d_1596.json' % b)))['instances'] for b in (44, 48)}
A, J, CAPM, ESCW = 2, 256, 40, 4
CELLS = [(44, DB, e) for DB in (6, 8, 10, 12, 14) for e in (2, 1)] + \
        [(48, DB, e) for DB in (8, 10, 12, 14, 16) for e in (2, 1)]
if os.environ.get('REVERSE'):
    CELLS = list(reversed(CELLS))
NF = 40
def one(job):
    bits, DB, emode, i, d = job
    seed = (i * 1000003 + bits * 61) & 0xFFFFFFFF
    maxadds = 30 * math.isqrt(d['r'])
    cmd = [os.path.join(HERE, 'g6'), str(A), str(emode), str(d['p']), str(d['a']),
           str(d['b']), str(d['beta']), str(d['r']), str(d['lam']),
           str(d['Px']), str(d['Py']),
           str(d['Qx']), str(d['Qy']), str(J), str(DB), str(CAPM), str(ESCW), str(seed),
           str(maxadds)]
    t = subprocess.run(cmd, capture_output=True, text=True).stdout.split()
    if len(t) != NF: return None
    ok = 1 if (int(t[0]) == 1 and int(t[1]) == d['n']) else 0
    return '\t'.join([str(bits), str(DB), str(emode), str(i), str(d['curve']), str(ok),
                      str(d['r']), str(seed), str(maxadds)] + t)
def main():
    path = os.path.join(HERE, 'runs.tsv')
    have = set()
    if os.path.exists(path):
        for l in open(path):
            t = l.split('\t')
            if len(t) > 4: have.add(tuple(t[:4]))
    jobs = []
    for (bits, DB, emode) in CELLS:
        for i, d in enumerate(SETS[bits]):
            if (str(bits), str(DB), str(emode), str(i)) in have: continue
            jobs.append((bits, DB, emode, i, d))
    print('have %d rows; queued %d jobs' % (len(have), len(jobs)), flush=True)
    done = 0
    with open(path, 'a') as f, ProcessPoolExecutor(max_workers=int(sys.argv[1])) as ex:
        for res in ex.map(one, jobs, chunksize=1):
            done += 1
            if res: f.write(res + '\n')
            if done % 50 == 0:
                print('done %d of %d' % (done, len(jobs)), flush=True); f.flush()
    print('finished', done, flush=True)
if __name__ == '__main__': main()
