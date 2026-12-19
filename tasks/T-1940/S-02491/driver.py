#!/usr/bin/env python3
"""T-1940 grid: shape of additions-to-solve against DP density.

A = 6 order-6 class walk, J = 256, 16 walkers, detection lags 2 to 4, escape window 4, trail cap
8*2^DB per walker, DB in {7, 10, 12, 14}, censor cap fixed at 30*sqrt(r/6) for every cell so the
cap does not move with DB.  10 certified j = 0 curves at 40 bits, 150 independent targets each.
Primary arm emode 2 (index+1, class-functional, leading cost free of x); control emode 1
(random-different, leading cost grows as sqrt(1+x)).
"""
import json, math, os, subprocess, sys
from concurrent.futures import ProcessPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__))
INST = json.load(open(os.path.join(HERE, 'inst40.json')))['instances']
A, J, CAPM, ESCW = 6, 256, 8, 4
DBS = (7, 10, 12, 14)
NF = 40
CELLS = [(db, e) for db in DBS for e in (2, 1)]
if os.environ.get('REVERSE'): CELLS = list(reversed(CELLS))

def one(job):
    DB, emode, i, d = job
    r = d['r']
    maxadds = 30 * math.isqrt(r // 6)
    seed = (i * 1000003 + 40 * 61) & 0xFFFFFFFF
    cmd = [os.path.join(HERE, 'g6'), str(A), str(emode), str(d['p']), '0', str(d['b']),
           str(d['beta']), str(r), str(d['lam']), str(d['Px']), str(d['Py']),
           str(d['Qx']), str(d['Qy']), str(J), str(DB), str(CAPM), str(ESCW), str(seed),
           str(maxadds), '1', str(seed)]
    t = subprocess.run(cmd, capture_output=True, text=True).stdout.split()
    if len(t) != NF: return None
    ok = 1 if (int(t[0]) == 1 and int(t[1]) == d['n']) else 0
    return '\t'.join([str(DB), str(emode), str(i), str(d['curve']), str(d['tgt']), str(ok),
                      str(seed), str(maxadds)] + t)

def main():
    path = os.path.join(HERE, 'runs.tsv')
    have = set()
    if os.path.exists(path):
        for l in open(path):
            t = l.split('\t')
            if len(t) > 3: have.add(tuple(t[:3]))
    jobs = []
    for (DB, emode) in CELLS:
        for i, d in enumerate(INST):
            if (str(DB), str(emode), str(i)) in have: continue
            jobs.append((DB, emode, i, d))
    print('have %d rows; queued %d jobs' % (len(have), len(jobs)), flush=True)
    done = 0
    with open(path, 'a') as f, ProcessPoolExecutor(max_workers=int(sys.argv[1])) as ex:
        for res in ex.map(one, jobs, chunksize=4):
            done += 1
            if res: f.write(res + '\n')
            if done % 500 == 0:
                print('done %d of %d' % (done, len(jobs)), flush=True); f.flush()
    print('finished', done, flush=True)
if __name__ == '__main__': main()
