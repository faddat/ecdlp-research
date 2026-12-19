#!/usr/bin/env python3
"""T-1927 grid: is there a curve-attached component in class-walk cost?

A = 6 order-6 class walk, J = 256, 16 walkers, detection lags 2 to 4, trail cap 8*2^DB per
walker, DB = round(log2(sqrt(r/6)/3200)) as in T-1658, censor cap 30*sqrt(r/6) additions.
10 certified j = 0 curves at 40 bits, 150 independent targets each.

Two arms, run on identical instances:
  ind  every instance draws its own jump table (jseed depends on the instance)
  shr  all 150 targets of a curve share one jump table (jseed depends on the curve only)
In both arms the walker starts come from the instance seed, so the arms differ in the table
and in nothing else.  If the curve itself carries no cost component but the table does, the
two arms separate; if neither carries one, both ICCs sit at zero.

Both escape rules are run on the identical instances: index+1 (emode 2) and random-different
(emode 1).
"""
import json, math, os, subprocess, sys
from concurrent.futures import ProcessPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__))
INST = json.load(open(os.path.join(HERE, 'inst40.json')))['instances']
A, J, CAPM, ESCW, C0 = 6, 256, 8, 4, 3200
NF = 40
CELLS = [(arm, e) for arm in ('ind', 'shr') for e in (2, 1)]
if os.environ.get('REVERSE'): CELLS = list(reversed(CELLS))

def one(job):
    arm, emode, i, d = job
    r = d['r']
    DB = round(math.log2(math.sqrt(r / 6) / C0))
    maxadds = 30 * math.isqrt(r // 6)
    seed = (i * 1000003 + 40 * 61) & 0xFFFFFFFF
    jseed = seed if arm == 'ind' else ((d['curve'] * 2654435761) & 0xFFFFFFFF)
    cmd = [os.path.join(HERE, 'g6'), str(A), str(emode), str(d['p']), '0', str(d['b']),
           str(d['beta']), str(r), str(d['lam']), str(d['Px']), str(d['Py']),
           str(d['Qx']), str(d['Qy']), str(J), str(DB), str(CAPM), str(ESCW), str(seed),
           str(maxadds), '1', str(jseed)]
    t = subprocess.run(cmd, capture_output=True, text=True).stdout.split()
    if len(t) != NF: return None
    ok = 1 if (int(t[0]) == 1 and int(t[1]) == d['n']) else 0
    return '\t'.join([arm, str(emode), str(i), str(d['curve']), str(d['tgt']), str(ok),
                      str(DB), str(seed), str(jseed), str(maxadds)] + t)

def main():
    path = os.path.join(HERE, 'runs.tsv')
    have = set()
    if os.path.exists(path):
        for l in open(path):
            t = l.split('\t')
            if len(t) > 3: have.add(tuple(t[:3]))
    jobs = []
    for (arm, emode) in CELLS:
        for i, d in enumerate(INST):
            if (arm, str(emode), str(i)) in have: continue
            jobs.append((arm, emode, i, d))
    print('have %d rows; queued %d jobs' % (len(have), len(jobs)), flush=True)
    done = 0
    with open(path, 'a') as f, ProcessPoolExecutor(max_workers=int(sys.argv[1])) as ex:
        for res in ex.map(one, jobs, chunksize=4):
            done += 1
            if res: f.write(res + '\n')
            if done % 250 == 0:
                print('done %d of %d' % (done, len(jobs)), flush=True); f.flush()
    print('finished', done, flush=True)
if __name__ == '__main__': main()
