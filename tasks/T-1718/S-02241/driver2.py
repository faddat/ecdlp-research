#!/usr/bin/env python3
"""T-1718 grid driver, resumable and ordered by what the criteria need first.
Appends to runs.tsv; skips (cell, instance) pairs already present."""
import json, subprocess, sys, os
from concurrent.futures import ProcessPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
NEG = json.load(open(os.path.join(HERE,'inst44gen.json')))['instances']
CM  = json.load(open(os.path.join(HERE,'inst44cm.json')))['instances']
MAXADDS = 1500000000

# (A, emode, J, DB, capmult, tag, n_instances)
CELLS = [
    # law test: random escape, x = 16 then x = 32
    (2, 1,  32, 10, 4000, 'main', 240),
    (2, 1, 128, 12, 4000, 'main', 240),
    (2, 1,  16, 10, 4000, 'main', 240),
    (2, 1,  64, 12, 4000, 'main', 240),
    # order-6 cells, random escape (x = 2^DB/(6J))
    (6, 1,  64, 12, 4000, 'main', 210),
    (6, 1,  32, 12, 4000, 'main', 210),
    # order-6 cells, point-functional escape
    (6, 0,  64, 12, 4000, 'main', 210),
    (6, 0,  32, 12, 4000, 'main', 210),
    # point-functional negation cells at x = 16 and 32, trimmed: they document trapping
    (2, 0,  32, 10, 4000, 'main', 60),
    (2, 0,  16, 10, 4000, 'main', 60),
    (2, 0, 128, 12, 4000, 'main', 240),
    (2, 0,  64, 12, 4000, 'main', 240),
    # cap control: the same point cell under a 16x smaller cap
    (2, 0,  32, 10,  250, 'capctl', 60),
]

def one(job):
    A, em, J, DB, capm, tag, i, d = job
    seed = (i*1000003 + J*7919 + DB*104729 + em*31 + A*17 + (0 if tag=='main' else 5)) & 0xFFFFFFFF
    cmd = [os.path.join(HERE,'nw'), str(A), str(em), str(d['p']), str(d.get('a',0)), str(d['b']),
           str(d.get('beta',0)), str(d['r']), str(d.get('lam',0)),
           str(d['Px']), str(d['Py']), str(d['Qx']), str(d['Qy']),
           str(J), str(DB), str(capm), str(seed), str(MAXADDS)]
    t = subprocess.run(cmd, capture_output=True, text=True).stdout.split()
    if len(t) != 23: return None
    ok = 1 if (int(t[0]) == 1 and int(t[1]) == d['n']) else 0
    return '\t'.join([tag, str(A), str(em), str(J), str(DB), str(capm), str(i),
                      str(d['curve']), str(ok), str(d['r'])] + t)

def main():
    have = set()
    path = os.path.join(HERE,'runs.tsv')
    if os.path.exists(path):
        for l in open(path):
            t = l.split('\t')
            if len(t) > 6: have.add((t[0], t[1], t[2], t[3], t[4], t[5], t[6]))
    jobs = []
    for (A, em, J, DB, capm, tag, nn) in CELLS:
        src = NEG if A == 2 else CM
        for i, d in enumerate(src[:nn]):
            if (tag, str(A), str(em), str(J), str(DB), str(capm), str(i)) in have: continue
            jobs.append((A, em, J, DB, capm, tag, i, d))
    print('already have %d rows; queued %d jobs' % (len(have), len(jobs)), flush=True)
    nw = int(sys.argv[1]) if len(sys.argv) > 1 else os.cpu_count()
    done = 0
    with open(path, 'a') as f, ProcessPoolExecutor(max_workers=nw) as ex:
        for res in ex.map(one, jobs, chunksize=1):
            done += 1
            if res: f.write(res + '\n')
            if done % 100 == 0: print('done', done, 'of', len(jobs), flush=True); f.flush()
    print('finished', done, flush=True)

if __name__ == '__main__':
    main()
