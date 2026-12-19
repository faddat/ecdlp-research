#!/usr/bin/env python3
"""g07 driver: the four cells missing for a like-for-like (J,DB)-matched size trend,
plus 44-bit cap controls. Point-functional escape, 210 instances per cell."""
import json, subprocess, sys, os
from concurrent.futures import ProcessPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__))
MAXADDS = 3000000000
S2241 = json.load(open(os.path.join(HERE, 's2241_data.json')))
SETS = {44: S2241['inst_cm'], 52: json.load(open('/tmp/inst_4852.json'))['inst52']}
# (bits, A, J, DB, capmult, tag)
CELLS = [
    (44, 6,  256, 12, 4000, 'main'),
    (44, 6, 1024, 14, 4000, 'main'),
    (44, 2, 1024, 14, 4000, 'main'),
    (52, 6,  256, 12, 4000, 'main'),
    (52, 2,  256, 12, 4000, 'main'),
    (44, 6, 1024, 14,  250, 'capctl'),
    (44, 2, 1024, 14,  250, 'capctl'),
]
def one(job):
    bits, A, J, DB, capm, tag, i, d = job
    seed = (i*1000003 + J*7919 + DB*104729 + A*17 + bits*61 + (0 if tag=='main' else 5)) & 0xFFFFFFFF
    cmd = ['nice', '-n', '15', os.path.join(HERE, 'nw7'), str(A), '0', str(d['p']), '0', str(d['b']),
           str(d['beta']), str(d['r']), str(d['lam']),
           str(d['Px']), str(d['Py']), str(d['Qx']), str(d['Qy']),
           str(J), str(DB), str(capm), str(seed), str(MAXADDS)]
    t = subprocess.run(cmd, capture_output=True, text=True).stdout.split()
    if len(t) != 23: return None
    ok = 1 if (int(t[0]) == 1 and int(t[1]) == d['n']) else 0
    return '\t'.join([tag, str(bits), str(A), str(J), str(DB), str(capm), str(i),
                      str(d['curve']), str(ok), str(d['r'])] + t)
def main():
    path = os.path.join(HERE, 'runs_g07.tsv')
    have = set()
    if os.path.exists(path):
        for l in open(path):
            t = l.split('\t')
            if len(t) > 6: have.add(tuple(t[:7]))
    jobs = []
    for (bits, A, J, DB, capm, tag) in CELLS:
        for i, d in enumerate(SETS[bits]):
            if (tag, str(bits), str(A), str(J), str(DB), str(capm), str(i)) in have: continue
            jobs.append((bits, A, J, DB, capm, tag, i, d))
    print('have %d rows; queued %d jobs' % (len(have), len(jobs)), flush=True)
    done = 0
    with open(path, 'a') as f, ProcessPoolExecutor(max_workers=int(sys.argv[1])) as ex:
        for res in ex.map(one, jobs, chunksize=1):
            done += 1
            if res: f.write(res + '\n')
            if done % 50 == 0: print('done', done, 'of', len(jobs), flush=True); f.flush()
    f.flush()
    print('finished', done, flush=True)
if __name__ == '__main__':
    main()
