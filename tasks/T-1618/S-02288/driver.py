#!/usr/bin/env python3
"""T-1618 grid: G6 class walk, J in {256,1024} crossed with DP density DB offset {-2,0,+2}
around DB=10 (44 bit) and DB=12 (48 bit), paired on identical instances.
The seed depends only on (bits, instance, tag), so within one instance the 1024-entry jump
table and the reseed stream are identical across every J and DB cell."""
import json, subprocess, sys, os
from concurrent.futures import ProcessPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__))
SETS = {44: json.load(open(os.path.join(HERE,'inst44.json')))['instances'],
        48: json.load(open(os.path.join(HERE,'inst48.json')))['instances']}
MAXADDS = 3000000000
ESCW, A, EMODE = 4, 6, 0
# (bits, J, DB, capmult, tag) -- cheap 44-bit cells first
CELLS = [(44, J, DB, 8, 'main') for DB in (10, 8, 12) for J in (256, 1024)] + \
        [(48, J, DB, 8, 'main') for DB in (12, 10, 14) for J in (256, 1024)] + \
        [(48, J, 14, 64, 'capctl') for J in (256, 1024)]
NF = 40
def one(job):
    bits, J, DB, capm, tag, i, d = job
    seed = (i*1000003 + bits*61 + (0 if tag == 'main' else 5)) & 0xFFFFFFFF
    cmd = [os.path.join(HERE,'g6'), str(A), str(EMODE), str(d['p']), '0', str(d['b']),
           str(d['beta']), str(d['r']), str(d['lam']),
           str(d['Px']), str(d['Py']), str(d['Qx']), str(d['Qy']),
           str(J), str(DB), str(capm), str(ESCW), str(seed), str(MAXADDS)]
    t = subprocess.run(cmd, capture_output=True, text=True).stdout.split()
    if len(t) != NF: return None
    ok = 1 if (int(t[0]) == 1 and int(t[1]) == d['n']) else 0
    return '\t'.join([tag, str(bits), str(J), str(DB), str(capm), str(i),
                      str(d['curve']), str(ok), str(d['r']), str(seed)] + t)
def main():
    path = os.path.join(HERE,'runs.tsv')
    have = set()
    if os.path.exists(path):
        for l in open(path):
            t = l.split('\t')
            if len(t) > 6: have.add(tuple(t[:6]))
    jobs = []
    for (bits, J, DB, capm, tag) in CELLS:
        for i, d in enumerate(SETS[bits]):
            if (tag, str(bits), str(J), str(DB), str(capm), str(i)) in have: continue
            jobs.append((bits, J, DB, capm, tag, i, d))
    print('have %d rows; queued %d jobs' % (len(have), len(jobs)), flush=True)
    done = 0
    with open(path,'a') as f, ProcessPoolExecutor(max_workers=int(sys.argv[1])) as ex:
        for res in ex.map(one, jobs, chunksize=1):
            done += 1
            if res: f.write(res + '\n')
            if done % 50 == 0:
                print('done %d of %d' % (done, len(jobs)), flush=True); f.flush()
    print('finished', done, flush=True)
if __name__ == '__main__': main()
