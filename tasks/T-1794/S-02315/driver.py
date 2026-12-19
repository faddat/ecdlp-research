#!/usr/bin/env python3
"""T-1794 grid: the finite-size overhead of a class walk as a function of
theta = w*2^DB/(c*sqrt(r)).
Arms: a walker sweep w in {4,8,16,32,64} at 40 bits (J=1024, DB=12); the same (J,DB,w in
{4,16,64}) at 36 and 44 bits for the 1/sqrt(r) decay; a DB control at 40 bits (w=16,
DB in {10,14}); a J control at 40 bits (w=16, DB=12, J=256).
The seed depends only on (bits, instance), so every cell at one size runs the identical
instance with the identical 1024-entry jump table; arms are paired per instance."""
import json, subprocess, sys, os
from concurrent.futures import ProcessPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__))
SETS = {b: json.load(open(os.path.join(HERE,'inst%d.json'%b)))['instances'] for b in (32,36,40,44)}
MAXADDS = 3000000000
ESCW, A, EMODE, CAPM = 4, 6, 0, 8
# (bits, J, DB, W) -- cheapest cells first so a partial grid is still a usable grid
CELLS = [(32,1024,DB,W) for DB in (10,12,14) for W in (4,16,64)] + \
        [(36,1024,12,W) for W in (4,16,64)] + \
        [(36,1024,DB,W) for DB in (10,14) for W in (4,16,64)] + \
        [(40,1024,12,W) for W in (4,8,16,32,64)] + \
        [(40,1024,10,16),(40,1024,14,16),(40,256,12,16)] + \
        [(40,1024,DB,W) for DB in (10,14) for W in (4,64)] + \
        [(44,1024,12,W) for W in (4,16,64)] + \
        [(44,1024,10,64),(44,1024,14,16),(44,1024,14,64)] + \
        [(32,1024,12,32),(36,1024,14,32)] + \
        [(32,1024,10,128),(32,1024,12,128),(36,1024,12,128),
         (36,1024,14,128),(40,1024,14,128)]
NF = 40
def one(job):
    bits, J, DB, W, i, d = job
    seed = (i*1000003 + bits*61) & 0xFFFFFFFF
    cmd = [os.path.join(HERE,'g6w%d'%W), str(A), str(EMODE), str(d['p']), '0', str(d['b']),
           str(d['beta']), str(d['r']), str(d['lam']),
           str(d['Px']), str(d['Py']), str(d['Qx']), str(d['Qy']),
           str(J), str(DB), str(CAPM), str(ESCW), str(seed), str(MAXADDS)]
    t = subprocess.run(cmd, capture_output=True, text=True).stdout.split()
    if len(t) != NF: return None
    ok = 1 if (int(t[0]) == 1 and int(t[1]) == d['n']) else 0
    return '\t'.join([str(bits), str(J), str(DB), str(W), str(CAPM), str(i),
                      str(d['curve']), str(ok), str(d['r']), str(seed)] + t)
def main():
    path = os.path.join(HERE,'runs.tsv')
    have = set()
    if os.path.exists(path):
        for l in open(path):
            t = l.split('\t')
            if len(t) > 6: have.add(tuple(t[:6]))
    jobs = []
    for (bits, J, DB, W) in CELLS:
        for i, d in enumerate(SETS[bits]):
            if (str(bits), str(J), str(DB), str(W), str(CAPM), str(i)) in have: continue
            jobs.append((bits, J, DB, W, i, d))
    print('have %d rows; queued %d jobs' % (len(have), len(jobs)), flush=True)
    done = 0
    with open(path,'a') as f, ProcessPoolExecutor(max_workers=int(sys.argv[1])) as ex:
        for res in ex.map(one, jobs, chunksize=1):
            done += 1
            if res: f.write(res + '\n')
            if done % 100 == 0:
                print('done %d of %d' % (done, len(jobs)), flush=True); f.flush()
    print('finished', done, flush=True)
if __name__ == '__main__': main()
