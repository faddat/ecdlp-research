#!/usr/bin/env python3
"""T-1876 grid: shared distinguished-point table, m independent jump tables, negation map
(A = 2), J = 256, 16 walkers, cycle lags 2 to 4, trail cap 40*2^DB steps per walker.

Walker starts come from a stream that the table construction does not touch, so every m and
both escape rules see the identical instance with the identical walker starts.  The censor
cap is 40 times the larger of the two competing predictions, sqrt(m)*sqrt(1+x)*sqrt(r), so
it is generous under either hypothesis and is fixed before the grid runs."""
import json, math, os, subprocess, sys
from concurrent.futures import ProcessPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__))
SETS = {b: json.load(open(os.path.join(HERE, 'inst%d.json' % b)))['instances']
        for b in (40, 44)}
A, J, CAPM, ESCW = 2, 256, 40, 4
DBS = (7, 9, 11, 14)          # x = 2^DB/(A*J) = 0.25, 1, 4, 32
MTABS = (1, 2, 4, 16)
CELLS = [(bits, mt, DB, e) for bits in (40, 44) for mt in MTABS for DB in DBS
         for e in (2, 1)]
if os.environ.get('REVERSE'): CELLS = list(reversed(CELLS))
NF = 40
def one(job):
    bits, mt, DB, emode, i, d = job
    x = (2.0 ** DB) / (A * J)
    seed = (i * 1000003 + bits * 61) & 0xFFFFFFFF
    maxadds = int(40 * math.sqrt(mt) * math.sqrt(1.0 + x) * math.isqrt(d['r'])) + 100000
    cmd = [os.path.join(HERE, 'g6'), str(A), str(emode), str(d['p']), str(d['a']),
           str(d['b']), '0', str(d['r']), '0', str(d['Px']), str(d['Py']), str(d['Qx']),
           str(d['Qy']), str(J), str(DB), str(CAPM), str(ESCW), str(seed), str(maxadds),
           str(mt)]
    t = subprocess.run(cmd, capture_output=True, text=True).stdout.split()
    if len(t) != NF: return None
    ok = 1 if (int(t[0]) == 1 and int(t[1]) == d['n']) else 0
    return '\t'.join([str(bits), str(mt), str(DB), str(emode), str(i), str(d['curve']),
                      str(ok), str(seed), str(maxadds)] + t)
def main():
    path = os.path.join(HERE, 'runs.tsv')
    have = set()
    if os.path.exists(path):
        for l in open(path):
            t = l.split('\t')
            if len(t) > 5: have.add(tuple(t[:5]))
    jobs = []
    for (bits, mt, DB, emode) in CELLS:
        for i, d in enumerate(SETS[bits]):
            if (str(bits), str(mt), str(DB), str(emode), str(i)) in have: continue
            jobs.append((bits, mt, DB, emode, i, d))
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
