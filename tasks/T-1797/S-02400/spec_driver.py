#!/usr/bin/env python3
"""Driver for nwspec runs: (J, seed_base, budget) over the 10 certified 32-bit curves."""
import json, subprocess, sys
from concurrent.futures import ProcessPoolExecutor
HERE = '/Users/faddat/ecdlp-g07'
CUR = json.load(open(HERE + '/spec_curves.json'))
def one(job):
    J, seedbase, budget, i = job
    c = CUR[i]
    args = [str(x) for x in [c[1], c[2], c[4], c[3], c[5], c[6], c[7], c[8]]] + [str(J), str(seedbase + i), str(budget)]
    out = subprocess.run(['nice', '-n', '15', HERE + '/nwspec'] + args,
                         capture_output=True, text=True).stdout.split()
    if len(out) != 20:
        return None
    return [str(J), str(i)] + out
def main():
    J, seedbase, budget, workers = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
    jobs = [(J, seedbase, budget, i) for i in range(len(CUR))]
    with ProcessPoolExecutor(max_workers=workers) as ex:
        for res in ex.map(one, jobs):
            if res: print('\t'.join(res), flush=True)
if __name__ == '__main__':
    main()
