#!/usr/bin/env python3
"""Run the T-1617 grid: J x trail-cap, paired on identical instances.
Within one J the three caps share the jump table and the walker starts (same seed),
so the cap is the only difference.  Writes TSV to stdout."""
import json, math, os, subprocess, sys
from concurrent.futures import ProcessPoolExecutor

WALK = '/private/tmp/claude-501/s/340809081069/scratchpad/t1617/walk'
JS = [16, 256, 1024]
CAPS = [8, 32, 128]

def isqrt(n):
    x = int(n**0.5)+2
    while x*x > n: x -= 1
    return x

def one(args):
    inst, idx, J, cap, DB, maxadds = args
    seed = (idx*1000003 + J*7919 + 11) & ((1<<63)-1)
    out = subprocess.run([WALK, str(inst['p']), str(inst['b']), str(inst['beta']), str(inst['r']),
        str(inst['lam']), str(inst['Px']), str(inst['Py']), str(inst['Qx']), str(inst['Qy']),
        str(J), str(DB), str(cap), str(seed), str(maxadds)], capture_output=True, text=True)
    if out.returncode != 0 or not out.stdout.strip():
        return (idx, inst['curve'], J, cap, -1, 0, 0, 0, 0, 0, 0, 0, 0)
    f = [int(v) for v in out.stdout.split()]
    return (idx, inst['curve'], J, cap) + tuple(f)

def main():
    path = sys.argv[1]; DB = int(sys.argv[2]); workers = int(sys.argv[3])
    d = json.load(open(path))
    inst = d['instances']; bits = d['bits']
    r0 = inst[0]['r']; maxadds = 10*isqrt(r0)
    jobs = []
    for J in JS:
        for cap in CAPS:
            for idx, ins in enumerate(inst):
                jobs.append((ins, idx, J, cap, DB, 10*isqrt(ins['r'])))
    print(f"# bits={bits} instances={len(inst)} curves={d['ncurves']} DB={DB} maxadds~{maxadds} cells={len(JS)*len(CAPS)} runs={len(jobs)}", file=sys.stderr)
    print("bits\tidx\tcurve\tJ\tcap\tsolved\tk\tadds\tdps\tev2\tev3\tev4\tcapped\trestarts")
    done = 0
    with ProcessPoolExecutor(max_workers=workers) as ex:
        for res in ex.map(one, jobs, chunksize=1):
            print(str(bits) + '\t' + '\t'.join(str(v) for v in res), flush=True)
            done += 1
            if done % 200 == 0: print(f"# {done}/{len(jobs)}", file=sys.stderr, flush=True)

if __name__ == '__main__':
    main()
