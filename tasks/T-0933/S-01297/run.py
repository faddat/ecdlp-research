import json, subprocess, random, sys, time
from multiprocessing import Pool
import escape
SIZES_SPEC = (20, 24, 28, 32, 36); SIZES_SOLVE = (24, 28, 32, 36); SVALS = (16, 32, 64, 128)
SPEC_STEPS = 6000000; SOLVES = 20
def job(t):
    kind = t[0]
    if kind == "spec":
        _, ci, c, s, seed = t
        o = subprocess.run(["./rho", "spec", str(c['p']), str(c['a']), str(c['r']), str(c['P'][0]), str(c['P'][1]), str(s), str(SPEC_STEPS), str(seed)], capture_output=True, text=True).stdout
        return ("spec", c['bits'], c['k'], s, json.loads(o))
    _, split, c, s, seed, nseed = t
    rng = random.Random(nseed); n = rng.randrange(2, c['r'] - 1)
    Q = escape.mul_a(n, tuple(c['P']), c['a'], c['p'])
    o = subprocess.run(["./rho", "solve", str(c['p']), str(c['a']), str(c['r']), str(c['P'][0]), str(c['P'][1]), str(s), str(SOLVES), str(seed), str(Q[0]), str(Q[1]), str(n)], capture_output=True, text=True).stdout
    rows = [json.loads(l) for l in o.splitlines()]
    for rw in rows: assert rw['n'] == n or not rw['ver']
    return ("solve", split, c['bits'], c['k'], s, n, [[rw['ops'], rw['ver'], rw['d']] for rw in rows])
def main(spec_only=False):
    cs = json.load(open("curves.json")); jobs = []
    for i, c in enumerate(cs):
        for s in SVALS:
            jobs.append(("spec", i, c, s, 5000 + 31 * i + s))
            if c['bits'] in SIZES_SOLVE and not spec_only:
                jobs.append(("solve", "test", c, s, 77000 + 13 * i + s, 1234 + i))
                jobs.append(("solve", "fit", c, s, 99000 + 13 * i + s, 4321 + i))
    t0 = time.time()
    with Pool(8) as P: res = P.map(job, jobs, chunksize=1)
    if spec_only:
        old = json.load(open("results.json")); old['results'] = [x for x in old['results'] if x[0] != "spec"] + res; old['seconds'] = round(old['seconds'] + time.time() - t0, 1)
        json.dump(old, open("results.json", "w"), separators=(",", ":"))
    else:
        json.dump(dict(curves=cs, results=res, seconds=round(time.time() - t0, 1)), open("results.json", "w"), separators=(",", ":"))
    print("done", time.time() - t0)
if __name__ == "__main__": main(spec_only=("spec_only" in sys.argv))
