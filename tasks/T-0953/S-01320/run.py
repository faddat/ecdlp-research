import json, math, subprocess, time
from multiprocessing import Pool
SV = (32, 64, 128, 256); NTR = 20
def job(t):
    i, c, s, esc = t
    N = c['r'] / 6; sq = math.sqrt(N); dmax = int((8 if c['bits'] == 36 else 4) * sq)
    o = subprocess.run(["./shared", str(c['p']), str(c['r']), str(c['beta']), str(c['lam']), str(c['P'][0]), str(c['P'][1]), str(s), str(953000 + 7 * i + s + 1000 * esc), str(NTR), str(dmax), str(int(sq)), str(esc)], capture_output=True, text=True)
    return dict(curve=i, bits=c['bits'], s=s, esc=esc, sqrtN=sq, trials=[json.loads(l) for l in o.stdout.splitlines()], table=o.stderr.strip())
if __name__ == "__main__":
    cs = json.load(open("curves.json")); jobs = []
    for i, c in enumerate(cs):
        for s in SV: jobs.append((i, c, s, 1))
        for s in (32, 256): jobs.append((i, c, s, 0))
    t0 = time.time()
    with Pool(8) as P: res = P.map(job, jobs, chunksize=1)
    json.dump(dict(curves=cs, results=res, seconds=round(time.time() - t0, 1)), open("results.json", "w"), separators=(",", ":"))
    print("done", time.time() - t0)
