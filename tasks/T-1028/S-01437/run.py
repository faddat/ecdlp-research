import sys, json, math, random, time
from multiprocessing import Pool
sys.path.insert(0, '.')
from multilist import *
cs = json.load(open('curves_src.json'))
# schedules: name -> (d, left coords (scanned), right coords (stored))
SCH = {'d2_bsgs': (2, [1], [0]), 'd3_store1': (3, [0, 1], [2]), 'd3_store2': (3, [0], [1, 2]), 'd4_2p2': (4, [0, 1], [2, 3])}
PLAN = {'d2_bsgs': {24: 40, 28: 40, 32: 40, 36: 40}, 'd3_store1': {24: 40, 28: 40, 32: 20, 36: 10}, 'd3_store2': {24: 40, 28: 40}, 'd4_2p2': {24: 40, 28: 40, 32: 40, 36: 40}}
def job(args):
    ci, name, idx = args
    c = cs[ci]; d, L, R = SCH[name]
    g = generators(c, d); B = lll(relation_lattice(g, c['r'])); Rr = box_radii(B)
    rng = random.Random(1028_000 + ci * 1000 + hash(name) % 997 * 0 + sum(map(ord, name)) * 7 + idx)
    r = c['r']; p = c['p']; P = tuple(c['P'])
    n = rng.randrange(1, r); Q = ec_mul(n, P, p)
    ctr = Ctr(); t0 = time.time()
    nrec, a = mitm_solve(c, Q, (L, R), g, Rr, ctr)
    ok = nrec is not None and ec_mul(nrec, P, p) == Q
    return dict(ci=ci, bits=c['bits'], sched=name, d=d, idx=idx, n=n, Qx=Q[0], rec=nrec, ok=bool(ok), a=a, ops=ctr.ops, mem=ctr.mem, R=Rr,
                V=math.prod(2 * x + 1 for x in Rr), sec=round(time.time() - t0, 2))
if __name__ == '__main__':
    jobs = []
    for name, cells in PLAN.items():
        for bits, cnt in cells.items():
            ci = [i for i, c in enumerate(cs) if c['bits'] == bits][0]
            jobs += [(ci, name, i) for i in range(cnt)]
    jobs.sort(key=lambda j: -(cs[j[0]]['bits'] + (10 if j[1].startswith('d3') else 0)))
    t0 = time.time()
    with Pool(10) as pl: out = pl.map(job, jobs, chunksize=1)
    json.dump(out, open('results.json', 'w'), separators=(',', ':'))
    print(len(out), sum(o['ok'] for o in out), round(time.time() - t0, 1))
