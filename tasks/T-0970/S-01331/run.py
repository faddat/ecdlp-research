import json, subprocess, sys, math
from concurrent.futures import ThreadPoolExecutor
cs = json.load(open("curves.json")); LW = [20, 24, 28, 32]; NT = 30; NF = int(sys.argv[1]) if len(sys.argv) > 1 else 120
def call(ci, v, logw, s, db, K, ns, seed):
    c = cs[ci]
    o = subprocess.run(['./kang', str(c['p']), str(c['r']), str(c['P'][0]), str(c['P'][1]), str(c['b']), str(v), str(logw), str(s), str(db), str(K), str(ns), str(seed)], capture_output=True, text=True).stdout
    rows = [json.loads(l) for l in o.splitlines()]
    for r_ in rows: r_.update(curve=ci, v=v, logw=logw, s=s, db=db, K=K)
    return rows
def sstar(logw, v):
    w = 2 ** logw; tgt = (0.5 if v == 0 else 0.1) * math.sqrt(w); s = 2
    while (2 ** s - 1) / s < tgt: s += 1
    return s
def grid(v, logw):
    ss = sstar(logw, v); g = []
    if v == 0:
        for s in range(ss - 1, ss + 3):
            for db in sorted({max(1, logw // 2 - d) for d in (10, 8, 6, 4)}):
                for K in (2, 8): g.append((s, db, K))
    else:
        for s in range(ss - 2, ss + 3):
            for db in (2, 3, 4, 6, 8): g.append((s, db, 1))
    return g
def startcost(logw): return 1.5 * logw + 1
def total(rows, logw):
    ok = sum(1 for x in rows if x['ver'] and not x['cens'])
    return sum(x['ops'] + startcost(logw) * x['starts'] for x in rows) / ok if ok else float('inf')
if __name__ == "__main__":
    phase = sys.argv[2]
    if phase == "tune":
        jobs = [(ci, v, lw, s, db, K) for ci in range(3) for lw in LW for v in (0, 1) for (s, db, K) in grid(v, lw)]
        with ThreadPoolExecutor(8) as ex: res = list(ex.map(lambda j: call(*j, NT, 777000 + hash(j) % 100000), jobs))
        json.dump([r_ for rows in res for r_ in rows], open("tune.json", "w"), separators=(',', ':'))
        best = {}
        for rows in res:
            if not rows: continue
            r0 = rows[0]; key = (r0['curve'], r0['logw'], r0['v']); t = total(rows, r0['logw'])
            if key not in best or t < best[key][0]: best[key] = (t, r0['s'], r0['db'], r0['K'])
        json.dump({f"{k[0]},{k[1]},{k[2]}": list(v) for k, v in best.items()}, open("best.json", "w"))
        print("tuned", len(best))
    else:
        best = json.load(open("best.json")); jobs = []
        for key, (t, s, db, K) in best.items():
            ci, lw, v = map(int, key.split(','))
            for ch in range(NF // 30): jobs.append((ci, v, lw, s, db, K, 30, 31000 + ci * 1000 + lw * 10 + v * 5 + ch))
        for ci in range(3):
            c = cs[ci]; db = int(round(math.log2(0.05 * math.sqrt(c['r']))))
            for ch in range(NF // 10): jobs.append((ci, 2, 0, 64, db, 1, 10, 52000 + ci * 100 + ch))
        jobs.sort(key=lambda j: -(j[1] == 2) * 100 - j[0])
        with ThreadPoolExecutor(8) as ex: res = list(ex.map(lambda j: call(*j), jobs))
        json.dump([r_ for rows in res for r_ in rows], open("final.json", "w"), separators=(',', ':'))
        print("final done", sum(len(r_) for r_ in res))
