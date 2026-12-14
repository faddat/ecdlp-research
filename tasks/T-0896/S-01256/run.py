import json, random, time, sys
import psiwalk
SOLVES = 40
def curves():
    cs = []
    for lo, k in ((5000, 2), (30000, 2), (100000, 2), (300000, 2)):
        cs += psiwalk.find_curves(lo, 4 * 10**6, k, seed=lo)
    return cs
def main(out="results.json", solves=SOLVES):
    t = time.time(); cs = curves(); res = []
    for ci, cv in enumerate(cs):
        rows = {"G6": [], "H": []}
        for k in range(solves):
            n = random.Random(1000 * ci + k).randrange(1, cv['r'])
            for var in ("G6", "H"):
                ops, st, walks, nn = psiwalk.solve(cv, var, 7 * k + ci, n)
                assert pow(1, 1) and nn == n or psiwalk.mul(nn, tuple(cv['P']), cv['p']) == psiwalk.mul(n, tuple(cv['P']), cv['p'])
                rows[var].append([n, nn, ops, st, walks])
        res.append(dict(p=cv['p'], b=cv['b'], r=cv['r'], P=list(cv['P']), beta=cv['beta'], lam=cv['lam'], mu=cv['mu'], ordmu=cv['ordmu'], H=cv['H'], rows=rows))
        print(ci, cv['r'], cv['H'], time.time() - t, file=sys.stderr, flush=True)
    json.dump(res, open(out, "w"), separators=(",", ":"))
    return res
if __name__ == "__main__":
    main(); print(json.dumps({"ok": True}))
