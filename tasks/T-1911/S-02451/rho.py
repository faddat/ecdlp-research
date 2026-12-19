import sys, json, random, time, math
from ec import *
J = 32; W = 16; DB = 7; CAP = 20 << DB
def solve(inst, n, seed, maxadds=None):
    p, a, r, P = inst["p"], inst["a"], inst["r"], tuple(inst["P"])
    rng = random.Random(seed)
    setup = Cnt(); walk = Cnt()
    Q = mul(n, P, p, a)
    tab = []
    jr = random.Random(inst["p"] ^ 0x5eed)  # fixed per-curve jump table, same for every target
    for _ in range(J):
        al = jr.randrange(1, r); be = jr.randrange(1, r)
        tab.append((add(mul(al, P, p, a, setup), mul(be, Q, p, a, setup), p, a, setup), al, be))
    seen = {}; adds = 0; dps = 0; restarts = 0; t0 = time.process_time()
    mask = (1 << DB) - 1
    def start():
        al = rng.randrange(r); be = rng.randrange(r)
        X = add(mul(al, P, p, a, setup), mul(be, Q, p, a, setup), p, a, setup)
        return [X, al, be, 0]
    ws = [start() for _ in range(W)]
    limit = maxadds or int(60 * math.sqrt(r) + 50 * (1 << DB) * W)
    while adds < limit:
        for w in ws:
            X, al, be, steps = w
            if X is None: w[:] = start(); continue
            x = X[0]
            Mj, da, db = tab[(x >> DB) % J]
            c0 = walk.add + walk.dbl
            X = add(X, Mj, p, a, walk)
            adds += 1
            al = (al + da) % r; be = (be + db) % r; steps += 1
            w[0] = X; w[1] = al; w[2] = be; w[3] = steps
            if X is not None and (X[0] & mask) == 0:
                dps += 1
                key = X
                if key in seen:
                    a2, b2 = seen[key]
                    if (be - b2) % r != 0:
                        nn = (a2 - al) * pow(be - b2, -1, r) % r
                        if mul(nn, P, p, a) == Q:
                            return dict(n=n, found=nn, ok=True, adds=walk.add, dbls=walk.dbl, setup_add=setup.add, setup_dbl=setup.dbl, dps=len(seen), restarts=restarts, cpu=time.process_time() - t0, table=len(seen))
                else:
                    seen[key] = (al, be)
                w[:] = start(); restarts += 0
            elif steps > CAP:
                w[:] = start(); restarts += 1
    return dict(n=n, found=None, ok=False, adds=walk.add, dbls=walk.dbl, setup_add=setup.add, setup_dbl=setup.dbl, dps=len(seen), restarts=restarts, cpu=time.process_time() - t0, table=len(seen))
