import json, math, sys, random
from common import *
random.seed(1751)
def cls_index(r, q, kind):
    # class index e = |H|/|Haut| for given r, both roots handled by caller
    pass
out = []
E = int(sys.argv[1])
units_w = [(1,0),(-1,0),(0,1),(0,-1),(-1,-1),(1,1)]   # +-1, +-w, +-w^2 = -1-w
units_i = [(1,0),(-1,0),(0,1),(0,-1)]
psi_w = (1,-1)    # 1 - w
psi_i = (1,1)     # 1 + i
for kind, psi, units, mulf, normf, powf, q in (("j0", psi_w, units_w, emul, enorm, epow, 3), ("j1728", psi_i, units_i, gmul, gnorm, gpow, 4)):
    for e in range(1, E+1):
        pe = powf(psi, e)
        seen = set()
        for z in units:
            el = mulf(z, pe); el = (el[0]-1, el[1])
            if el == (0,0): continue
            n = normf(el)
            fs, rest = factor(n)
            for p in fs:
                if p > 100 and p % q == 1 and p not in seen:
                    seen.add(p); out.append((kind, e, list(z), p))
    print(kind, "done", len(out), flush=True)
json.dump(out, open("extremal.json", "w"))
