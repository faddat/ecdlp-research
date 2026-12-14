"""T-0856: G6 class-walk capacity and short-cycle fraction versus step-table size L, with/without lookahead.
Capacity T = number of distinct G6 classes visited before the first revisit of a class (walk stops at first repeat
or after cap steps). Class of (x,y) = {(beta^i x, +-y)}; key = (min_i beta^i x, min(y, p-y))."""
import random, math, json, sys, time
from multiprocessing import Pool
sys.path.insert(0, ".")
from tradeoff_lib import make_curve, add, mul
def cube_root_unity(p, rng):
    while True:
        g = rng.randrange(2, p - 1)
        b = pow(g, (p - 1) // 3, p)
        if b != 1: return b
def capacity(args):
    p, n, b, P, beta, L, lookahead, seed, nstarts, cap = args
    rng = random.Random(seed)
    beta2 = beta * beta % p
    s = [rng.randrange(1, n // 3) for _ in range(L)]
    jumps = [mul(si, P, p) for si in s]
    def canon(pt):
        x, y = pt
        xc = min(x, x * beta % p, x * beta2 % p)
        yc = y if y <= p - y else p - y
        return (xc, yc)
    res = []
    for _ in range(nstarts):
        C = canon(mul(rng.randrange(1, n), P, p))
        seen = {C}
        recent = [C]
        steps = 0
        while steps < cap:
            xc = C[0]
            j = ((xc * 0x9E3779B97F4A7C15) >> 24) % L
            nxt = None
            tries = 1 if not lookahead else L
            for t in range(tries):
                jj = (j + t) % L
                Rn = add(C, jumps[jj], p)
                if Rn is None: continue
                cn = canon(Rn)
                if lookahead and cn in recent[-4:]: continue
                nxt = cn; break
            if nxt is None: break
            C = nxt
            if C in seen: break
            seen.add(C); recent.append(C)
            if len(recent) > 8: recent = recent[-8:]
            steps += 1
        res.append(len(seen))
    return res
