#!/usr/bin/env python3
"""Independent pure-Python reference for g6.c (T-1618), written from the stated rules rather than
from the C source layout: plain modular arithmetic, with the Montgomery representative
x*2^64 mod p reproduced only where the canonical choice compares representatives (A=6).
Used to cross-check complete runs of the C engine bit for bit."""
import sys

M64 = (1 << 64) - 1
def splitmix(x):
    x = (x + 0x9E3779B97F4A7C15) & M64
    x = ((x ^ (x >> 30)) * 0xBF58476D1CE4E5B9) & M64
    x = ((x ^ (x >> 27)) * 0x94D049BB133111EB) & M64
    return x ^ (x >> 31)

class Rng:
    def __init__(self, seed): self.s = seed & M64
    def next(self):
        self.s = (self.s * 6364136223846793005 + 1442695040888963407) & M64
        return splitmix(self.s)

def run(A, emode, p, a, b, beta, r, lam, Px, Py, Qx, Qy, J, DB, capmult, escw, seed, maxadds,
        mtab=1, jseed=None, walkers=16, hist=16, jtab=1024):
    escw = max(0, min(escw, hist))
    def add(P, Q):
        if P is None: return Q
        if Q is None: return P
        x1, y1 = P; x2, y2 = Q
        if x1 == x2:
            if (y1 + y2) % p == 0: return None
            lamv = (3*x1*x1 + a) % p * pow(2*y1 % p, -1, p) % p
        else:
            lamv = (y2 - y1) % p * pow((x2 - x1) % p, -1, p) % p
        x3 = (lamv*lamv - x1 - x2) % p
        return (x3, (lamv*(x1 - x3) - y1) % p)
    def mul(k, P):
        R = None
        while k:
            if k & 1: R = add(R, P)
            P = add(P, P); k >>= 1
        return R
    R64 = (1 << 64) % p
    mrep = lambda x: x * R64 % p          # Montgomery representative, for ordering only
    half = (p - 1) // 2

    def canon(pt, ea, eb):
        x, y = pt
        a3 = 0
        if A == 6:
            cands = [(mrep(x), 0), (mrep(beta*x % p), 1), (mrep(beta*beta % p * x % p), 2)]
            _, a3 = min(cands)
            x = [x, beta*x % p, beta*beta % p * x % p][a3]
        if y > half:
            y = (-y) % p
            s = -1
        else:
            s = 1
        if a3:
            L = pow(lam, a3, r)
            ea = ea * L % r; eb = eb * L % r
        if s < 0:
            ea = (r - ea) % r; eb = (r - eb) % r
        return (x, y), ea, eb

    rng = Rng(seed)
    # A second stream builds the jump tables, so that changing the number of independent
    # tables does not shift the stream that draws walker starts and random escapes.
    jrng = Rng((seed if jseed is None else jseed) ^ 0x9E3779B97F4A7C15)
    mtab = max(1, min(16, mtab))
    jpt = []; jc = []; jd = []
    for _ in range(mtab):
        gp = []; gc = []; gd = []
        for _ in range(jtab):      # full table per group; only the first J are used
            c = jrng.next() % r; d = jrng.next() % r
            gc.append(c); gd.append(d)
            gp.append(add(mul(c, (Px, Py)), mul(d, (Qx, Qy))))
        jpt.append(gp); jc.append(gc); jd.append(gd)

    W = [None]*walkers; EA = [0]*walkers; EB = [0]*walkers
    H = [[0]*hist for _ in range(walkers)]; HN = [0]*walkers
    since = [0]*walkers; esc = [0]*walkers; prevhit = [0]*walkers
    restarts = 0
    def reseed(j):
        nonlocal restarts
        ca = rng.next() % r; cb = rng.next() % r
        S = add(mul(ca, (Px, Py)), mul(cb, (Qx, Qy)))
        pt, ea, eb = canon(S, ca, cb)
        W[j] = pt; EA[j] = ea; EB[j] = eb; HN[j] = 0; since[j] = 0; esc[j] = 0; prevhit[j] = 0
        restarts += 1
    for j in range(walkers): reseed(j)

    cap = capmult << DB; dpmask = (1 << DB) - 1
    adds = dps = escapes = capped = degen = entries = useless = 0
    lagc = [0]*(hist+1); lage = [0]*(hist+1); dp = {}
    solved = 0; kout = 0
    while adds < maxadds and not solved:
        idx = [0]*walkers
        for j in range(walkers):
            i0 = splitmix(W[j][0]) % J
            i = i0
            if esc[j]:
                if emode == 2:
                    i = (i0 + 1) % J
                else:
                    h = splitmix(W[j][0] ^ 0xA5A5A5A5A5A5A5A5) if emode == 0 else rng.next()
                    d2 = h % (J - 1)
                    i = d2 + 1 if d2 >= i0 else d2
                esc[j] = 0; escapes += 1
            idx[j] = i
        for j in range(walkers):
            i = idx[j]; gq = j % mtab
            if W[j][0] == jpt[gq][i][0]:
                degen += 1; reseed(j); continue
            nxt = add(W[j], jpt[gq][i])
            adds += 1
            ea = (EA[j] + jc[gq][i]) % r; eb = (EB[j] + jd[gq][i]) % r
            pt, ea, eb = canon(nxt, ea, eb)
            W[j] = pt; EA[j] = ea; EB[j] = eb; since[j] += 1
            hit = 0
            for L in range(2, hist+1):
                if HN[j] >= L and H[j][(HN[j]-L) % hist] == pt[0]: hit = L; break
            H[j][HN[j] % hist] = pt[0]; HN[j] += 1
            if hit:
                lagc[hit] += 1
                if not prevhit[j]: lage[hit] += 1
                if hit <= escw: esc[j] = 1
            prevhit[j] = 1 if hit else 0
            if (pt[0] & dpmask) == 0:
                dps += 1
                if pt[0] in dp:
                    oa, ob = dp[pt[0]]
                    if ob == eb:
                        useless += 1
                    else:
                        kout = (ea - oa) % r * pow((ob - eb) % r, -1, r) % r
                        solved = 1; break
                else:
                    dp[pt[0]] = (ea, eb); entries += 1
                since[j] = 0
            if since[j] > cap: capped += 1; reseed(j)
    return ([solved, kout, adds, dps, entries, useless, escapes, capped, restarts, degen]
            + lagc[2:hist+1] + lage[2:hist+1])

if __name__ == '__main__':
    v = [int(x) for x in sys.argv[1:]]
    print('\t'.join(str(x) for x in run(*v)))
