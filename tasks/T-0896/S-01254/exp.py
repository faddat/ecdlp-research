import sys, json, math, random
from multiprocessing import Pool
import simlib as S

CURVES = [(19441, 1), (529987, 1), (29881, 5), (26113, 5), (12799, 1), (13711, 5), (63097, 1), (49057, 1)]

def prim_root(p):
    fs = [q for q in range(2, math.isqrt(p-1) + 2) if (p-1) % q == 0 and S.isprime(q)]
    n = p - 1
    pr = set()
    for q in fs:
        pr.add(q)
        while n % q == 0: n //= q
    if n > 1: pr.add(n)
    g = 2
    while any(pow(g, (p-1)//q, p) == 1 for q in pr): g += 1
    return g

def curve(p, i, census):
    row = [r for r in census if r[0] == p and r[1] == i][0]
    _, _, r, lam, om, on, idx = row
    g = prim_root(p); beta = pow(g, (p-1)//3, p); b = pow(g, i, p)
    rng = random.Random(p)
    while True:
        x = rng.randrange(1, p); y = S.sqrt_mod(x**3 + b, p)
        if y: P = (x, y); break
    assert S.mul(r, P, p, 0) is None
    mu = (1 + 2*lam) % r
    assert S.mul(lam, P, p, 0) == (beta*P[0] % p, P[1])
    # m = order of mu modulo <-lam>
    sext = {1, r-1, lam, r-lam, lam*lam % r, (-lam*lam) % r}
    m = 1; v = mu
    while v not in sext: v = v * mu % r; m += 1
    return dict(p=p, b=b, r=r, lam=lam, beta=beta, mu=mu, om=om, m=m, H=6*m, P=P)

def solve(args):
    cv, variant, seed = args
    p, r, lam, beta, mu, m, P = cv['p'], cv['r'], cv['lam'], cv['beta'], cv['mu'], cv['m'], cv['P']
    rng = random.Random(seed)
    rep6 = S.make_rep(p, r, 'G6', beta, lam)
    b2 = beta * beta % p
    nb = 1 if variant == 'G6' else m
    cost_step = 1 if variant == 'G6' else m   # 1 jump add + (m-1) psi additions
    mupow = [pow(mu, k, r) for k in range(nb)]
    def canon(R):
        best = None; ops = 0
        cur = R
        for k in range(nb):
            if k:
                phi1 = (beta*cur[0] % p, cur[1]); phi2 = (b2*cur[0] % p, (-cur[1]) % p)
                cur = S.add(phi1, phi2, p, 0); ops += 1
                if cur is None: return None, 0, ops
            pt, s = rep6(cur)
            cand = (pt, s * mupow[k] % r)
            if best is None or cand[0] < best[0]: best = cand
        return best[0], best[1], ops
    n = rng.randrange(1, r); Q = S.mul(n, P, p, 0)
    J = 16
    jumps = []
    for _ in range(J):
        s, t = rng.randrange(1, r), rng.randrange(1, r)
        jumps.append((S.add(S.mul(s, P, p, 0), S.mul(t, Q, p, 0), p, 0), s, t))
    H = 6 * (1 if variant == 'G6' else m)
    dpbits = max(1, int(math.log2(math.sqrt(r / H) / 8)))
    mask = (1 << dpbits) - 1
    cap = 40 * (1 << dpbits)
    ops = 0; steps = 0; dps = {}
    while True:
        c0, d0 = rng.randrange(r), rng.randrange(r)
        R = S.add(S.mul(c0, P, p, 0), S.mul(d0, Q, p, 0), p, 0); ops += 2
        if R is None: continue
        pt, f, o = canon(R); ops += o
        if pt is None: continue
        c, d = c0 * f % r, d0 * f % r
        hist = [pt]; w = 0
        while w < cap:
            if pt[0] & mask == 0:
                if pt in dps:
                    c1, d1 = dps[pt]
                    if (d1 - d) % r and (c, d) != (c1, d1):
                        cand = (c - c1) * pow(d1 - d, -1, r) % r
                        return cv['p'], variant, ops, steps, S.mul(cand, P, p, 0) == Q
                else: dps[pt] = (c, d)
                break
            h = (pt[0] ^ (pt[0] >> 7)) % J
            tries = 0
            while True:
                jp, s, t = jumps[(h + tries) % J]
                q = S.add(pt, jp, p, 0); ops += 1
                if q is None: q = pt; npt, f, o = q, 1, 0
                else: npt, f, o = canon(q); ops += o
                if npt is None: npt, f = pt, 1
                if npt not in hist[-8:] or tries >= 6: break
                tries += 1
            c, d = (c + s) * f % r, (d + t) * f % r
            pt = npt; hist.append(pt); w += 1; steps += 1
            if len(hist) > 32: del hist[:16]

if __name__ == '__main__':
    nsolve = int(sys.argv[1]); out = sys.argv[2]
    census = json.load(open('cen_all.json'))['rows']
    cvs = [curve(p, i, census) for p, i in CURVES]
    jobs = [(cv, v, 1000 * k + j) for k, cv in enumerate(cvs) for v in ('G6', 'H') for j in range(nsolve)]
    with Pool() as pool: res = pool.map(solve, jobs, chunksize=1)
    json.dump({'curves': [{k: (list(v) if isinstance(v, tuple) else v) for k, v in cv.items()} for cv in cvs],
               'solves': [[p, v, o, s, bool(ok)] for p, v, o, s, ok in res]}, open(out, 'w'))
    print('verified', sum(1 for r in res if r[4]), len(res))
