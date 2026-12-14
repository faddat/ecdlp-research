import sys, json, math, random
from multiprocessing import Pool
import simlib as S

def curve(bits, seed):
    rng = random.Random(seed)
    while True:
        p, a, b, N, P = S.find_curve(bits, 'G6', rng.randrange(1 << 30))
        if p % 12 == 7: return p, a, b, N, P

def solve(args):
    bits, seed, cv = args
    p, a, b, N, P = cv
    rng = random.Random(seed)
    beta, lam = S.setup_group(p, a, b, N, P, 'G6')
    rep = S.make_rep(p, N, 'G6', beta, lam)
    J = 16
    n = rng.randrange(1, N); Q = S.mul(n, P, p, a)
    jumps = []
    for _ in range(J):
        s, t = rng.randrange(1, N), rng.randrange(1, N)
        jumps.append((S.add(S.mul(s, P, p, a), S.mul(t, Q, p, a), p, a), s, t))
    dpbits = max(1, int(math.log2(math.sqrt(N / 6) / 24)))
    mask = (1 << dpbits) - 1
    cap = 40 * (1 << dpbits)
    ops = 0; dps = {}
    while True:
        c0, d0 = rng.randrange(N), rng.randrange(N)
        R = S.add(S.mul(c0, P, p, a), S.mul(d0, Q, p, a), p, a)
        ops += 2
        if R is None: continue
        pt, m = rep(R); c, d = c0 * m % N, d0 * m % N
        hist = [pt]; steps = 0
        while steps < cap:
            if pt[0] & mask == 0:
                if pt in dps:
                    c1, d1 = dps[pt]
                    if (d1 - d) % N and (c, d) != (c1, d1):
                        cand = (c - c1) * pow(d1 - d, -1, N) % N
                        return bits, ops, S.mul(cand, P, p, a) == Q
                else: dps[pt] = (c, d)
                break
            h = (pt[0] ^ (pt[0] >> 7)) % J
            tries = 0
            while True:
                jp, s, t = jumps[(h + tries) % J]
                q = S.add(pt, jp, p, a); ops += 1
                if q is None: q = pt
                r, m = rep(q)
                if r not in hist[-8:] or tries >= 6: break
                tries += 1
            c, d = (c + s) * m % N, (d + t) * m % N
            pt = r; hist.append(r); steps += 1
            if len(hist) > 32: del hist[:16]

if __name__ == '__main__':
    nsolve = int(sys.argv[1]); out = sys.argv[2]
    sizes = [24, 28, 32, 36]
    curves = {b: curve(b, 5000 + b) for b in sizes}
    jobs = [(b, 100 * b + i, curves[b]) for b in sizes for i in range(nsolve)]
    with Pool() as pool: res = pool.map(solve, jobs, chunksize=1)
    json.dump({'curves': {str(b): [curves[b][0], curves[b][1], curves[b][2], curves[b][3], list(curves[b][4])] for b in sizes},
               'solves': [[b, o, bool(v)] for b, o, v in res]}, open(out, 'w'))
    print('done', sum(1 for r in res if r[2]), len(res))
