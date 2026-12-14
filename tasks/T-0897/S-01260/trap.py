import sys, json, math, random
from multiprocessing import Pool
import simlib as S

def setup(bits):
    p, a, b, N, P = S.find_curve(bits, 'G2', 7000 + bits)
    return dict(p=p, a=a, b=b, N=N, P=P)

def make(cv, m, seed):
    p, a, N, P = cv['p'], cv['a'], cv['N'], tuple(cv['P'])
    rng = random.Random(seed)
    jumps = []
    for _ in range(m):
        s = rng.randrange(1, N); jumps.append((S.mul(s, P, p, a), s))
    return rng, jumps

def rep(pt, p):
    x, y = pt
    return (pt, 1) if y <= p - y else ((x, p - y), -1)

def trap_cell(args):
    cv, m, nsteps, seed = args
    p, a, N, P = cv['p'], cv['a'], cv['N'], tuple(cv['P'])
    rng, jumps = make(cv, m, seed)
    cyc = {}; esc = 0; steps = 0; restarts = 0
    def fresh():
        while True:
            R = S.mul(rng.randrange(1, N), P, p, a)
            if R: return rep(R, p)[0]
    W = 150
    pt = fresh(); seen = {pt[0]: 0}; recent = [pt[0]]; w = 0
    while steps < nsteps:
        h = (pt[0] ^ (pt[0] >> 7)) % m
        q = S.add(pt, jumps[h][0], p, a)
        if q is None:
            pt = fresh(); seen = {pt[0]: 0}; recent = [pt[0]]; w = 0; restarts += 1; continue
        nq = rep(q, p)[0]
        if len(recent) >= 2 and nq[0] == recent[-2]:
            esc += 1
            q = S.add(pt, jumps[(h + 1) % m][0], p, a)
            if q is None:
                pt = fresh(); seen = {pt[0]: 0}; recent = [pt[0]]; w = 0; restarts += 1; continue
            nq = rep(q, p)[0]
        steps += 1; w += 1
        pt = nq
        if pt[0] in seen:
            L = w - seen[pt[0]]
            key = str(L) if L <= 16 else 'long'
            cyc[key] = cyc.get(key, 0) + 1
            pt = fresh(); seen = {pt[0]: 0}; recent = [pt[0]]; w = 0; restarts += 1
            continue
        seen[pt[0]] = w; recent.append(pt[0])
        if len(recent) > 4: recent.pop(0)
        if w >= W:
            pt = fresh(); seen = {pt[0]: 0}; recent = [pt[0]]; w = 0; restarts += 1
    return dict(bits=cv['p'].bit_length(), m=m, steps=steps, esc2=esc, cycles=cyc, restarts=restarts)

def solve_check(args):
    cv, m, seed = args
    p, a, N, P = cv['p'], cv['a'], cv['N'], tuple(cv['P'])
    rng, _ = make(cv, m, seed)
    n = rng.randrange(1, N); Q = S.mul(n, P, p, a)
    jumps = []
    for _ in range(m):
        s, t = rng.randrange(1, N), rng.randrange(1, N)
        jumps.append((S.add(S.mul(s, P, p, a), S.mul(t, Q, p, a), p, a), s, t))
    mask = (1 << max(1, int(math.log2(math.sqrt(N) / 16)))) - 1
    cap = 40 * (mask + 1); dps = {}
    while True:
        c0, d0 = rng.randrange(N), rng.randrange(N)
        R = S.add(S.mul(c0, P, p, a), S.mul(d0, Q, p, a), p, a)
        if R is None: continue
        pt, sg = rep(R, p); c, d = c0 * sg % N, d0 * sg % N
        hist = [pt[0]]; w = 0
        while w < cap:
            if pt[0] & mask == 0:
                if pt in dps:
                    c1, d1 = dps[pt]
                    if (d1 - d) % N and (c, d) != (c1, d1):
                        cand = (c - c1) * pow(d1 - d, -1, N) % N
                        return S.mul(cand, P, p, a) == Q
                else: dps[pt] = (c, d)
                break
            h = (pt[0] ^ (pt[0] >> 7)) % m
            jp, s, t = jumps[h]
            q = S.add(pt, jp, p, a); q = q or pt
            nq, sg = rep(q, p)
            if len(hist) >= 2 and nq[0] == hist[-2]:
                jp, s, t = jumps[(h + 1) % m]
                q = S.add(pt, jp, p, a) or pt
                nq, sg = rep(q, p)
            c, d = (c + s) * sg % N, (d + t) * sg % N
            pt = nq; hist.append(pt[0]); w += 1
            if len(hist) > 8: hist.pop(0)

if __name__ == '__main__':
    scale = float(sys.argv[1]); out = sys.argv[2]
    sizes = [20, 24, 28]; ms = [8, 16, 32, 64]
    cvs = {b: setup(b) for b in sizes}
    jobs = [(cvs[b], m, int(min(3e6, 4e5 * (m / 8) ** 2) * scale), 31 * b + m) for b in sizes for m in ms]
    with Pool() as pool:
        res = pool.map(trap_cell, jobs, chunksize=1)
        sv = pool.map(solve_check, [(cvs[b], m, 900 + 17 * i + b + m) for b in sizes for m in ms for i in range(10)], chunksize=1)
    json.dump({'curves': {str(b): dict(p=c['p'], a=c['a'], b=c['b'], N=c['N'], P=list(c['P'])) for b, c in cvs.items()},
               'cells': res, 'solves_verified': [sum(sv), len(sv)]}, open(out, 'w'))
    print('solves', sum(sv), len(sv))
    for r in res:
        t4 = r['cycles'].get('4', 0); print(r['bits'], r['m'], r['steps'], 'traps4', t4, 'c_hat', round(t4 / r['steps'] * r['m'] ** 2, 3), r['cycles'])
