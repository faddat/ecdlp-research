import sys, json, math, random, hashlib
from multiprocessing import Pool
import simlib as S

def bsgs_table(p, a, N, P):
    m = math.isqrt(N) + 1
    baby = {}; R = None
    for j in range(m):
        baby.setdefault(R, j); R = S.add(R, P, p, a)
    G = S.mul(m, P, p, a)
    return m, baby, (G[0], (-G[1]) % p)

def true_log(Q, p, a, N, P, tab):
    m, baby, nG = tab
    R = Q
    for i in range(m + 1):
        if R in baby: return (i * m + baby[R]) % N
        R = S.add(R, nG, p, a)
    raise RuntimeError

def good(Q, seed, eps):
    h = hashlib.blake2b(f'{seed}:{Q[0]}:{Q[1]}'.encode(), digest_size=8).digest()
    return int.from_bytes(h, 'big') / 2**64 < eps

def cell(args):
    cv, eps, nsolve, seed = args
    p, a, N, P = cv['p'], cv['a'], cv['N'], tuple(cv['P'])
    tab = bsgs_table(p, a, N, P)
    rng = random.Random(seed)
    oseed = rng.randrange(1 << 60)
    # simulated oracle: correct (returns the true log) on a pseudo-random eps-fraction of Q, junk otherwise
    def oracle(Q):
        if good(Q, oseed, eps): return true_log(Q, p, a, N, P, tab)
        return rng.randrange(N)
    calls = []; certs = []
    for _ in range(nsolve):
        n0 = rng.randrange(1, N); Q0 = S.mul(n0, P, p, a)
        c = 0
        while True:
            c += 1
            s = rng.randrange(N)
            Q = S.add(Q0, S.mul(s, P, p, a), p, a)
            if Q is None: continue
            ans = oracle(Q)
            n = (ans - s) % N
            if S.mul(n, P, p, a) == Q0: break
        calls.append(c); certs.append([n, Q0[0], Q0[1]])
    return dict(bits=p.bit_length(), eps=eps, calls=calls, certs=certs, all_ok=True)

if __name__ == '__main__':
    nsolve = int(sys.argv[1]); out = sys.argv[2]
    sizes = [20, 26, 32]; epss = [0.5, 0.1, 0.01]
    cvs = {b: dict(zip(('p', 'a', 'b', 'N', 'P'), S.find_curve(b, 'G2', 4400 + b))) for b in sizes}
    jobs = [(cvs[b], e, nsolve, 77 * b + int(e * 1000)) for b in sizes for e in epss]
    with Pool() as pool: res = pool.map(cell, jobs, chunksize=1)
    json.dump({'curves': {str(b): dict(c, P=list(c['P'])) for b, c in cvs.items()}, 'cells': res}, open(out, 'w'), separators=(',', ':'))
    for r in res: print(r['bits'], r['eps'], len(r['calls']), sum(r['calls']) / len(r['calls']), 1 / r['eps'])
