import sys, json, random, math
from multiprocessing import Pool

def isprime(n):
    if n < 2: return False
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % q == 0: return n == q
    d = n-1; s = 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x = pow(a, d, n)
        if x in (1, n-1): continue
        for _ in range(s-1):
            x = x*x % n
            if x == n-1: break
        else: return False
    return True

def add(P, Q, p, a):
    if P is None: return Q
    if Q is None: return P
    x1, y1 = P; x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0: return None
        l = (3*x1*x1 + a) * pow(2*y1, -1, p) % p
    else:
        l = (y2-y1) * pow(x2-x1, -1, p) % p
    x3 = (l*l - x1 - x2) % p
    return (x3, (l*(x1-x3) - y1) % p)

def mul(k, P, p, a):
    R = None
    while k:
        if k & 1: R = add(R, P, p, a)
        P = add(P, P, p, a); k >>= 1
    return R

def sqrt_mod(n, p):
    n %= p
    if n == 0: return 0
    if pow(n, (p-1)//2, p) != 1: return None
    if p % 4 == 3: return pow(n, (p+1)//4, p)
    q = p-1; s = 0
    while q % 2 == 0: q //= 2; s += 1
    z = 2
    while pow(z, (p-1)//2, p) == 1: z += 1
    m, c, t, r = s, pow(z, q, p), pow(n, q, p), pow(n, (q+1)//2, p)
    while t != 1:
        i = 0; tt = t
        while tt != 1: tt = tt*tt % p; i += 1
        b = pow(c, 1 << (m-i-1), p)
        m, c, t, r = i, b*b % p, t*b*b % p, r*b % p
    return r

def rand_point(p, a, b, rng):
    while True:
        x = rng.randrange(p)
        y = sqrt_mod(x**3 + a*x + b, p)
        if y is not None: return (x, y)

def order_bsgs(p, a, b, rng):
    # unique group order in Hasse interval via BSGS on a random point
    P = rand_point(p, a, b, rng)
    lo = p + 1 - 2*math.isqrt(p) - 2; hi = p + 1 + 2*math.isqrt(p) + 2
    m = math.isqrt(hi - lo) + 1
    base = mul(lo, P, p, a)
    baby = {}
    R = base
    for j in range(m):
        baby.setdefault(R, []).append(j); R = add(R, P, p, a)
    G = mul(m, P, p, a)
    nG = None if G is None else (G[0], (-G[1]) % p)
    cands = set()
    R = None  # R = -i*G ... search i: lo + j + i*m ... point at lo+j+i*m == O  <=> base + jP = -i*mP
    T = None
    for i in range(m + 1):
        key = T
        if key in baby:
            for j in baby[key]: cands.add(lo + j + i*m)
        T = add(T, nG, p, a) if nG else T
    # T tracks -i*G; condition base + jP == -i*G ... i.e. points equal: baby key == T
    return cands

def find_curve(bits, fam, seed):
    rng = random.Random(seed)
    while True:
        p = rng.randrange(1 << (bits-1), 1 << bits)
        if not isprime(p): continue
        if fam == 'G6':
            if p % 3 != 1: continue
            # p = A^2 + 3B^2
            A = None
            for B in range(1, math.isqrt(p//3) + 1):
                t = p - 3*B*B; s = math.isqrt(t)
                if s*s == t: A = s; break
            if A is None: continue
            traces = {2*A, -2*A, A+3*B, -(A+3*B), A-3*B, -(A-3*B)}
            for _ in range(30):
                b = rng.randrange(1, p)
                P = rand_point(p, 0, b, rng)
                for t in traces:
                    N = p + 1 - t
                    if isprime(N) and N > 1000 and mul(N, P, p, 0) is None and N != p:
                        return p, 0, b, N, P
        else:
            for _ in range(60):
                a = rng.randrange(1, p); b = rng.randrange(1, p)
                if (4*a**3 + 27*b*b) % p == 0: continue
                c = order_bsgs(p, a, b, rng)
                if len(c) != 1: continue
                N = next(iter(c))
                if not isprime(N) or N == p: continue
                P = rand_point(p, a, b, rng)
                if mul(N, P, p, a) is None:
                    return p, a, b, N, P

def setup_group(p, a, b, N, P, fam):
    if fam == 'G2': return 1, [1, N-1]
    # find beta (cube root of unity mod p) and lambda with [lambda]P=(beta x, y)
    g = 2
    while True:
        beta = pow(g, (p-1)//3, p)
        if beta != 1: break
        g += 1
    for bt in (beta, beta*beta % p):
        for lam in range(1, 1):
            pass
    # lam^2+lam+1=0 mod N
    d = sqrt_mod(-3, N)
    for lam in ((-1 + d) * pow(2, -1, N) % N, (-1 - d) * pow(2, -1, N) % N):
        R = mul(lam, P, p, a)
        for bt in (beta, beta*beta % p):
            if R == (bt*P[0] % p, P[1]):
                return bt, lam
    raise RuntimeError('lambda')

def make_rep(p, N, fam, beta, lam):
    if fam == 'G2':
        def rep(pt):
            x, y = pt
            if y <= p - y: return pt, 1
            return (x, p-y), N-1
        return rep
    b2 = beta*beta % p
    l2 = lam*lam % N
    nl = N - lam; nl2 = N - l2
    def rep(pt):
        x, y = pt; ny = p - y
        c = [((x, y), 1), ((x, ny), N-1),
             ((beta*x % p, y), lam), ((beta*x % p, ny), nl),
             ((b2*x % p, y), l2), ((b2*x % p, ny), nl2)]
        return min(c)
    return rep

WINDOW_FULL = 8

def step_fn(p, a, N, jumps, J, rep, regime):
    def step(pt, mu, w, hist):
        h = (pt[0] ^ (pt[0] >> 7)) % J
        tries = 0
        while True:
            jp, js = jumps[(h + tries) % J]
            q = add(pt, jp, p, a)
            if q is None: q = pt
            r, m = rep(q)
            nmu = mu * m % N; nw = (w + js) * m % N
            if regime == 'unescaped': break
            if regime == 'esc2':
                bad = len(hist) >= 2 and r == hist[-2]
            else:
                bad = r in hist[-WINDOW_FULL:]
            if not bad or tries >= 6: break
            tries += 1
        hist.append(r)
        if len(hist) > 32: del hist[:16]
        return r, nmu, nw
    return step

def combo(args):
    bits, fam, regime, nb, seed = args
    rng = random.Random(seed * 7919 + bits)
    p, a, b, N, P = find_curve(bits, fam, seed)
    beta, lam = setup_group(p, a, b, N, P, fam)
    rep = make_rep(p, N, fam, beta, lam)
    g = 2 if fam == 'G2' else 6
    J = 32
    jumps = []
    for _ in range(J):
        s = rng.randrange(1, N)
        jumps.append((mul(s, P, p, a), s))
    step = step_fn(p, a, N, jumps, J, rep, regime)
    sq = math.sqrt(N)
    Ms = (1, 4, 16); rhos = (0.25, 0.5, 1, 2, 4, 8)
    Dmax = int(max(rhos) * math.sqrt(max(Ms) * N))
    # shared table: 64-step walks from random aP, store rep -> (first index, t)
    table = {}
    idx = 0
    while idx < Dmax:
        t0 = rng.randrange(1, N)
        pt, m0 = rep(mul(t0, P, p, a))
        mu, w = 0, t0 * m0 % N
        hist = [pt]
        for _ in range(64):
            if pt not in table: table[pt] = (idx, w)
            idx += 1
            pt, mu, w = step(pt, mu, w, hist)
            if idx >= Dmax: break
    cells = []
    certs = []
    nver = nfail = 0
    for M in Ms:
        for rho in rhos:
            D = int(rho * math.sqrt(M * N))
            T = max(8, math.ceil(2 * N / (g * D)))
            batches = []
            for _ in range(nb):
                hits = 0
                for _ in range(M):
                    n = rng.randrange(1, N)
                    Q = mul(n, P, p, a)
                    a0 = rng.randrange(1, N)
                    pt, m0 = rep(add(Q, mul(a0, P, p, a), p, a))
                    mu, w = m0, a0 * m0 % N
                    hist = [pt]
                    for _ in range(T):
                        e = table.get(pt)
                        if e is not None and e[0] < D and mu != 0:
                            cand = (e[1] - w) * pow(mu, -1, N) % N
                            ok = mul(cand, P, p, a) == Q
                            nver += 1
                            if ok:
                                hits += 1
                                if len(certs) < 150: certs.append([cand, Q[0], Q[1]])
                            else:
                                nfail += 1
                            break
                        pt, mu, w = step(pt, mu, w, hist)
                batches.append(hits)
            cells.append({'M': M, 'rho': rho, 'D': D, 'T': T, 'batches': batches})
    return {'bits': bits, 'fam': fam, 'regime': regime, 'p': p, 'a': a, 'b': b, 'N': N,
            'P': list(P), 'cells': cells, 'certs': certs, 'nver': nver, 'nfail': nfail,
            'table_size': len(table), 'g': g}

if __name__ == '__main__':
    sizes = [int(s) for s in sys.argv[1].split(',')]
    nb = int(sys.argv[2]); out = sys.argv[3]
    jobs = [(bits, fam, reg, nb, 1000 + bits) for bits in sizes for fam in ('G2', 'G6')
            for reg in ('unescaped', 'esc2', 'esc_full')]
    jobs.sort(key=lambda j: -j[0])
    with Pool() as pool:
        res = []
        for r in pool.imap_unordered(combo, jobs):
            res.append(r); print(r['bits'], r['fam'], r['regime'], r['nver'], r['nfail'], flush=True)
    json.dump(res, open(out, 'w'))
