# Pure-Python (stdlib) port of glv.c used for certificate checks and live replays.
import math
M64 = (1 << 64) - 1
class Ctx:
    pass
def is_prime(n):
    if n < 2: return False
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % q == 0: return n == q
    d = n-1; s = 0
    while d % 2 == 0: d//=2; s+=1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x = pow(a,d,n)
        if x in (1,n-1): continue
        for _ in range(s-1):
            x = x*x % n
            if x == n-1: break
        else: return False
    return True
def make_ctx(c):
    X = Ctx(); X.p=c['p']; X.b=c['b']; X.r=c['r']; X.P=tuple(c['P']); X.om=c['omega']; X.lam=c['lam']
    X.nadds = 0
    return X
def padd0(X, A, B):
    p = X.p
    if A is None: return B
    if B is None: return A
    if A[0] == B[0]:
        if (A[1] + B[1]) % p == 0: return None
        l = 3 * A[0] * A[0] % p * pow(2 * A[1], -1, p) % p
    else:
        l = (B[1] - A[1]) * pow(B[0] - A[0], -1, p) % p
    x3 = (l * l - A[0] - B[0]) % p
    return (x3, (l * (A[0] - x3) - A[1]) % p)
def padd(X, A, B):
    X.nadds += 1
    return padd0(X, A, B)
def pneg(X, A):
    return None if A is None else (A[0], (X.p - A[1]) % X.p)
def pmul(X, k, P):
    R = None
    while k:
        if k & 1: R = padd0(X, R, P)
        P = padd0(X, P, P); k >>= 1
    return R
def pmuls(X, k, P):
    return pmul(X, k, P) if k >= 0 else pneg(X, pmul(X, -k, P))
def phi(X, A):
    return None if A is None else (A[0] * X.om % X.p, A[1])
class Rng:
    def __init__(self, s): self.s = s & M64
    def next(self):
        self.s = (self.s + 0x9E3779B97F4A7C15) & M64
        z = self.s
        z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & M64
        z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & M64
        return z ^ (z >> 31)
def zmul(v): return (v[1], v[1] - v[0])
def zpow(v, m):
    for _ in range(m): v = zmul(v)
    return v
def reduced_basis(X):
    r, lam = X.r, X.lam
    a1, b1, a2, b2 = r, 0, -lam, 1
    nrm = lambda a, b: a*a - a*b + b*b
    ip2 = lambda a, b, c, d: 2*a*c - a*d - c*b + 2*b*d
    while True:
        if nrm(a1, b1) > nrm(a2, b2): a1, a2, b1, b2 = a2, a1, b2, b1
        ip = ip2(a1, b1, a2, b2); nn = 2 * nrm(a1, b1)
        mu = (ip + nn // 2) // nn if ip >= 0 else -((-ip + nn // 2) // nn)
        if mu == 0: break
        a2 -= mu * a1; b2 -= mu * b1
        if nrm(a2, b2) >= nrm(a1, b1): break
    if nrm(a1, b1) > nrm(a2, b2): a1, a2, b1, b2 = a2, a1, b2, b1
    Dt = a1 * b2 - a2 * b1
    if Dt < 0: a2, b2 = -a2, -b2
    H1 = (abs(a1) + abs(a2) + 1) // 2; H2 = (abs(b1) + abs(b2) + 1) // 2
    return (a1, b1, a2, b2, H1, H2)
def derive_secret(X, seed, s, basis):
    """secret n from (seed,s) and its canonical GLV pair"""
    rg = Rng(seed * 1000003 + s * 7919 + 17)
    for _ in range(10): rg.next()
    n = rg.next() % X.r
    a1, b1, a2, b2, H1, H2 = basis
    Dd = a1 * b2 - a2 * b1
    Xr = (2 * n * b2 + Dd) // (2 * Dd); Yr = (-2 * n * b1 + Dd) // (2 * Dd)
    k = (n - Xr * a1 - Yr * a2, -Xr * b1 - Yr * b2)
    assert (k[0] + k[1] * X.lam - n) % X.r == 0
    return rg, n, k
def leak_box(X, pattern, L, n, k, basis):
    if pattern == 0:
        W0 = (X.r + (1 << L) - 1) >> L; wd = [W0 + 1, 1]
        idx = (n << L) // X.r; lo = [(idx * X.r) >> L, 0]
        assert lo[0] <= n < lo[0] + wd[0]
    else:
        Lb = (L // 2, L - L // 2) if pattern in (1, 3) else (L, 0)
        Hd = (basis[4], basis[5]); lo = [0, 0]; wd = [1, 1]
        for d in range(2):
            R_ = 2 * Hd[d] + 1
            idx = ((k[d] + Hd[d]) << Lb[d]) // R_
            lo[d] = -Hd[d] + ((idx * R_) >> Lb[d])
            wd[d] = ((R_ + (1 << Lb[d]) - 1) >> Lb[d]) + 1
            assert lo[d] <= k[d] < lo[d] + wd[d]
    return lo, wd
def solve(X, pattern, L, seed, s, mr, nwalk=16, ft=1.0, escape=1, lenf=40.0, dpb=0):
    basis = reduced_basis(X)
    rg, n, k = derive_secret(X, seed, s, basis)
    D = 1 if pattern == 0 else 2
    NU = 2 if pattern in (0, 3, 4) else 6
    lo, wd = leak_box(X, pattern, L, n, k, basis)
    Wrem = float(wd[0]) * (float(wd[1]) if D == 2 else 1.0); sw = math.sqrt(Wrem)
    P0 = X.P; G = [P0, phi(X, P0)]
    c = [lo[0] + wd[0] // 2, (lo[1] + wd[1] // 2) if D == 2 else 0]
    Q0 = pmul(X, n, P0)
    cc = pmuls(X, c[0], P0) if D == 1 else padd0(X, pmuls(X, c[0], P0), pmuls(X, c[1], G[1]))
    Qp = padd0(X, Q0, pneg(X, cc))
    mj = []
    for d in range(D):
        base = wd[d] / (Wrem ** (1.0 / (2.0 * D)))
        mj.append(max(1, int(mr * base)))
    sj = []; SJ = []
    for i in range(32):
        if D == 1:
            a = 1 + rg.next() % (2 * mj[0]); b = 0
        else:
            while True:
                a = rg.next() % (2 * mj[0] + 1) - mj[0]; b = rg.next() % (2 * mj[1] + 1) - mj[1]
                if not (a == 0 and b == 0): break
        sj.append((a, b)); SJ.append(padd0(X, pmuls(X, a, G[0]), pmuls(X, b, G[1])))
    dpbits = dpb if dpb > 0 else int(math.floor(0.14 * math.log2(Wrem) + 0.5))
    dpbits = max(2, min(10, dpbits)); mask = (1 << dpbits) - 1
    tau = [max(1, math.ceil(ft * wd[d] / 2.0)) for d in range(D)]
    e0 = []; Bn = []; Kn = []; TA = []; TB = []
    for d in range(D):
        S = max(2, 2 * tau[d]); B = math.ceil(math.sqrt(S)); K = (S + B - 1) // B
        e0.append(-tau[d]); Bn.append(B); Kn.append(K)
        base = pmuls(X, -tau[d], G[d]); step = pmul(X, B, G[d])
        ta = [base]
        for i in range(1, K): ta.append(padd0(X, ta[-1], step))
        tb = []; cur = None
        for j in range(B): tb.append(cur); cur = padd0(X, cur, G[d])
        TA.append(ta); TB.append(tb)
    X.nadds = 0
    om = X.om; PP = X.p; RR = X.r
    evz = [(zpow((1, 0), m)[0] + zpow((1, 0), m)[1] * X.lam) % RR for m in range(6)]
    ev = lambda v: (v[0] + v[1] * X.lam) % RR
    def canon(w):
        x, y = w['R']; bx, by = x, y; bm = 0
        if NU == 2:
            ny = (PP - y) if y else 0
            if (x, ny) < (bx, by): by = ny; bm = 3
        else:
            cx, cy = x, y
            for m in range(1, 6):
                cx = cx * om % PP; cy = (PP - cy) if cy else 0
                if (cx, cy) < (bx, by): bx, by, bm = cx, cy, m
        if bm:
            w['R'] = (bx, by); w['v'] = zpow(w['v'], bm)
            if w['type']: w['u'] = (w['u'] + bm) % 6
    def start(w):
        i1 = rg.next() % Kn[0]; j1 = rg.next() % Bn[0]
        R = padd(X, TA[0][i1], TB[0][j1]); v = [e0[0] + i1 * Bn[0] + j1, 0]
        if D == 2:
            i2 = rg.next() % Kn[1]; j2 = rg.next() % Bn[1]
            R2 = padd(X, TA[1][i2], TB[1][j2]); R = padd(X, R, R2); v[1] = e0[1] + i2 * Bn[1] + j2
        if w['type']: R = padd(X, Qp, R)
        w['R'] = R; w['v'] = (v[0], v[1]); w['u'] = 0; w['len'] = 0; w['h'] = []
        canon(w)
    wk = []
    for i in range(nwalk):
        w = dict(id=i, type=i & 1); start(w); wk.append(w)
    limit = int(80.0 * sw) + 20000; maxlen = int(lenf * (1 << dpbits))
    table = {}; dps = useless = restarts = escapes = fruit = 0; found = False; fail = False; nfound = 0
    while not found:
        for w in wk:
            if found: break
            if X.nadds > limit: fail = True; found = True; break
            jn = -1
            if escape:
                w['h'].insert(0, (w['R'][0], w['R'][1], w['u'], w['v'])); del w['h'][8:]
                hit = 0
                for q in range(1, len(w['h'])):
                    if w['h'][q][0] == w['R'][0] and w['h'][q][1] == w['R'][1]: hit = q; break
                if hit:
                    bi = 0
                    for q in range(1, hit):
                        if w['h'][q][0] < w['h'][bi][0]: bi = q
                    hx, hy, hu, hv = w['h'][bi]
                    w['R'] = (hx, hy); w['u'] = hu; w['v'] = hv
                    jn = (((w['R'][0] * 0x9E3779B97F4A7C15) & M64) >> 59) + 1 & 31
                    escapes += 1; w['h'] = []
            if jn < 0: jn = ((w['R'][0] * 0x9E3779B97F4A7C15) & M64) >> 59
            if SJ[jn] is not None and w['R'][0] == SJ[jn][0]:
                restarts += 1; start(w); continue
            w['R'] = padd(X, w['R'], SJ[jn]); w['v'] = (w['v'][0] + sj[jn][0], w['v'][1] + sj[jn][1]); w['len'] += 1
            canon(w)
            if ((((w['R'][0] * 0xD6E8FEB86659FD93) & M64) >> 20) & mask) == 0:
                dps += 1; key = w['R']
                e = table.get(key)
                if e is None:
                    table[key] = (w['type'], w['u'], w['v'])
                else:
                    al1 = evz[e[1]] if e[0] else 0; al2 = evz[w['u']] if w['type'] else 0
                    be1 = ev(e[2]); be2 = ev(w['v'])
                    if al1 != al2:
                        num = (be2 - be1) % RR; den = (al1 - al2) % RR
                        sc = num * pow(den, -1, RR) % RR
                        nn = (ev((c[0], c[1])) + sc) % RR
                        Z = pmul(X, nn, P0)
                        if Z is not None and Z == Q0: found = True; nfound = nn; break
                        fruit += 1
                    useless += 1
                restarts += 1; start(w)
            elif w['len'] > maxlen:
                restarts += 1; start(w)
    return dict(n=n, found=nfound, ok=int((not fail) and nfound == n), ops=X.nadds, stored=len(table), dps=dps, useless=useless,
                restarts=restarts, escapes=escapes, fruit=fruit, W=Wrem, k=k, lo=lo, wd=wd, dpb=dpbits)
