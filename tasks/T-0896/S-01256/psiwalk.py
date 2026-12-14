import math, random, sys, json
from tradeoff_lib import add, mul, isp, sqrtmod

def neg(P, p): return None if P is None else (P[0], (-P[1]) % p)

def find_curves(lo_p, hi_p, want, seed=1):
    """prime-order j=0 curves with r in 1e4..1e6 and ord_r(mu) < 1000, |H|>6"""
    rng = random.Random(seed); out = []; seen = set()
    p = lo_p | 1
    while len(out) < want and p < hi_p:
        p += 2
        if p % 3 != 1 or not isp(p): continue
        v = 0; f = None
        while 3 * v * v <= 4 * p:
            u2 = 4 * p - 3 * v * v; u = math.isqrt(u2)
            if u * u == u2: f = (u, v); break
            v += 1
        if not f: continue
        u, v = f; traces = set()
        for su in (1, -1):
            for sv in (1, -1):
                t2 = su * u + 3 * sv * v
                if t2 % 2 == 0: traces.add(t2 // 2)
            traces.add(su * u)
        for t in traces:
            r = p + 1 - t
            if not (10**4 <= r <= 10**6) or not isp(r) or r in seen: continue
            # find b and generator
            for b in range(1, 40):
                x = rng.randrange(p); y = sqrtmod((x ** 3 + b) % p, p)
                if y is None: continue
                P = (x, y)
                if mul(r, P, p) is not None: continue
                beta = next(g for g in (pow(c, (p - 1) // 3, p) for c in range(2, p)) if g != 1)
                for lam in [l for l in range(2, r) if (l * l + l + 1) % r == 0] if r < 5 else _roots(r):
                    if mul(lam, P, p) == ((beta * x) % p, y): break
                else:
                    for beta in (pow(beta, 2, p),):
                        for lam in _roots(r):
                            if mul(lam, P, p) == ((beta * x) % p, y): break
                        else: continue
                        break
                    else: continue
                mu = (1 + 2 * lam) % r
                om = _ord(mu, r)
                if om < 1000 and om > 1:
                    H = _closure(r, lam, mu)
                    if len(H) > 6:
                        seen.add(r); out.append(dict(p=p, b=b, r=r, P=P, beta=beta, lam=lam, mu=mu, ordmu=om, H=len(H), Hset=H))
                break
    return out

def _roots(r):
    # roots of l^2+l+1 mod r: l=(-1+s)/2, s^2=-3
    s = sqrtmod((-3) % r, r)
    inv2 = pow(2, -1, r)
    return [((-1 + s) * inv2) % r, ((-1 - s) * inv2) % r]
def _ord(a, r):
    x = a; k = 1
    while x != 1: x = x * a % r; k += 1
    return k
def _closure(r, lam, mu):
    gens = [(-lam) % r, mu]; S = {1}; fr = [1]
    while fr:
        n = []
        for s in fr:
            for g in gens:
                t = s * g % r
                if t not in S: S.add(t); n.append(t)
        fr = n
    return sorted(S)

class Walker:
    def __init__(self, cv, variant, rng):
        self.cv = cv; self.p = cv['p']; self.r = cv['r']; self.beta = cv['beta']; self.lam = cv['lam']
        self.variant = variant; self.rng = rng; self.ops = 0   # point additions (incl. doublings)
        r, lam, mu = self.r, self.lam, self.mu = cv['r'], cv['lam'], cv['mu']
        self.g6 = []
        for i in range(3):
            for s in (1, -1):
                self.g6.append((pow(lam, i, r) * s % r, i, s))   # scalar h, beta^i exponent, sign
        self.ordmu = cv['ordmu']
    def A(self, P, Q):
        self.ops += 1
        return add(P, Q, self.p)
    def canon(self, X, a, b):
        """return canonical rep of H-orbit of X and updated (a,b); X = aP+bQ. cost counted in self.ops"""
        p, r = self.p, self.r
        best = None; cur = X; hcur = 1
        reps = self.ordmu if self.variant == 'H' else 1
        for j in range(reps):
            x, y = cur
            for h, i, s in self.g6:
                xx = x * pow(self.beta, i, p) % p
                yy = y * s % p
                key = (xx, yy)
                if best is None or key < best[0]: best = (key, h * hcur % r)
            if j + 1 < reps:
                # psi(cur) = phi(cur) - phi^2(cur), one addition
                phi = (cur[0] * self.beta % p, cur[1]); phi2 = (cur[0] * self.beta * self.beta % p, cur[1])
                cur = self.A(phi, neg(phi2, p)); hcur = hcur * self.mu % r
                if cur is None: return None
        key, h = best
        return key, h * a % r, h * b % r

def solve(cv, variant, seed, n, L=32, capfac=8):
    rng = random.Random(seed); W = Walker(cv, variant, rng)
    p, r, P = cv['p'], cv['r'], tuple(cv['P'])
    Q = mul(n, P, p)
    # step table
    steps = []
    for _ in range(L):
        u, v = rng.randrange(1, r), rng.randrange(1, r)
        steps.append((add(mul(u, P, p), mul(v, Q, p), p), u, v))
    table = {}; walks = 0; startops = 0
    cv = dict(cv); cv["Hset"] = cv.get("Hset") or psiwalk_closure(cv)
    N = r // len(cv['Hset']) if variant == 'H' else r // 6
    cap = capfac * int(math.sqrt(N)) + 50
    while True:
        walks += 1
        a, b = rng.randrange(r), rng.randrange(r)
        X = add(mul(a, P, p), mul(b, Q, p), p)
        if X is None: continue
        startops += 2 * (r.bit_length() * 3 // 2)   # nominal double-and-add cost, reported separately
        c = W.canon(X, a, b)
        if c is None: continue
        key, a, b = c
        # reconstruct a point rep from key
        X = key
        for _ in range(cap):
            if key in table:
                a2, b2, w2 = table[key]
                if b2 != b % r and (w2 != walks or True):
                    nn = (a - a2) * pow(b2 - b, -1, r) % r
                    if mul(nn, P, p) == Q: return W.ops, startops, walks, nn
                break
            table[key] = (a, b, walks)
            R, u, v = steps[key[0] % L]
            Y = W.A(X, R)
            if Y is None: break
            c = W.canon(Y, (a + u) % r, (b + v) % r)
            if c is None: break
            key, a, b = c; X = key

def psiwalk_closure(cv):
    return _closure(cv['r'], cv['lam'], cv['mu'])
