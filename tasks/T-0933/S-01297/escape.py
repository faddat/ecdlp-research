"""T-0895: memoryless confluent canonical-max lookahead cycle escape for class rho walks, G2 (general) and G6 (j=0)."""
import random, math, json, sys, time
from multiprocessing import Pool
from tradeoff_lib import add, mul, isp, sqrtmod, make_curve
def bsgs_order(p, a, b, P, rng):
    """order of the curve through a point P: find N in the Hasse interval with N*P = O (BSGS on the trace)."""
    s = math.isqrt(p) + 1
    lo = p + 1 - 2 * s; W = 4 * s + 2
    m = math.isqrt(W) + 1
    Q0 = mul_a(lo, P, a, p)
    baby = {}
    R = None
    for j in range(m + 1):
        baby.setdefault(R, j); R = add_a(R, P, a, p)
    G = mul_a(m, P, a, p); negG = None if G is None else (G[0], (-G[1]) % p)
    cur = Q0
    for i in range(m + 2):
        # want lo + i*m... find j: cur + (-?)... N = lo + i*m + j with N*P = O  <=>  cur = -[j]P
        for_neg = None if cur is None else (cur[0], (-cur[1]) % p)
        if cur is None: return lo + i * m
        key = for_neg
        # check cur == -[j]P  <=> -cur == [j]P
        if key in baby: return lo + i * m + baby[key]
        cur = add_a(cur, G, a, p)
    return None
def add_a(P, Q, a, p):
    if P is None: return Q
    if Q is None: return P
    x1, y1 = P; x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0: return None
        l = (3 * x1 * x1 + a) * pow(2 * y1, -1, p) % p
    else:
        l = (y2 - y1) * pow(x2 - x1, -1, p) % p
    x3 = (l * l - x1 - x2) % p
    return (x3, (l * (x1 - x3) - y1) % p)
def mul_a(k, P, a, p):
    R = None
    while k:
        if k & 1: R = add_a(R, P, a, p)
        P = add_a(P, P, a, p); k >>= 1
    return R
def make_general(bits, rng):
    while True:
        p = rng.randrange(1 << (bits - 1), 1 << bits) | 1
        if not isp(p): continue
        a = rng.randrange(1, p); b = rng.randrange(1, p)
        if (4 * a ** 3 + 27 * b * b) % p == 0: continue
        for _ in range(3):
            x = rng.randrange(p); y = sqrtmod(x ** 3 + a * x + b, p)
            if y is None or y == 0: continue
            P = (x, y)
            N = bsgs_order(p, a, b, P, rng)
            if N and isp(N) and N != p and mul_a(N, P, a, p) is None:
                return p, a, b, N, P
            break
def nonres(p):
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1: z += 1
    return z
class Curve:
    def __init__(self, family, bits, seed):
        rng = random.Random(seed)
        self.family = family
        if family == "G6":
            self.p, self.b, self.r, self.P = make_curve(bits, rng); self.a = 0
            g = 2
            while True:
                beta = pow(g, (self.p - 1) // 3, self.p)
                if beta != 1: break
                g += 1
            s = sqrtmod(-3 % self.r, self.r); inv2 = pow(2, -1, self.r)
            roots = [(-1 + s) * inv2 % self.r, (-1 - s) * inv2 % self.r]
            self.beta = None
            for bt in (beta, beta * beta % self.p):
                for lam in roots:
                    if mul_a(lam, self.P, 0, self.p) == (bt * self.P[0] % self.p, self.P[1]):
                        self.beta, self.lam = bt, lam
            assert self.beta is not None
        else:
            self.p, self.a, self.b, self.r, self.P = make_general(bits, rng)
        self.size = self.r // (6 if family == "G6" else 2)
        self.N = self.size
def run_solve(args):
    cv, esc, table_seed, solve_seed = args
    p, a, r, P = cv["p"], cv["a"], cv["r"], tuple(cv["P"])
    fam = cv["family"]; beta = cv.get("beta"); lam = cv.get("lam")
    beta2 = beta * beta % p if beta else None
    lam2 = lam * lam % r if lam else None
    L = 64
    trng = random.Random(table_seed)
    srng = random.Random(solve_seed)
    n = srng.randrange(1, r); Q = mul_a(n, P, a, p)
    jumps = []
    for _ in range(L):
        s, t = trng.randrange(1, r), trng.randrange(1, r)
        jumps.append((add_a(mul_a(s, P, a, p), mul_a(t, Q, a, p), p=p, a=a) if False else add_a(mul_a(s, P, a, p), mul_a(t, Q, a, p), a, p), s, t))
    def canon(pt):
        x, y = pt
        m = 1
        if fam == "G6":
            best = x; mm = 1
            x1 = x * beta % p
            if x1 < best: best, mm = x1, lam
            x2 = x * beta2 % p
            if x2 < best: best, mm = x2, lam2
            x = best; m = mm
        if y > p - y: y = p - y; m = (-m) % r
        return (x, y), m
    def step_class(c, idx_override=None):
        (x, y) = c
        idx = (x ^ (x >> 7)) % L if idx_override is None else idx_override
        jp = jumps[idx][0]
        q = add_a((x, y), jp, a, p)
        if q is None: return None, idx, 1
        cn, m = canon(q)
        return cn, idx, m
    steps = 0; extra = 0
    d = max(1, round(math.log2(math.sqrt(r / (6 if fam == "G6" else 2)) / 50)))
    mask = (1 << d) - 1
    cap = 20 * (1 << d)
    dps = {}
    while True:
        c0, d0 = srng.randrange(r), srng.randrange(r)
        R0 = add_a(mul_a(c0, P, a, p), mul_a(d0, Q, a, p), a, p)
        steps += 2
        if R0 is None: continue
        cur, m = canon(R0)
        c, dd = c0 * m % r, d0 * m % r
        sc = 0
        while sc < cap:
            if cur[0] & mask == 0:
                if cur in dps:
                    c1, d1 = dps[cur]
                    if (dd - d1) % r:
                        cand = (c1 - c) * pow(dd - d1, -1, r) % r
                        if mul_a(cand, P, a, p) == Q: return cv["bits"], cv["family"], esc, steps, extra, True
                    break
                dps[cur] = (c, dd)
                break
            idx = (cur[0] ^ (cur[0] >> 7)) % L
            if esc:
                # memoryless confluent canonical-max lookahead: walk forward up to 4 steps along the plain map
                # from cur; if the path returns to cur within 2, 3 or 4 steps and cur has the largest x on the cycle, advance idx.
                path = [cur]; z = cur; closed = False
                for _ in range(4):
                    z, _i, _m = step_class(z); extra += 1
                    if z is None: break
                    if z == cur: closed = True; break
                    path.append(z)
                if closed and len(path) >= 2 and cur[0] >= max(w[0] for w in path):
                    idx = (idx + 1) % L
            jp, s, t = jumps[idx]
            q = add_a(cur, jp, a, p); steps += 1; sc += 1
            if q is None: break
            cn, m = canon(q)
            c, dd = (c + s) * m % r, (dd + t) * m % r
            cur = cn
        # restart
