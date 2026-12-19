"""T-1692 (R42.2): lattice BSGS vs standard BSGS vs k=3 folded walk.
stdlib only, deterministic seeds, all recovered n verified by [n]P == Q.

Engines (point additions counted):
  std    : standard interval BSGS. Baby: [m]P for m in [0, mb). Giant: Q-[g]P.
  lattice: Eisenstein-hexagon BSGS with generators (P, phi(P)).
           Baby: X_(i,j) = [i]P + [j]phi(P), i^2+ij+j^2 <= s^2 (deterministic
           coverage radius), enumerated row-wise (1 addition per point).
           Giant candidates: Q - phi^e(baby) for e in {1,2}, where phi is a
           single field multiplication x*beta (zero point additions).
           A hit n*P = b_(i,j) + phi^e(b_(u,v)) gives
           n = (i - v) + lam*(j + u - v)  (e=1)  [and the e=2 analogue],
           recovered exactly, then verified by [n]P == Q.
  fold3  : k=3 canonical-folded rho (order-3 automorphism orbit representatives,
           distinguished points) - the R19-style walk.
"""
import json
import math
import random
import time


def is_probable_prime(n):
    if n < 2:
        return False
    for q in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % q == 0:
            return n == q
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for w in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        x = pow(w, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


class EC:
    __slots__ = ('p', 'b', 'beta')

    def __init__(self, p, b):
        self.p = p
        self.b = b
        self.beta = self._cube_root(p)

    def _cube_root(self, p):
        rng = random.Random(12345)
        g = (p - 1) // 3
        while True:
            h = rng.randrange(2, p - 1)
            beta = pow(h, g, p)
            if beta != 1 and pow(beta, 3, p) == 1:
                return min(beta, beta * beta % p)

    def add(self, P, Q):
        p = self.p
        if P is None:
            return Q
        if Q is None:
            return P
        x1, y1 = P
        x2, y2 = Q
        if x1 == x2:
            if (y1 + y2) % p == 0:
                return None
            m = (3 * x1 * x1) * pow(2 * y1 % p, -1, p) % p
        else:
            m = (y2 - y1) * pow((x2 - x1) % p, -1, p) % p
        x3 = (m * m - x1 - x2) % p
        y3 = (m * (x1 - x3) - y1) % p
        return (x3, y3)

    def mul(self, n, P):
        R = None
        while n:
            if n & 1:
                R = self.add(R, P)
            P = self.add(P, P)
            n >>= 1
        return R

    def phi(self, P):
        if P is None:
            return None
        return (P[0] * self.beta % self.p, P[1])


def _tonelli(a, p):
    q = p - 1
    s = 0
    while q % 2 == 0:
        q //= 2
        s += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1:
        z += 1
    m = s
    c = pow(z, q, p)
    t = pow(a, q, p)
    R = pow(a, (q + 1) // 2, p)
    while t != 1:
        i = 0
        t2 = t
        while t2 != 1:
            t2 = t2 * t2 % p
            i += 1
        bb = pow(c, 1 << (m - i - 1), p)
        m = i
        c = bb * bb % p
        t = t * c % p
        R = R * bb % p
    return R


def make_instance(k, seed):
    """Deterministic 16-24 bit j=0 prime-order instance with p = 2^k - c."""
    import sympy
    rng = random.Random(seed)
    for c in range(1, 5000):
        p = (1 << k) - c
        if p % 3 != 1 or not sympy.isprime(p):
            continue
        cand = set()
        M = 2 * math.isqrt(p)
        for t in range(-M, M + 1):
            w2 = 4 * p - t * t
            if w2 < 0 or w2 % 3:
                continue
            v = math.isqrt(w2 // 3)
            if v * v == w2 // 3:
                cand.add(p + 1 - t)
        r = None
        for rr in sorted(cand, reverse=True):
            if rr % 3 and sympy.isprime(rr) and rr > 4 * math.isqrt(p):
                r = rr
                break
        if r is None:
            continue
        for _ in range(500):
            b = rng.randrange(2, p)
            E = EC(p, b)
            for _try in range(300):
                x = rng.randrange(0, p)
                rhs = (x * x * x + b) % p
                if rhs == 0 or pow(rhs, (p - 1) // 2, p) != 1:
                    continue
                y = pow(rhs, (p + 1) // 4, p) if p % 4 == 3 else _tonelli(rhs, p)
                if y * y % p != rhs:
                    continue
                P = (x, y)
                if E.mul(r, P) is None and E.mul(2, P) is not None:
                    lam = _find_lambda(E, P, r)
                    n = rng.randrange(1, r)
                    Q = E.mul(n, P)
                    return dict(p=p, c=c, b=b, r=r, P=P, phiP=E.phi(P),
                                lam=lam, n=n, Q=Q, k=k)
    raise RuntimeError("no instance for k=%d" % k)


def _find_lambda(E, G, r):
    import sympy
    d = sympy.sqrt_mod((-3) % r, r, all_roots=True)
    inv2 = pow(2, -1, r)
    for x in d:
        lam = (x - 1) * inv2 % r
        if (lam * lam + lam + 1) % r == 0 and E.mul(lam, G) == E.phi(G):
            return lam
    return None


# ---------------- engines ----------------

def bsgs_standard(E, r, P, Q, instance):
    """Standard interval BSGS. Returns (n, additions, table_entries)."""
    p = E.p
    mb = math.isqrt(r - 1) + 1
    adds = 0
    table = {}
    X = P
    step = None
    for m in range(1, mb + 1):
        table[X[0]] = (m, X[1])
        if m == mb:
            step = X  # [mb]P
        X = E.add(X, P)
        adds += 1
    Y = Q
    neg = (step[0], (-step[1]) % p) if step else None
    for g in range(mb + 1):
        if Y is not None and Y[0] in table:
            m, y = table[Y[0]]
            if Y[1] == y:
                n = (m + g * mb) % r
                if E.mul(n, P) == Q:
                    return n, adds + g, len(table)
        if Y is None:
            break
        Y = E.add(Y, neg)
        adds += 1
    return None, adds, len(table)

def hex_points(s):
    pts = []
    for i in range(-s, s + 1):
        for j in range(-s, s + 1):
            if i * i + i * j + j * j <= s * s:
                pts.append((i, j))
    return pts


def bsgs_lattice(E, r, P, phiP, lam, Q, seed=0, target_B=None, max_trials=12):
    """Hexagonal-lattice BSGS with generators (P, phi(P)).

    Baby: X_(i,j) = [i]P + [j]phi(P) on the Eisenstein hexagon
    i^2+ij+j^2 <= s^2 (B ~ (2*pi/sqrt(3))*s^2 points; 1 addition each,
    plus 4*s additions for the power tables). Giant candidates:
    Q - phi^e(b) for e in {1,2}; phi is ONE field multiplication and
    phi^e(baby) is a rotation of the hexagon, so each candidate costs
    1 point addition. Identities (coords (a,b) mean [a]P + [b]phi(P)):
        phi(a,b) = (-b, a-b),   phi^2(a,b) = (b-a, -a).
    Hit: n*P = b_(i,j) + phi^e(b_(u,v)) =>
        e=1: n = (i-v) + lam*(j+u-v)
        e=2: n = (i+v-u) + lam*(j-u)
    Coverage is probabilistic (birthday in the sumset), so retries shift
    the hexagon by a random offset; every retry's additions are counted.
    """
    p = E.p
    rng = random.Random(seed)
    if target_B is None:
        target_B = math.isqrt(r)
    s = max(1, int(math.isqrt(int(target_B / (2 * math.pi / math.sqrt(3))))))
    beta2 = E.beta * E.beta % p
    total_adds = 0
    total_mults = 0
    mem = 0
    negP = (P[0], (-P[1]) % p)
    negphi = (phiP[0], (-phiP[1]) % p)
    ipow = {0: None}
    X = None
    for m in range(1, s + 1):
        X = E.add(X, P); ipow[m] = X; total_adds += 1
    X = None
    for m in range(1, s + 1):
        X = E.add(X, negP); ipow[-m] = X; total_adds += 1
    jpow = {0: None}
    X = None
    for m in range(1, s + 1):
        X = E.add(X, phiP); jpow[m] = X; total_adds += 1
    X = None
    for m in range(1, s + 1):
        X = E.add(X, negphi); jpow[-m] = X; total_adds += 1
    base_pts = [(i, j) for i in range(-s, s + 1) for j in range(-s, s + 1)
                if i * i + i * j + j * j <= s * s]

    def extend(tab, m, base, negbase):
        if m in tab:
            return tab[m]
        cands = [k for k in tab if (k >= 0) == (m >= 0)]
        best = max(cands, key=abs)
        X = tab[best]
        b = base if (m > 0 or (m == 0)) else negbase
        if m < 0:
            b = negbase
        step = abs(m) - abs(best)
        inc = base if m > best else negbase
        for _ in range(step):
            X = E.add(X, inc)
            total_adds_add(1)
        tab[m] = X
        return X

    def total_adds_add(v):
        nonlocal total_adds
        total_adds += v

    for trial in range(max_trials):
        di = rng.randrange(-2 * s, 2 * s + 1) if trial else 0
        dj = rng.randrange(-2 * s, 2 * s + 1) if trial else 0
        baby = {}
        for (i0, j0) in base_pts:
            i, j = i0 + di, j0 + dj
            A = extend(ipow, i, P, negP)
            Bp = extend(jpow, j, phiP, negphi)
            if A is None:
                X = Bp
            elif Bp is None:
                X = A
            else:
                X = E.add(A, Bp)
                total_adds += 1
            if X is None:
                continue
            baby[X] = (i, j)
        mem = max(mem, len(baby))
        for X, (i, j) in baby.items():
            for e, bt in ((1, E.beta), (2, beta2)):
                Y = (X[0] * bt % p, X[1])
                total_mults += 1
                G = E.add(Q, (Y[0], (-Y[1]) % p))
                total_adds += 1
                hit = baby.get(G)
                if hit is not None:
                    u, v = hit
                    if e == 1:
                        n = (i - v) + lam * (j + u - v)
                    else:
                        n = (i + v - u) + lam * (j - u)
                    n %= r
                    if E.mul(n, P) == Q:
                        return n, total_adds, total_mults, mem, trial + 1
    return None, total_adds, total_mults, mem, max_trials


def orbit_rep(E, P):
    if P is None:
        return None, 0, 1
    cands = []
    X = P
    for e in range(3):
        for s in (1, -1):
            cands.append((X, e, s))
        X = E.phi(X)
    return min(cands, key=lambda t: t[0])


def fold3_rho(E, r, P, Q, lam, seed=0, dp_bits=8, L=32, max_steps=None):
    """k=3 canonical-folded rho on orbit reps of <-1, phi>."""
    rng = random.Random(seed)
    jumps = []
    for _ in range(L):
        al = rng.randrange(1, r)
        jumps.append((E.mul(al, P), al))
    dp_mask = (1 << dp_bits) - 1
    X = Q
    rep, e0, s0 = orbit_rep(E, X)
    le = pow(lam, e0, r)
    a = 0
    b = s0 * le % r
    X = rep
    table = {}
    steps = 0
    restarts = 0
    last_new = 0
    stale_lim = 4 * (1 << dp_bits)
    if max_steps is None:
        max_steps = 60 * (1 << ((r.bit_length() + 1) // 2))
    while steps < max_steps:
        if X is not None and (X[0] & dp_mask) == 0:
            if X in table:
                a2, b2 = table[X]
                if (a, b) == (a2, b2):
                    restarts += 1
                    aa = rng.randrange(1, r)
                    rep, e0, s0 = orbit_rep(E, E.add(E.mul(aa, P), Q))
                    le = pow(lam, e0, r)
                    X = rep
                    a = s0 * le * aa % r
                    b = s0 * le % r
                    last_new = steps
                    steps += 1
                    continue
                n = (a - a2) * pow((b2 - b) % r, -1, r) % r
                if E.mul(n, P) == Q:
                    return n, steps, restarts, len(table)
                restarts += 1
                aa = rng.randrange(1, r)
                rep, e0, s0 = orbit_rep(E, E.add(E.mul(aa, P), Q))
                le = pow(lam, e0, r)
                X = rep
                a = s0 * le * aa % r
                b = s0 * le % r
                last_new = steps
                steps += 1
                continue
            table[X] = (a, b)
            last_new = steps
        i = X[0] % L
        R, al = jumps[i]
        X = E.add(X, R)
        a = (a + al) % r
        rep, e0, s0 = orbit_rep(E, X)
        le = pow(lam, e0, r)
        a = s0 * le * a % r
        b = s0 * le * b % r
        X = rep
        steps += 1
        if steps - last_new > stale_lim:
            # DP-free cycle escape
            restarts += 1
            aa = rng.randrange(1, r)
            rep, e0, s0 = orbit_rep(E, E.add(E.mul(aa, P), Q))
            le = pow(lam, e0, r)
            X = rep
            a = s0 * le * aa % r
            b = s0 * le % r
            last_new = steps
    return None, steps, restarts, len(table)


def main():
    import sys
    only = int(sys.argv[1]) if len(sys.argv) > 1 else None
    ninst = int(sys.argv[2]) if len(sys.argv) > 2 else 30
    trials = int(sys.argv[3]) if len(sys.argv) > 3 else 3
    out = []
    try:
        out = json.load(open('t1692_results.json'))
    except Exception:
        pass
    sizes = [only] if only else [16, 18, 20]
    for k in sizes:
        for seed in range(ninst):
            if any(x.get('k') == k and x.get('seed') == seed for x in out):
                continue
            inst = make_instance(k, seed)
            E = EC(inst['p'], inst['b'])
            assert E.mul(inst['n'], inst['P']) == inst['Q']
            assert E.mul(inst['lam'], inst['P']) == inst['phiP']
            rec = {'k': k, 'seed': seed, 'r': inst['r']}
            n, adds, tab = bsgs_standard(E, inst['r'], inst['P'], inst['Q'], inst)
            assert n == inst['n'], "standard BSGS failed"
            rec['std_adds'] = adds
            rec['std_mem'] = tab
            nl, adds_l, mults_l, mem_l, trials_used = bsgs_lattice(
                E, inst['r'], inst['P'], inst['phiP'], inst['lam'], inst['Q'],
                seed=seed, target_B=int(0.35 * inst['r']), max_trials=trials)
            rec['lat_ok'] = nl is not None
            rec['lat_adds'] = adds_l + mults_l
            rec['lat_mem'] = mem_l
            rec['lat_trials'] = trials_used
            if nl is not None:
                assert nl == inst['n']
            nm, adds_m, mults_m, mem_m, trials_m = bsgs_lattice(
                E, inst['r'], inst['P'], inst['phiP'], inst['lam'], inst['Q'],
                seed=seed + 5000, target_B=math.isqrt(inst['r']), max_trials=12)
            rec['latm_ok'] = nm is not None
            rec['latm_adds'] = adds_m + mults_m
            rec['latm_mem'] = mem_m
            if nm is not None:
                assert nm == inst['n']
            nf, steps_f, rst, mem_f = fold3_rho(E, inst['r'], inst['P'],
                                                inst['Q'], inst['lam'], seed=seed,
                                                dp_bits=5)
            assert nf == inst['n'], "fold3 rho failed"
            rec['fold_steps'] = steps_f
            rec['fold_mem'] = mem_f
            rec['verified'] = True
            out.append(rec)
            json.dump(out, open('t1692_results.json', 'w'), indent=1)
        sz = [x for x in out if x.get('k') == k]
        sr = math.isqrt(sz[0]['r'])
        okc = [x for x in sz if x['lat_ok']]
        okm = [x for x in sz if x['latm_ok']]
        summary = dict(
            k=k, instances=len(sz), r=sz[0]['r'],
            std_adds_over_sqrtr=round(sum(x['std_adds'] for x in sz) / len(sz) / sr, 3),
            lat_cover_adds_over_sqrtr=round(sum(x['lat_adds'] for x in sz) / len(sz) / sr, 3),
            lat_cover_hit_rate=round(len(okc) / len(sz), 3),
            lat_cover_mem_over_sqrtr=round(sum(x['lat_mem'] for x in sz) / len(sz) / sr, 2),
            lat_match_hit_rate=round(len(okm) / len(sz), 3),
            lat_match_adds_over_sqrtr=round(sum(x['latm_adds'] for x in okm) / len(okm) / sr, 3) if okm else None,
            fold_steps_over_sqrtr=round(sum(x['fold_steps'] for x in sz) / len(sz) / sr, 3))
        print(json.dumps(summary), flush=True)
    json.dump({"task": "T-1692", "done": True})


if __name__ == '__main__':
    main()
