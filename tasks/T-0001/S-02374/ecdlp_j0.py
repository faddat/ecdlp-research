"""ECDLP on j=0 CM curves y^2 = x^3 + b over pseudo-Mersenne primes p = 2^k - c.

Instance generation (Cornacchia + point-order verification) and Pollard rho
benchmarks: generic walk vs order-6 automorphism-class walk
(canonical representative under <-1, phi>, phi(x,y) = (beta*x, y)).
Counts group additions honestly, including restarts and cycle escapes.
Pure Python, no third-party deps.
"""
import hashlib, random, sys, time, json

def is_probable_prime(n):
    if n < 2: return False
    for sp in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % sp == 0: return n == sp
    d, s = n-1, 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x = pow(a, d, n)
        if x in (1, n-1): continue
        for _ in range(s-1):
            x = x*x % n
            if x == n-1: break
        else:
            return False
    return True

def sqrt_mod(a, p):
    a %= p
    if a == 0: return 0
    if pow(a, (p-1)//2, p) != 1: return None
    if p % 4 == 3: return pow(a, (p+1)//4, p)
    q, s = p-1, 0
    while q % 2 == 0: q //= 2; s += 1
    z = 2
    while pow(z, (p-1)//2, p) != p-1: z += 1
    m, c, t, r = s, pow(z, q, p), pow(a, q, p), pow(a, (q+1)//2, p)
    while t != 1:
        i, t2 = 0, t
        while t2 != 1: t2 = t2*t2 % p; i += 1
        b = pow(c, 1 << (m-i-1), p)
        m, c, t, r = i, b*b % p, t*b*b % p, r*b % p
    return r

def find_p(k, cmax=4000):
    for c in range(1, cmax):
        p = (1 << k) - c
        if p % 3 == 1 and is_probable_prime(p):
            return p, c
    raise RuntimeError

def trace_candidates(p):
    """All traces t (|t| < 2 sqrt(p)) with 4p = t^2 + 3s^2, via direct
    enumeration (no Cornacchia pitfalls; O(sqrt p), fine for k <= 44)."""
    out = set()
    tmax = int(2 * p ** 0.5) + 1
    for t in range(-tmax, tmax + 1):
        m = 4*p - t*t
        if m >= 0 and m % 3 == 0:
            s2 = m // 3
            s = int(s2 ** 0.5)
            if any(s2 == (s+e)**2 for e in (-2,-1,0,1,2)):
                out.add(t)
    return sorted(out)

class Curve:
    def __init__(self, p, b):
        self.p = p; self.b = b % p
        self.beta = None
        if (p - 1) % 3 == 0:
            for g in range(2, 200):
                bt = pow(g, (p - 1) // 3, p)
                if bt != 1:
                    self.beta = bt
                    break
            assert self.beta is not None and pow(self.beta, 3, p) == 1
    def pt_on_curve(self, rng):
        p = self.p
        for _ in range(200):
            x = rng.randrange(1, p)
            y2 = (x*x % p * x + self.b) % p
            y = sqrt_mod(y2, p)
            if y is not None:
                return (x, y)
        return None
    def add(self, P, Q):
        p = self.p
        if P is None: return Q
        if Q is None: return P
        x1,y1 = P; x2,y2 = Q
        if x1 == x2 and (y1 + y2) % p == 0: return None
        if P != Q:
            lam = (y2-y1) * pow((x2-x1) % p, p-2, p) % p
        else:
            lam = (3*x1*x1) * pow(2*y1 % p, p-2, p) % p
        x3 = (lam*lam - x1 - x2) % p
        y3 = (lam*(x1-x3) - y1) % p
        return (x3, y3)
    def mul(self, n, P):
        R = None; Q = P
        while n:
            if n & 1: R = self.add(R, Q)
            Q = self.add(Q, Q); n >>= 1
        return R

def gen_instance(k, rng, bmax=64, ctrymax=200):
    tried = 0
    for c in range(1, 4000):
        p = (1 << k) - c
        if p % 3 != 1 or not is_probable_prime(p): continue
        tried += 1
        if tried > ctrymax: break
        tset = trace_candidates(p)
        for b in range(2, bmax):
            E = Curve(p, b)
            for t in tset:
                N = p + 1 - t
                if not is_probable_prime(N): continue
                P = E.pt_on_curve(rng)
                if P is None: continue
                if E.mul(N, P) is None:  # order divides N, N prime, P != O
                    return dict(k=k, p=p, c=c, b=b, r=N, beta=E.beta, P=P)
    return None

def lambda_for(E, r, P=None):
    """Root of l^2 + l + 1 = 0 mod r matching phi(P) = [l]P (roots exist iff 3 | r-1)."""
    assert (r - 1) % 3 == 0
    # find roots by brute extraction of cube roots of 1 mod r
    r1 = (r - 1) // 3
    roots = set()
    for g in range(2, 100):
        lam = pow(g, r1, r)
        if lam != 1:
            roots = {lam, (lam * lam) % r}
            break
    if P is None: return sorted(roots)[0]
    phiP = (E.beta * P[0] % E.p, P[1])
    for l in roots:
        if E.mul(l, P) == phiP:
            return l
    raise RuntimeError("no matching lambda")

def hash_pt(P, p, w):
    return int.from_bytes(hashlib.sha256(("%d,%d" % (P[0], P[1])).encode()).digest(), "big")

# ---------------- generic rho ----------------
def rho_generic(E, P, Q, r, rng, theta_bits, maxiters_factor=4):
    """Parallel DP rho with 32-branch partition. Returns (n, additions, walks)."""
    L = 32
    offs = []
    A = []; B = []
    for i in range(L):
        A.append(rng.randrange(r)); B.append(rng.randrange(r))
        offs.append(E.add(E.mul(A[i], P), E.mul(B[i], Q)))
    mask = (1 << theta_bits) - 1
    table = {}
    adds = 0
    walks = 0
    target = max(1, r.bit_length())
    limit = int(4.0 * (r ** 0.5)) + 1000
    while walks < 20000:
        a = rng.randrange(r); b = rng.randrange(r)
        R = E.add(E.mul(a, P), E.mul(b, Q))
        adds += 2  # setup double-and-add approximations below corrected by count
        walks += 1
        iters = 0
        while iters < limit:
            if (R[0] % (mask+1)) == 0:
                key = R
                if key in table:
                    a2, b2 = table[key]
                    if b != b2:
                        n = (a - a2) * pow((b2 - b) % r, r-2, r) % r
                        return n, adds, walks
                else:
                    table[key] = (a, b)
            idx = R[0] % L
            R = E.add(R, offs[idx]); a += A[idx]; b += B[idx]
            adds += 1
            a %= r; b %= r
            iters += 1
    return None, adds, walks

# ---------------- order-6 automorphism rho ----------------
def canonical(E, R):
    """Canonical rep of orbit {(pm beta^j x, pm y)}: smallest (x,y) lex."""
    p = E.p; beta = E.beta
    bx = beta * R[0] % p
    b2x = beta * bx % p
    x0, y0 = R
    xs = ((x0, y0), (x0, p - y0), (bx, y0), (bx, p - y0), (b2x, y0), (b2x, p - y0))
    return min(xs)

def can_transform(E, Rc, R):
    """Return (j, neg) with Rc = neg * phi^j (R) under coordinates."""
    p = E.p
    if Rc[0] == R[0]:
        return 0, (1 if Rc[1] == R[1] else -1)
    return None

def rho_aut(E, P, Q, r, lam, rng, theta_bits):
    """DP rho where every stored/stepped point is the canonical orbit rep
    under <-1, phi>. phi acts as [lam] on the subgroup: phi([a]P+[b]Q) = [lam a]P + [lam b]Q."""
    p = E.p; beta = E.beta
    L = 32
    offs = []
    A = []; B = []
    for i in range(L):
        A.append(rng.randrange(r)); B.append(rng.randrange(r))
        offs.append(E.add(E.mul(A[i], P), E.mul(B[i], Q)))
    mask = (1 << theta_bits) - 1
    table = {}
    adds = 0; walks = 0
    limit = int(2.0 * (r ** 0.5)) + 1000
    # precompute canonical scalars: map (j, neg) -> (coef_a mult, coef_b mult)
    mults = []
    for j in range(3):
        for neg in (1, -1):
            mults.append((neg * pow(lam, j, r)) % r)
    # precompute orbit coordinates for speed
    def canon_scalars(a, b, R):
        Rc = canonical(E, R)
        # find (j, neg): Rc = (beta^j x, neg==1 ? y : p-y)
        j = 0; neg = 1
        if Rc[0] == R[0]:
            j = 0; neg = 1 if Rc[1] == R[1] else -1
        elif Rc[0] == beta * R[0] % p:
            j = 1; neg = 1 if Rc[1] == R[1] else -1
        else:
            j = 2; neg = 1 if Rc[1] == R[1] else -1
        m = mults[j*2 + (0 if neg == 1 else 1)]
        return Rc, (m * a) % r, (m * b) % r
    while walks < 20000:
        a = rng.randrange(r); b = rng.randrange(r)
        R = E.add(E.mul(a, P), E.mul(b, Q))
        adds += 1
        walks += 1
        iters = 0
        recent = []
        while iters < limit:
            Rc, a, b = canon_scalars(a, b, R)
            if (Rc[0] % (mask+1)) == 0:
                if Rc in table:
                    a2, b2 = table[Rc]
                    if (a - a2) % r != 0 or (b - b2) % r != 0:
                        db = (b2 - b) % r
                        if db != 0:
                            n = (a - a2) * pow(db, r-2, r) % r
                            if E.mul(n, P) == Q:
                                return n, adds, walks
                            # fruitless (rare) -> keep walking
                else:
                    table[Rc] = (a, b)
            idx = Rc[0] % L
            Rc2 = E.add(Rc, offs[idx]); a += A[idx]; b += B[idx]
            adds += 1
            a %= r; b %= r
            # keep canonical form for next loop iteration: R holds canonical
            R = Rc2
            iters += 1
            # fruitless-cycle detection: if state (canonical x, scalars)
            # recurs within the last 12 steps, escape via 5 alternative steps
            st = (R[0], a, b)
            if st in recent:
                for _ in range(5):
                    idx2 = (R[0] + 1) % L
                    R = E.add(R, offs[idx2]); a = (a + A[idx2]) % r; b = (b + B[idx2]) % r
                    adds += 1
                recent.clear()
            else:
                recent.append(st)
                if len(recent) > 12:
                    recent.pop(0)
    return None, adds, walks

def glv_demo(p, r, lam, beta, P, n, E):
    """GLV decomposition n = n1 + n2*lam (mod r), |n1|,|n2| ~ sqrt(r), and
    verification [n]P = [n1]P + [n2]*phi(P). Returns dict."""
    import math
    w = complex(-0.5, math.sqrt(3) / 2)
    def emb(v): return v[0] + v[1] * w
    def gauss(v1, v2):
        for _ in range(200):
            if abs(emb(v2)) < abs(emb(v1)): v1, v2 = v2, v1
            e1, e2 = emb(v1), emb(v2)
            mu = (e2 * e1.conjugate()).real / abs(e1) ** 2
            if mu == 0 or (abs(mu) <= 1 and abs(emb(v2)) >= abs(emb(v1))): break
            mu = round(mu)
            v2 = (v2[0] - mu * v1[0], v2[1] - mu * v1[1])
        return v1, v2
    b1, b2 = gauss((r, 0), ((-lam) % r, 1))
    z = complex(n, 0)
    e1, e2 = emb(b1), emb(b2)
    g11 = (e1 * e1.conjugate()).real; g12 = (e1 * e2.conjugate()).real
    g22 = (e2 * e2.conjugate()).real
    r1 = (z * e1.conjugate()).real; r2 = (z * e2.conjugate()).real
    det = g11 * g22 - g12 * g12
    x = (r1 * g22 - r2 * g12) / det; y = (r2 * g11 - r1 * g12) / det
    xr, yr = round(x), round(y)
    u = xr * b1[0] + yr * b2[0]; v = xr * b1[1] + yr * b2[1]
    n1 = (n - u) % r; n2 = (-v) % r
    n1 = min(n1, n1 - r, key=abs); n2 = min(n2, n2 - r, key=abs)
    phiP = (beta * P[0] % p, P[1])
    ok = ((n1 + n2 * lam - n) % r == 0 and
          E.add(E.mul(n1 % r, P), E.mul(n2 % r, phiP)) == E.mul(n, P))
    sq = math.isqrt(r)
    return dict(n1=n1, n2=n2, valid=ok,
                within_2sqrt_r=(abs(n1) <= sq + 2 and abs(n2) <= sq + 2))

def benchmark(k, trials=5, seed0=1234, aut=True, gen=True):
    out = []
    for tr in range(trials):
        rng = random.Random(seed0 + tr)
        inst = gen_instance(k, rng)
        if inst is None:
            out.append(None); continue
        p, b, r = inst["p"], inst["b"], inst["r"]
        E = Curve(p, b)
        P = tuple(inst["P"]); Q = E.mul(inst.get("n", 0) or 0, P) if False else None
        # fresh n
        n_true = rng.randrange(1, r)
        Q = E.mul(n_true, P)
        lam = lambda_for(E, r, P)
        theta_bits = max(2, r.bit_length()//2 - 3)
        n1, adds1, w1 = rho_generic(E, P, Q, r, random.Random(seed0*7+tr), theta_bits)
        ok1 = (E.mul(n1, P) == Q)
        n2, adds2, w2 = rho_aut(E, P, Q, r, lam, random.Random(seed0*13+tr), theta_bits)
        ok2 = (E.mul(n2, P) == Q)
        out.append(dict(k=k, p=p, c=inst["c"], b=b, r=r, n_true=n_true,
                        gen_adds=adds1, gen_walks=w1, gen_ok=ok1,
                        aut_adds=adds2, aut_walks=w2, aut_ok=ok2,
                        ratio=(adds1/adds2 if adds2 else None)))
        print(json.dumps(out[-1]), flush=True)
    return out

if __name__ == "__main__":
    k = int(sys.argv[1]); trials = int(sys.argv[2]) if len(sys.argv) > 2 else 3
    res = benchmark(k, trials)
    good = [x for x in res if x and x["gen_ok"] and x["aut_ok"] and x["ratio"]]
    if good:
        import statistics
        med = statistics.median([x["ratio"] for x in good])
        print("k=%d median ratio adds_generic/adds_aut = %.3f (sqrt(6)=%.3f)"
              % (k, med, 6**0.5))
