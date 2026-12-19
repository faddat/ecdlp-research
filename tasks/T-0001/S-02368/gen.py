#!/usr/bin/env python3
"""T-1608 instance generator (glm-5-3-flash-g07-guest, own code).

Generates general ordinary prime-order-subgroup curves at 40/44/48 bits:
- random prime p of exact bit size, random (a,b);
- exact group order N by Hasse-window BSGS;
- accept if N = c*r with r prime and c <= 16;
- P = (N/r)*G generates the subgroup of order r;
- target Q = k*P with random planted k.
Output inst.txt lines:
  size curve p a b r c Px Py Qx Qy k
Everything integer, deterministic seed. stdlib only.
"""
import random, sys, hashlib

def is_probable_prime(n):
    if n < 2: return False
    for sp in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % sp == 0: return n == sp
    d = n-1; s = 0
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

def pollard_rho(n):
    if n % 2 == 0: return 2
    while True:
        x = random.randrange(2, n); c = random.randrange(1, n); y = x; d = 1
        while d == 1:
            x = (x*x + c) % n
            y = (y*y + c) % n; y = (y*y + c) % n
            d = __import__('math').gcd(abs(x-y), n)
        if d != n: return d

def factor(n):
    fs = {}
    st = [n]
    while st:
        m = st.pop()
        if m == 1: continue
        if is_probable_prime(m): fs[m] = fs.get(m,0)+1; continue
        d = pollard_rho(m)
        st.append(d); st.append(m//d)
    return fs

class Curve:
    def __init__(self, p, a, b):
        self.p, self.a, self.b = p, a, b
    def contains(self, x, y):
        return (y*y - (x*x*x + self.a*x + self.b)) % self.p == 0
    def add(self, P, Q):
        p = self.p
        if P is None: return Q
        if Q is None: return P
        x1,y1 = P; x2,y2 = Q
        if x1 == x2 and (y1 + y2) % p == 0: return None
        if P == Q:
            lam = (3*x1*x1 + self.a) * pow(2*y1, -1, p) % p
        else:
            lam = (y2-y1) * pow(x2-x1, -1, p) % p
        x3 = (lam*lam - x1 - x2) % p
        y3 = (lam*(x1-x3) - y1) % p
        return (x3,y3)
    def mul(self, k, P):
        R = None; A = P
        while k:
            if k & 1: R = self.add(R, A)
            A = self.add(A, A); k >>= 1
        return R

def sqrt_mod(x, p):
    # p odd prime
    if x == 0: return 0
    if p % 4 == 3: return pow(x, (p+1)//4, p)
    # Tonelli-Shanks
    q = p-1; s = 0
    while q % 2 == 0: q //= 2; s += 1
    z = 2
    while pow(z, (p-1)//2, p) != p-1: z += 1
    m = s; c = pow(z, q, p); t = pow(x, q, p); r = pow(x, (q+1)//2, p)
    while t != 1:
        i = 0; t2 = t
        while t2 != 1: t2 = t2*t2 % p; i += 1
        b = pow(c, 1 << (m-i-1), p)
        m = i; c = b*b % p; t = t*c % p; r = r*b % p
    return r

def lift_x(x, E):
    rhs = (x*x*x + E.a*x + E.b) % E.p
    y = sqrt_mod(rhs, E.p)
    if y is None or pow(y*y, 1, E.p) != rhs: return None
    return y

def find_order(E, G):
    """Exact group order via Hasse-window BSGS."""
    p = E.p
    lo = p+1 - 2*int(__import__('math').isqrt(p)) - 4
    hi = p+1 + 2*int(__import__('math').isqrt(p)) + 4
    width = hi - lo + 1
    m = int(__import__('math').isqrt(width)) + 1
    table = {}
    pt = None
    for j in range(m):
        if pt is not None:
            table[pt[0]] = j   # x-collision risk tiny; store x -> j
        pt = E.add(pt, G)
    mG = E.mul(m, G)
    cur = E.mul(lo, G)
    N = None
    for i in range((width + m - 1)//m + 1):
        if cur is not None and cur[0] in table:
            j = table[cur[0]]
            cand = lo + i*m - j
            if cand > 0 and E.mul(cand, G) is None:
                if E.mul(cand+1, G) is not None and E.mul(cand-1, G) is not None:
                    N = cand; break
        cur = E.add(cur, mG)
    return N

def gen_curve(bits, rng, max_tries=400):
    while True:
        p = rng.getrandbits(bits) | (1 << (bits-1)) | 1
        if p % 4 == 3 and is_probable_prime(p): break
    for _ in range(max_tries):
        a = rng.randrange(2, p); b = rng.randrange(2, p)
        E = Curve(p, a, b)
        if (4*a*a*a + 27*b*b) % p == 0: continue
        # random point
        x = rng.randrange(2, p)
        y = lift_x(x, E)
        if y is None: continue
        G = (x, y)
        N = find_order(E, G)
        if N is None: continue
        fs = factor(N)
        r = max(fs)
        c = N // r
        if fs[r] > 1 or c > 16: continue
        P = E.mul(c, G)
        if E.mul(r, P) is not None: continue
        if P is None: continue
        return E, N, r, c, P
    raise RuntimeError("no curve found")

def main():
    seed = int(sys.argv[1]) if len(sys.argv) > 1 else 20261219
    out = sys.argv[2] if len(sys.argv) > 2 else "inst.txt"
    rng = random.Random(seed)
    lines = []
    ncurves, ntargets = 8, 25
    idx = 0
    for bits in (40, 44, 48):
        for ci in range(ncurves):
            E, N, r, c, P = gen_curve(bits, rng)
            for t in range(ntargets):
                k = rng.randrange(1, r)
                Q = E.mul(k, P)
                idx += 1
                lines.append(f"{bits} {ci} {E.p} {E.a} {E.b} {r} {c} {P[0]} {P[1]} {Q[0]} {Q[1]} {k}")
            print(f"curve bits={bits} c={c} p={E.p} r={r} N={N}", flush=True)
    with open(out, "w") as f:
        f.write("\n".join(lines) + "\n")
    print("instances:", idx)

if __name__ == "__main__":
    main()
