"""Generate matched prime-order toy curves (general G_2 and j=0 CM G_6) at 24..32 bits.
Group order is found by BSGS inside the Hasse interval from a random point (point order > 4 sqrt(p) => unique)."""
import random, json, sys, math

def isprime(n):
    if n < 2: return False
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % q == 0: return n == q
    d, s = n-1, 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x = pow(a, d, n)
        if x in (1, n-1): continue
        for _ in range(s-1):
            x = x*x % n
            if x == n-1: break
        else: return False
    return True

def add(p, a, P, Q):
    if P is None: return Q
    if Q is None: return P
    x1,y1 = P; x2,y2 = Q
    if x1 == x2:
        if (y1+y2) % p == 0: return None
        l = (3*x1*x1 + a) * pow(2*y1, -1, p) % p
    else:
        l = (y2-y1) * pow(x2-x1, -1, p) % p
    x3 = (l*l - x1 - x2) % p
    return (x3, (l*(x1-x3) - y1) % p)

def mul(p, a, k, P):
    R = None
    while k:
        if k & 1: R = add(p, a, R, P)
        P = add(p, a, P, P); k >>= 1
    return R

def rand_point(p, a, b, rng):
    while True:
        x = rng.randrange(p)
        rhs = (x*x*x + a*x + b) % p
        if pow(rhs, (p-1)//2, p) == 1 and rhs != 0:
            # p = 3 mod 4 shortcut not general: use Tonelli via sympy-free Cipolla
            y = sqrt_mod(rhs, p)
            return (x, y)

def sqrt_mod(n, p):
    if p % 4 == 3: return pow(n, (p+1)//4, p)
    q, s = p-1, 0
    while q % 2 == 0: q //= 2; s += 1
    z = 2
    while pow(z, (p-1)//2, p) != p-1: z += 1
    m, c, t, r = s, pow(z, q, p), pow(n, q, p), pow(n, (q+1)//2, p)
    while t != 1:
        i, t2 = 0, t
        while t2 != 1: t2 = t2*t2 % p; i += 1
        b = pow(c, 1 << (m-i-1), p)
        m, c, t, r = i, b*b % p, t*b*b % p, r*b % p
    return r

def group_order(p, a, b, rng):
    """Order of E(F_p) if some random point has order > 4 sqrt(p); returns (N, P) or None."""
    P = rand_point(p, a, b, rng)
    lo = p + 1 - 2*math.isqrt(p) - 2
    w = 4*math.isqrt(p) + 6
    m = math.isqrt(w) + 1
    # find k in [lo, lo+w] with [k]P = O ; baby steps jP, giant steps
    baby = {}
    R = None
    for j in range(m+1):
        baby[R] = j if R not in baby else baby[R]
        R = add(p, a, R, P)
    base = mul(p, a, lo, P)
    # [lo + i*m + j]P = O  <=>  [lo+i*m]P = -[j]P
    G = mul(p, a, m, P)
    cur = base
    sols = []
    for i in range(w//m + 2):
        if cur is None:
            key = None
        else:
            key = (cur[0], (-cur[1]) % p)
        if key in baby:
            sols.append(lo + i*m + baby[key])
        cur = add(p, a, cur, G)
    sols = [s for s in sols if mul(p, a, s, P) is None]
    if len(sols) != 1: return None
    return sols[0], P

def gen(bits, family, seed):
    rng = random.Random(seed)
    while True:
        p = rng.randrange(1 << (bits-1), 1 << bits) | 1
        if not isprime(p) or p < 100: continue
        if family == "cm" and p % 3 != 1: continue
        for _ in range(60):
            if family == "cm":
                a, b = 0, rng.randrange(1, p)
            else:
                a, b = rng.randrange(p), rng.randrange(1, p)
                if (4*a**3 + 27*b*b) % p == 0: continue
            res = group_order(p, a, b, rng)
            if res is None: continue
            N, P = res
            if isprime(N) and N != p and N > (1 << (bits-2)):
                return dict(p=p, a=a, b=b, N=N, P=list(P), family=family, bits=bits)

if __name__ == "__main__":
    out = []
    for bits in (24, 26, 28, 32):
        for fam in ("gen", "cm"):
            for idx in range(int(sys.argv[1]) if len(sys.argv) > 1 else 3):
                c = gen(bits, fam, 1000*bits + 10*idx + (1 if fam == "cm" else 0))
                if fam == "cm":
                    p, N, P = c["p"], c["N"], tuple(c["P"])
                    # beta: cube root of unity mod p; lambda: eigenvalue mod N with phi(P)=[lambda]P
                    g = 2
                    while True:
                        beta = pow(g, (p-1)//3, p)
                        if beta != 1: break
                        g += 1
                    phiP = (beta*P[0] % p, P[1])
                    lam = None
                    for l in range(2, 1):  # placeholder
                        pass
                    # roots of l^2+l+1 mod N
                    d = (-3) % N
                    s = sqrt_mod(d, N)
                    for cand in ((-1+s) * pow(2, -1, N) % N, (-1-s) * pow(2, -1, N) % N):
                        if mul(p, c["a"], cand, P) == phiP: lam = cand
                    if lam is None:
                        beta = beta*beta % p
                        phiP = (beta*P[0] % p, P[1])
                        for cand in ((-1+s) * pow(2, -1, N) % N, (-1-s) * pow(2, -1, N) % N):
                            if mul(p, c["a"], cand, P) == phiP: lam = cand
                    assert lam is not None and (lam*lam + lam + 1) % N == 0
                    c["beta"], c["lam"] = beta, lam
                out.append(c)
                print(bits, fam, c["p"], c["N"], file=sys.stderr)
    json.dump(out, open("curves.json", "w"))
