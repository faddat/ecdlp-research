import math, json, random
random.seed(836)

def isprime(n):
    if n < 2: return False
    for q in (2, 3, 5, 7, 11, 13):
        if n % q == 0: return n == q
    d, s = n - 1, 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if a % n == 0: continue
        x = pow(a, d, n)
        if x in (1, n - 1): continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1: break
        else: return False
    return True

def factor(n):
    f, d = {}, 2
    while d * d <= n:
        while n % d == 0: f[d] = f.get(d, 0) + 1; n //= d
        d += 1
    if n > 1: f[n] = f.get(n, 0) + 1
    return f

def prim_root(p):
    qs = list(factor(p - 1))
    g = 2
    while any(pow(g, (p - 1) // q, p) == 1 for q in qs): g += 1
    return g

def cornacchia(p, g):
    # p = a^2 + 3 c^2 via sqrt(-3) = 2w + 1, w = g^((p-1)/3), then Euclid
    w = pow(g, (p - 1) // 3, p)
    r = (2 * w + 1) % p
    assert (r * r + 3) % p == 0
    a, b = p, r
    lim = math.isqrt(p)
    while b > lim: a, b = b, a % b
    c2 = p - b * b
    assert c2 % 3 == 0
    c = math.isqrt(c2 // 3)
    assert b * b + 3 * c * c == p
    return b, c

def traces(a, c):
    return sorted({2 * a, -2 * a, a + 3 * c, -(a + 3 * c), a - 3 * c, -(a - 3 * c)})

def count_direct(p, b):
    sq = [0] * p
    for y in range(p): sq[y * y % p] += 1
    return 1 + sum(sq[(x * x * x + b) % p] for x in range(p))

# affine arithmetic on y^2 = x^3 + b; None is the point at infinity
def add(P, Q, p):
    if P is None: return Q
    if Q is None: return P
    x1, y1 = P; x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0: return None
        l = 3 * x1 * x1 * pow(2 * y1, -1, p) % p
    else:
        l = (y2 - y1) * pow(x2 - x1, -1, p) % p
    x3 = (l * l - x1 - x2) % p
    return (x3, (l * (x1 - x3) - y1) % p)

def mul(k, P, p):
    R = None
    while k:
        if k & 1: R = add(R, P, p)
        P = add(P, P, p); k >>= 1
    return R

def sqrt_mod(n, p):
    # Tonelli-Shanks, returns None for non-residues
    n %= p
    if n == 0: return 0
    if pow(n, (p - 1) // 2, p) != 1: return None
    q, s = p - 1, 0
    while q % 2 == 0: q //= 2; s += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1: z += 1
    m, cc, t, r = s, pow(z, q, p), pow(n, q, p), pow(n, (q + 1) // 2, p)
    while t != 1:
        i, tt = 0, t
        while tt != 1: tt = tt * tt % p; i += 1
        bb = pow(cc, 1 << (m - i - 1), p)
        m, cc, t, r = i, bb * bb % p, t * bb * bb % p, r * bb % p
    return r

def rand_point(p, b):
    while True:
        x = random.randrange(p)
        y = sqrt_mod(x * x * x + b, p)
        if y is not None and y != 0: return (x, y)

def curve_order(p, b, cand):
    # candidate orders in the Hasse interval; keep those annihilating several random points
    keep = list(cand)
    for _ in range(5):
        P = rand_point(p, b)
        keep = [N for N in keep if mul(N, P, p) is None]
    return keep

DIRECT_MAX = 1500       # direct point counting of all six twists
ORDER_MAX = 1 << 20     # annihilation check on points for the remaining primes
primes = [p for p in range(7, ORDER_MAX) if p % 3 == 1 and isprime(p)]
small = [p for p in primes if p < DIRECT_MAX]
mid = [p for p in primes if p >= 40000][:150]          # between 2^15 and 2^20
big = [p for p in primes if p >= (1 << 20) - 20000][:20]

viol = {"trace_set": 0, "bijection": 0, "pair": 0, "sum": 0, "two_div": 0, "three_div": 0,
        "gcd": 0, "distinct": 0, "iso_ext": 0}
stats = {"direct": 0, "annihilation": 0, "cornacchia_only": 0, "prime_order_twists": 0,
         "primes_with_prime_order": 0, "primes_with_semiprime_cofactor": 0, "mean_prime_twists": 0}
pto = 0; ptw = 0

def analyze(p, orders, a, c, g):
    global pto, ptw
    t = traces(a, c)
    N = orders                       # N[i] = #E_{g^i}(F_p)
    if sorted(p + 1 - n for n in N) != t: viol["trace_set"] += 1
    if len(set(N)) != 6: viol["distinct"] += 1
    for i in range(3):
        if N[i] + N[i + 3] != 2 * (p + 1): viol["pair"] += 1
    if sum(N) != 6 * (p + 1): viol["sum"] += 1
    for i in range(6):
        if (N[i] % 2 == 0) != (i % 3 == 0): viol["two_div"] += 1     # 2 | N iff b is a cube
        if i % 2 == 0 and N[i] % 3 != 0: viol["three_div"] += 1       # b square gives 3-torsion (0, sqrt b)
    for i in range(6):
        for j in range(i + 1, 6):
            if math.gcd(N[i], N[j]) > 4 * math.isqrt(p) + 4: viol["gcd"] += 1   # gcd divides t_i - t_j, |t_i - t_j| <= 4 sqrt(p)
    # extension-field isomorphism: E_b ~ E_b' over F_{p^k} iff (b'/b)^((p^k-1)/6) = 1 iff ord(class) | k
    for d in range(1, 6):
        x = pow(g, d, p)
        kmin = next(k for k in range(1, 7) if pow(x, (p ** k - 1) // 6, p) == 1)
        if kmin != 6 // math.gcd(6, d): viol["iso_ext"] += 1
    npr = sum(1 for n in N if isprime(n))
    stats["prime_order_twists"] += npr; ptw += 6
    if npr: stats["primes_with_prime_order"] += 1
    return npr

for p in small:
    g = prim_root(p); a, c = cornacchia(p, g)
    N = [count_direct(p, pow(g, i, p)) for i in range(6)]
    analyze(p, N, a, c, g); stats["direct"] += 1

for p in mid:
    g = prim_root(p); a, c = cornacchia(p, g)
    cand = [p + 1 - t for t in traces(a, c)]
    N = []
    for i in range(6):
        k = curve_order(p, pow(g, i, p), cand)
        N.append(k[0] if len(k) == 1 else -1)
    if -1 in N or len(set(N)) != 6: viol["bijection"] += 1
    else: analyze(p, N, a, c, g)
    stats["annihilation"] += 1

for p in big:
    g = prim_root(p); a, c = cornacchia(p, g)
    cand = [p + 1 - t for t in traces(a, c)]
    N = []
    for i in range(6):
        k = curve_order(p, pow(g, i, p), cand)
        N.append(k[0] if len(k) == 1 else -1)
    if -1 in N or len(set(N)) != 6: viol["bijection"] += 1
    else: analyze(p, N, a, c, g)
    stats["annihilation"] += 1

total = stats["direct"] + stats["annihilation"]
ok = all(v == 0 for v in viol.values()) and total >= 200
res = {"ok": ok, "primes": total, "violations": sum(viol.values()), "max_prime": max(big),
       "min_prime_annihilation": min(mid)}
print("ECDLP_RESULT_JSON: " + json.dumps(res))
print(json.dumps({"detail": viol, "stats": stats, "prime_order_share_pct": round(100 * stats["prime_order_twists"] / ptw, 1)}))
