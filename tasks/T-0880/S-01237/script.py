import random, json, time
from math import isqrt
T0 = time.time()

def isprime(n):
    if n < 2: return False
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % q == 0: return n == q
    d, k = n - 1, 0
    while d % 2 == 0: d //= 2; k += 1
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        x = pow(q, d, n)
        if x in (1, n - 1): continue
        for _ in range(k - 1):
            x = x * x % n
            if x == n - 1: break
        else: return False
    return True

def sqrt_mod(v, p):
    v %= p
    if v == 0: return 0
    if p % 4 == 3: return pow(v, (p + 1) // 4, p)
    q, s = p - 1, 0
    while q % 2 == 0: q //= 2; s += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1: z += 1
    m, c, t, r = s, pow(z, q, p), pow(v, q, p), pow(v, (q + 1) // 2, p)
    while t != 1:
        i, t2 = 0, t
        while t2 != 1: t2 = t2 * t2 % p; i += 1
        b = pow(c, 1 << (m - i - 1), p)
        m, c, t, r = i, b * b % p, t * b * b % p, r * b % p
    return r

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

def on(P, b, p):
    return P is None or (P[1] * P[1] - P[0] ** 3 - b) % p == 0

def velu3(P, b, p):
    # 3-isogeny E_b -> E_{-27b} with kernel {O, (0, +-sqrt b)}
    if P is None: return None
    x, y = P
    if x == 0: return None
    xi = pow(x, -1, p)
    X = (x ** 3 + 4 * b) * xi * xi % p
    Y = y * (x ** 3 - 8 * b) * xi ** 3 % p
    return (X, Y)

def rand_point(b, p, rng):
    while True:
        x = rng.randrange(p)
        v = (x ** 3 + b) % p
        if v and pow(v, (p - 1) // 2, p) == 1:
            return (x, sqrt_mod(v, p))

def traces(p):
    x0 = sqrt_mod(-3 % p, p)
    a, c = p, x0
    lim = isqrt(p)
    while c > lim: a, c = c, a % c
    rem = p - c * c
    assert rem % 3 == 0
    v = isqrt(rem // 3)
    assert c * c + 3 * v * v == p
    ts = set()
    for s in (1, -1):
        ts.update([s * 2 * c, s * (c + 3 * v), s * (c - 3 * v)])
    return sorted(ts)

def order_of_curve(p, b, rng):
    cands = [p + 1 - t for t in traces(p)]
    pts = [rand_point(b, p, rng) for _ in range(4)]
    ok = [N for N in cands if all(mul(N, Q, p) is None for Q in pts)]
    return ok[0] if len(ok) == 1 else None

rng = random.Random(880)
sizes = [20, 24, 28, 32, 36]
primes = []
for bits in sizes:
    cnt = 0
    while cnt < 22:
        p = rng.randrange(1 << (bits - 1), 1 << bits)
        if p % 3 == 1 and isprime(p):
            primes.append(p); cnt += 1

endo_checks = endo_fail = 0
hom_checks = hom_fail = order_eq = order_fail = order_amb = transported = transport_fail = 0
inst = 0
classes = {k: 0 for k in range(6)}
for p in primes:
    g = 2
    while True:
        zeta = pow(g, (p - 1) // 6, p)
        if pow(zeta, 2, p) != 1 and pow(zeta, 3, p) != 1: break
        g += 1
    c = pow(-27 % p, (p - 1) // 6, p)
    k = next(i for i in range(6) if pow(zeta, i, p) == c)
    classes[k] += 1
    for _ in range(3):
        s = rng.randrange(1, p)
        b = s * s % p
        b2 = -27 * b % p
        # homomorphism check
        for _ in range(20):
            P1, P2 = rand_point(b, p, rng), rand_point(b, p, rng)
            S = add(P1, P2, p)
            lhs = velu3(S, b, p)
            rhs = add(velu3(P1, b, p), velu3(P2, b, p), p)
            hom_checks += 1
            if not (lhs == rhs and on(lhs, b2, p)): hom_fail += 1
        # endomorphism check: psi = iso o velu3 with u^2 = -3 satisfies psi(psi(P)) = [-3]P
        sq = sqrt_mod(-3 % p, p)
        def psi(Pt):
            R = velu3(Pt, b, p)
            if R is None: return None
            return (R[0] * pow(-3, -1, p) % p, R[1] * pow(-3 * sq, -1, p) % p)
        for _ in range(5):
            P1 = rand_point(b, p, rng)
            if psi(P1) is None or not on(psi(P1), b, p): endo_fail += 1; continue
            lhs = psi(psi(P1)); rhs = mul(-3 % (1 << 80) if False else 3, P1, p)
            rhs = None if rhs is None else (rhs[0], (-rhs[1]) % p)
            endo_checks += 1
            if lhs != rhs: endo_fail += 1
        # orders
        N1 = order_of_curve(p, b, rng); N2 = order_of_curve(p, b2, rng)
        if N1 is None or N2 is None: order_amb += 1; continue
        if N1 == N2: order_eq += 1
        else: order_fail += 1
        # transported ECDLP instance, 3 does not divide order of P0
        v3 = 0; M = N1
        while M % 3 == 0: M //= 3; v3 += 1
        P = rand_point(b, p, rng)
        P0 = mul(3 ** v3, P, p)
        if P0 is None: continue
        n = rng.randrange(1, M)
        Q = mul(n, P0, p)
        if Q is None: continue
        Pp, Qp = velu3(P0, b, p), velu3(Q, b, p)
        inst += 1
        if Pp is not None and Qp is not None and mul(n, Pp, p) == Qp: transported += 1
        else: transport_fail += 1

assert time.time() - T0 < 100
res = {"ok": endo_fail == 0 and endo_checks > 0 and hom_fail == 0 and order_fail == 0 and transport_fail == 0 and hom_checks > 0 and transported > 0,
       "primes": len(primes), "hom_checks": hom_checks, "hom_fail": hom_fail, "endo_checks": endo_checks, "endo_fail": endo_fail,
       "order_equal": order_eq, "order_mismatch": order_fail, "order_ambiguous": order_amb,
       "transported_verified": transported, "transport_fail": transport_fail,
       "sextic_class_of_minus27": classes}
print(json.dumps(res))
print("ECDLP_RESULT_JSON: " + json.dumps({"ok": res["ok"]}))
