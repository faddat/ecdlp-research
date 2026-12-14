import json, random, time
from math import isqrt, gcd
T0 = time.time()
LIM = 1 << 20
SV = LIM + 4000
sv = bytearray([1]) * (SV + 1); sv[0] = sv[1] = 0
for i in range(2, isqrt(SV) + 1):
    if sv[i]: sv[i * i::i] = bytearray(len(sv[i * i::i]))
SP = [i for i in range(2, 1100) if sv[i]]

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

def traces(p):
    x0 = sqrt_mod(-3 % p, p); a, c = p, x0; lim = isqrt(p)
    while c > lim: a, c = c, a % c
    rem = p - c * c
    v = isqrt(rem // 3)
    assert rem % 3 == 0 and c * c + 3 * v * v == p
    ts = set()
    for s in (1, -1): ts.update([s * 2 * c, s * (c + 3 * v), s * (c - 3 * v)])
    return sorted(ts)

def factor_primes(n):
    f = []
    for q in SP:
        if q * q > n: break
        if n % q == 0:
            f.append(q)
            while n % q == 0: n //= q
    if n > 1: f.append(n)
    return f

def order(a, n, fac):
    o = n
    for q in fac:
        while o % q == 0 and pow(a, o // q, n + 1 if False else MOD[0]) == 1: o //= q
    return o
MOD = [0]
def mord(a, r, fac):
    o = r - 1
    for q in fac:
        while o % q == 0 and pow(a, o // q, r) == 1: o //= q
    return o

curves = 0; mu_ok = 0; mu_fail = 0
ratio = {}          # (r-1)/ord(mu) -> count
small = []; bigidx = []; sampled = []
for p in range(7, LIM):
    if p % 3 != 1 or not sv[p]: continue
    for t in traces(p):
        r = p + 1 - t
        if r <= 3 or not sv[r]: continue
        curves += 1
        lam = (-1 + sqrt_mod(-3 % r, r)) * pow(2, -1, r) % r
        assert (lam * lam + lam + 1) % r == 0
        mu = (1 + 2 * lam) % r
        if mu * mu % r == (-3) % r: mu_ok += 1
        else: mu_fail += 1
        fac = factor_primes(r - 1)
        om = mord(mu, r, fac)
        om2 = mord((-mu) % r, r, fac)
        ol = mord(lam, r, fac)  # 3
        # subgroup <mu, -lam> in the cyclic group: order lcm(ord mu, 6)
        sub = om * 6 // gcd(om, 6)
        idx = (r - 1) // sub
        k = (r - 1) // om
        ratio[k] = ratio.get(k, 0) + 1
        if om < 1000 or om2 < 1000: small.append((p, r, om, om2))
        if idx > 10: bigidx.append((p, r, idx))
        sampled.append((p, r, lam, mu))

# isogeny/endomorphism action: psi = phi - phi^2 acts as [mu] on a random point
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
rng = random.Random(889)
act_ok = act_fail = act_total = 0
for (p, r, lam, mu) in rng.sample(sampled, 1000):
    beta = next(pow(g, (p - 1) // 3, p) for g in range(2, p) if pow(g, (p - 1) // 3, p) != 1)
    while True:
        b = rng.randrange(1, p); x = rng.randrange(p); v = (x ** 3 + b) % p
        if pow(v, (p - 1) // 2, p) != 1: continue
        P = (x, sqrt_mod(v, p))
        if mul(r, P, p) is None and r > 3: break   # b is in the twist with order r (r prime)
    phi = (beta * P[0] % p, P[1])
    phi2 = (beta * phi[0] % p, P[1])
    neg = (phi2[0], (-phi2[1]) % p)
    psiP = add(phi, neg, p)
    # phi(P) = [lam]P or [lam^2]P depending on beta choice; mu for that choice
    lam_used = next(l for l in (lam, lam * lam % r) if mul(l, P, p) == phi)
    mu_used = (1 + 2 * lam_used) % r
    act_total += 1
    if psiP == mul(mu_used, P, p): act_ok += 1
    else: act_fail += 1

assert time.time() - T0 < 110
dist = {k: ratio[k] for k in sorted(ratio)[:12]}
res = {"ok": mu_fail == 0 and act_fail == 0 and act_ok == 1000,
       "prime_order_curves_r_gt_3": curves, "mu_squared_minus3_ok": mu_ok, "mu_squared_fail": mu_fail,
       "psi_acts_as_mu_ok": act_ok, "psi_fail": act_fail,
       "index_of_mu_dist_(r-1)/ord_mu_smallest12": dist, "distinct_values": len(ratio),
       "ord_mu_below_1000_count": len(small), "ord_mu_below_1000_list": small[:40],
       "ord_mu_below_1000_max_r": max(x[1] for x in small), "ord_mu_below_1000_with_r_gt_10000": sum(1 for x in small if x[1] > 10000), "max_subgroup_index": max(x[2] for x in bigidx), "subgroup_index_gt_10_with_r_gt_10000": sum(1 for x in bigidx if x[1] > 10000), "subgroup_index_gt_10_count": len(bigidx), "subgroup_index_gt_10_first": bigidx[:20],
       "seconds": round(time.time() - T0, 1)}
print(json.dumps(res))
print("ECDLP_RESULT_JSON: " + json.dumps({"ok": res["ok"]}))
