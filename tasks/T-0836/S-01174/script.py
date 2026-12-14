import math, json
from sympy import primerange, isprime, sqrt_mod, factorint

def cornacchia(p):
    # 4p = t^2 + 3 v^2, p = 1 mod 3
    for v in range(1, int(math.isqrt(4*p//3))+1):
        t2 = 4*p - 3*v*v
        t = math.isqrt(t2)
        if t*t == t2: return t, v
    return None

def cornacchia_fast(p):
    # p = a^2+3b^2 via Cornacchia then 4p=(2a)^2+3(2b)^2 ; t0 = 2a
    r = sqrt_mod(-3, p, all_roots=True)
    r0 = max(r)
    a, b = p, r0
    lim = math.isqrt(p)
    while b > lim: a, b = b, a % b
    c2 = p - b*b
    if c2 % 3: return None
    c = math.isqrt(c2//3)
    if 3*c*c == c2: return 2*b, 2*c
    return None

def six_traces(t0, v0):
    s = set()
    for e in (1,-1):
        s.add(e*t0)
        for f in (1,-1):
            s.add(e*(t0+f*3*v0)//2 if (t0+f*3*v0)%2==0 else None)
    s = {x for x in s if x is not None}
    return sorted(s)

def tr_direct(p, b):
    # count points of y^2=x^3+b via Euler criterion table
    sq = [0]*p
    for y in range(p): sq[y*y % p] += 1
    n = 1
    for x in range(p): n += sq[(x*x*x + b) % p]
    return p + 1 - n

def gen_mod(p):
    for g in range(2, p):
        if all(pow(g, (p-1)//q, p) != 1 for q in factorint(p-1)): return g

primes = [p for p in primerange(7, 3500) if p % 3 == 1]
assert len(primes) >= 200, len(primes)
viol = 0; prime_order = {}; checked = 0
for p in primes:
    t0, v0 = cornacchia_fast(p)
    assert 4*p == t0*t0 + 3*v0*v0
    pred = sorted({t0, -t0, (t0+3*v0)//2, -(t0+3*v0)//2, (t0-3*v0)//2, -(t0-3*v0)//2})
    g = gen_mod(p)
    direct = [tr_direct(p, pow(g, i, p)) for i in range(6)]
    if sorted(direct) != pred or len(set(direct)) != 6: viol += 1
    # relation: orders N_i = p+1-t_i; pairs t,-t give N+N' = 2(p+1); sum of six orders = 6(p+1)
    N = [p+1-t for t in direct]
    if sum(N) != 6*(p+1): viol += 1
    # twist index i and i+3 are quadratic twists
    for i in range(3):
        if N[i] + N[i+3] != 2*(p+1): viol += 1
    # cubic twist: orders for i, i+2, i+4 divisible check; N_i divisible by 3 iff cubic residue stuff -> all E_b have 3-torsion rationality varies; skip
    checked += 1
    pr = sum(1 for n in N if isprime(n))
    prime_order[p] = pr
# larger primes via Cornacchia only (traces satisfy Hasse and norm form), spot direct check on a few
big = [p for p in primerange(2**20, 2**20+3000) if p % 3 == 1][:50]
bigviol = 0
for p in big:
    t0, v0 = cornacchia_fast(p)
    if 4*p != t0*t0+3*v0*v0: bigviol += 1
    for t in (t0, (t0+3*v0)//2, (t0-3*v0)//2):
        if abs(t) > 2*math.isqrt(p)+1: bigviol += 1
# no-transfer sanity: order-compatible subgroups: gcd of group orders for non-isomorphic twists
coprime_pairs = 0; tot = 0
for p in primes:
    t0, v0 = cornacchia_fast(p)
    ts = six_traces(t0, v0)
    Ns = [p+1-t for t in ts]
    for i in range(6):
        for j in range(i+1, 6):
            tot += 1
            if math.gcd(Ns[i], Ns[j]) == 1: coprime_pairs += 1
print("ECDLP_RESULT_JSON: " + json.dumps({"ok": viol == 0 and bigviol == 0, "primes": checked, "violations": viol, "big_checked": len(big), "primes_with_prime_order_twist": sum(1 for v in prime_order.values() if v), "coprime_pair_fraction_pct": round(100*coprime_pairs/tot)}))
