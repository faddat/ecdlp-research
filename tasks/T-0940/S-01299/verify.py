import json, random, time
from rule import *
t0 = time.time()
data = {int(k): v for k, v in json.load(open("brute_traces.json")).items()}
P = [p for p in range(7, 1 << 16) if p % 3 == 1 and isp(p)]
assert sorted(data) == P
def py_trace(b, p):
    """independent pure-Python trace by Legendre sum, grouped by cubes"""
    qr = bytearray(p)
    for y in range(1, p): qr[y * y % p] = 1
    m = {}
    for x in range(p): c = x * x * x % p; m[c] = m.get(c, 0) + 1
    N = 1
    for c, mult in m.items():
        v = (c + b) % p
        N += mult if v == 0 else (2 * mult if qr[v] else 0)
    return p + 1 - N
pairs = mism = 0; sets_ok = 0
for p in P:
    g, trs = data[p]; A, B = pi = primary_pi(p)
    assert A % 3 == 2 and B % 3 == 0 and A * A - A * B + B * B == p
    expect = {2 * A - B, A - 2 * B, A + B, -(2 * A - B), -(A - 2 * B), -(A + B)}
    assert set(trs) <= expect and len(set(trs)) == 6 and sum(trs) == 0, p   # six distinct traces, closed form
    sets_ok += 1
    for k in range(6):
        pairs += 1; b = pow(g, k, p)
        if rule_trace(b, p, pi) != trs[k]: mism += 1
assert mism == 0
# independent live brute force: all primes < 3000 and 30 random larger primes (checks the stored C data and the rule)
live = [p for p in P if p < 3000] + random.Random(5).sample([p for p in P if p >= 3000], 30)
for p in live:
    g, trs = data[p]
    for k in range(6):
        b = pow(g, k, p); assert py_trace(b, p) == trs[k], (p, k)
print(json.dumps({"ok": True, "primes": len(P), "pairs_checked": pairs, "mismatches": mism, "live_primes_recounted": len(live)}))
assert time.time() - t0 < 110
