import json, random, time, math
import hnp, analyze
t0 = time.time()
R = json.load(open("results.json")); A = json.load(open("analysis.json"))
def isp(n):
    i = 2
    while i * i <= n:
        if n % i == 0: return False
        i += 1
    return True
r32 = R['setup']['32']['r']; assert isp(r32) and isp(r32 + 0)   # 32-bit: trial division
import escape
cv = R['setup']['32']['curve']; P = tuple(cv['P'])
assert escape.mul_a(r32, P, cv['a'], cv['p']) is None and (P[1] ** 2 - P[0] ** 3 - cv['a'] * P[0] - cv['b']) % cv['p'] == 0
for b in ('48', '64'):
    n = R['setup'][b]['r']; assert pow(2, n - 1, n) == 1 and pow(3, n - 1, n) == 1 and pow(5, n - 1, n) == 1 and n.bit_length() == int(b)
# every 32-bit success was checked with [d]P == Q inside the run
assert all(x['curve_verified'] == x['ok'] for x in R['results'] if x['bits'] == 32) and sum(x['ok'] for x in R['results'] if x['bits'] == 32) > 0
# replay all 32-bit cells and the 48/64-bit cells with m <= 13 (deterministic seeds): the success counts must be identical
replayed = 0
for x in R['results']:
    if x['bits'] == 32 or x['m'] <= 13:
        rr = R['setup'][str(x['bits'])]['r']; rng = random.Random(961000 + 1000 * x['bits'] + 100 * x['l'] + x['m']); ok = 0
        for _ in range(x['n']):
            d, ts, a = hnp.instance(rr, x['l'], x['m'], rng); got = hnp.attack(rr, x['l'], ts, a)
            if got == d: ok += 1
        assert ok == x['ok'], (x['bits'], x['l'], x['m'], ok, x['ok']); replayed += 1
B = analyze.build(R)
for k in B: assert B[k]['mstar'] == A[k]['mstar']
assert time.time() - t0 < 110
print(json.dumps({"ok": True, "cells_total": len(R['results']), "cells_replayed": replayed, "instances_total": sum(x['n'] for x in R['results']), "ratio_mstar_over_bits_per_l_32bit_l4": round(B['32,4']['ratio'], 3)}))
