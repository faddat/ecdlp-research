import json, math, time
import census
t0 = time.time()
stored = json.load(open("census.json")); brute = {int(k): v for k, v in json.load(open("brute_traces.json")).items()}
# 1. trace sets from Cornacchia (4p = u^2 + 3 v^2) equal exact brute-force Legendre-sum traces for every p < 2^16
for p, (g, trs) in brute.items(): assert census.traces(p) == sorted(trs), p
# 2. full census p < 2^22, recomputed live
D, SL, SG = census.run()
for k, v in D.items(): assert stored["D"][str(k)] == v, k
C = census.local_factor(10000); assert abs(C - stored["C"]) < 1e-12
tot = sum(v[2] for v in D.values()); pred = C * sum(SL.values())
# 3. structural facts used by the heuristic: 4 | order for the two twists with trace +-2x, others odd; 3 | order for exactly 3 twists
import random
rng = random.Random(1); S = census.sieve(1 << 12)
for p in [q for q in range(7, 1 << 12) if q % 3 == 1 and S[q]]:
    Ns = [p + 1 - t for t in census.traces(p)]
    assert sum(N % 2 == 0 for N in Ns) == 2 and all(N % 4 == 0 for N in Ns if N % 2 == 0) and sum(N % 3 == 0 for N in Ns) == 3
assert D[21][3] == 0 and D[21][6] == 0     # no cofactor 2 or 6 ever (even orders are divisible by 4)
assert 0.97 < tot / pred < 1.03
print(json.dumps({"ok": True, "primes_checked": sum(v[0] for v in D.values()), "prime_order_twists": tot, "heuristic": round(pred), "ratio": round(tot / pred, 3), "local_factor": round(C, 4)}))
assert time.time() - t0 < 110
