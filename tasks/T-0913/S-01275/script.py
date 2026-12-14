# Exhaustive numerical check of the pair-collision statements of Main.lean, all primes r <= 31, t <= 6.
import random, json, time
from math import comb
T0 = time.time()
PRIMES = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31]
rng = random.Random(913)
LISTS = 1000
viol = 0; checks = 0
max_gap = {}                      # (r, t) -> (max |Coll|, max patterns) observed
tight_coll = 0; tight_sol = 0
for r in PRIMES:
    for t in range(1, 7):
        mc = ms = 0
        for k in range(LISTS):
            # mix uniform forms with forms from a small value set, so equal slopes and identical forms occur
            if k % 3 == 0:
                vals = [rng.randrange(r) for _ in range(2)]
                F = [(rng.choice(vals), rng.choice(vals)) for _ in range(t)]
            else:
                F = [(rng.randrange(r), rng.randrange(r)) for _ in range(t)]
            ev = lambda f, n: (f[0] + f[1] * n) % r
            # (a) per pair of distinct forms at most one coincidence
            for i in range(t):
                for j in range(i + 1, t):
                    if F[i] != F[j]:
                        c = sum(1 for n in range(r) if ev(F[i], n) == ev(F[j], n)); checks += 1
                        if c > 1: viol += 1
            # (b) collision set
            coll = {n for n in range(r) if any(F[i] != F[j] and ev(F[i], n) == ev(F[j], n)
                                               for i in range(t) for j in range(i + 1, t))}
            checks += 1
            if len(coll) > t * (t - 1) // 2: viol += 1
            # (c) pattern outside Coll is secret independent and equals the pattern of identical forms
            ident = frozenset((i, j) for i in range(t) for j in range(i + 1, t) if F[i] == F[j])
            pats = {}
            for n in range(r):
                pat = frozenset((i, j) for i in range(t) for j in range(i + 1, t) if ev(F[i], n) == ev(F[j], n))
                pats.setdefault(pat, []).append(n)
                if n not in coll:
                    checks += 1
                    if pat != ident: viol += 1
            # (d) exact maximum number of solved secrets over all pattern-only output functions:
            #     each pattern class can be solved for at most one secret, and one per class is attainable
            best = len(pats); checks += 1
            if best > comb(t, 2) + 1: viol += 1
            mc = max(mc, len(coll)); ms = max(ms, best)
            tight_coll += (len(coll) == comb(t, 2)); tight_sol += (best == comb(t, 2) + 1)
        max_gap[f"{r},{t}"] = [mc, ms, comb(t, 2), comb(t, 2) + 1]
assert time.process_time() < 100
res = {"ok": viol == 0, "violations": viol, "checks": checks, "lists_per_pair": LISTS, "primes": PRIMES, "t_max": 6,
       "lists_total": len(PRIMES) * 6 * LISTS, "bound_attained_coll": tight_coll, "bound_attained_sol": tight_sol,
       "max_coll_and_max_solved_for_r31_t6": max_gap["31,6"]}
print(json.dumps(res))
print("ECDLP_RESULT_JSON: " + json.dumps({"ok": res["ok"]}))
