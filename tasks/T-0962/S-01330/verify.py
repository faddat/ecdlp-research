import os, sys, json, math, time
try: _d = os.path.dirname(os.path.abspath(__file__))
except NameError: _d = os.getcwd()
if _d not in sys.path: sys.path.insert(0, _d)
import numpy as np
import shor_sim as S
t0 = time.time()
R = S.main(); big = {B['r']: B for B in R['big']}; eq = {E['r']: E for E in R['eq']}
assert sorted(big) == [5, 7, 11, 13, 17, 19, 23, 29, 31]
# 1. exactness: normalisation of every P_n and agreement with the literal state-vector (2D FFT per measured value c) for r <= 13
for r, B in big.items():
    assert B['max_norm_err'] < 1e-11, (r, B['max_norm_err']); assert r * r < B['q'] <= 4 * r * r and B['q'] & (B['q'] - 1) == 0
    if r <= 13: assert B['max_statevec_err'] < 1e-13, (r, B['max_statevec_err'])
# 2. q = r exact case: success = (r-1)/r for every n, the only failing outcome is (0,0)
for r, E in eq.items():
    for w in E['rows']:
        assert abs(w['total'] - 1) < 1e-12 and abs(w['success'] - (r - 1) / r) < 1e-12 and w['support'] == r
        assert [(j, k) for j, k, p in w['failing_outcomes']] == [(0, 0)], w['failing_outcomes']
# 3. register q=2^m: bounds
summary = []
for r, B in big.items():
    sr = [w['success_round'] for w in B['rows']]; sm = [w['success_ml'] for w in B['rows']]
    for w in B['rows']:
        assert abs(w['success_round'] + w['mass_undefined'] + w['mass_wrong'] - 1) < 1e-11
        assert w['n_outcomes_correct'] + w['n_outcomes_wrong'] + w['n_outcomes_undefined'] == B['q'] ** 2
    assert min(sr) > 0.7 and 1 - min(sr) <= 1.5 / r and sum(sm) / r >= sum(sr) / r - 1e-9 and min(sr) < (r - 1) / r
    summary.append((r, B['q'], round(min(sr), 6), round(sum(sr) / r, 6), round(min(sm), 6), round(r * (1 - min(sr)), 3)))
# 4. group-law cross-check and decoding on real prime-order curves y^2 = x^3 + a x + b over F_p for r in {5,7,11,13}
def count_and_gen(p, a, b):
    pts = [(x, y) for x in range(p) for y in range(p) if (y * y - x ** 3 - a * x - b) % p == 0]; return pts
def add(P, Q, a, p):
    if P is None: return Q
    if Q is None: return P
    if P[0] == Q[0]:
        if (P[1] + Q[1]) % p == 0: return None
        l = (3 * P[0] ** 2 + a) * pow(2 * P[1], -1, p) % p
    else: l = (Q[1] - P[1]) * pow(Q[0] - P[0], -1, p) % p
    x = (l * l - P[0] - Q[0]) % p; return (x, (l * (P[0] - x) - P[1]) % p)
curves = {}
for r in (5, 7, 11, 13):
    done = False
    for p in (q_ for q_ in range(5, 60) if all(q_ % d for d in range(2, q_))):
        for a in range(p):
            for b in range(1, p):
                if (4 * a ** 3 + 27 * b * b) % p == 0: continue
                pts = count_and_gen(p, a, b)
                if len(pts) + 1 == r:
                    P = pts[0]; mult = [None]
                    for i in range(1, r): mult.append(add(mult[-1], P, a, p))
                    assert add(mult[-1], P, a, p) is None and all(mult[i] is not None for i in range(1, r))
                    for i in range(r):
                        for j in range(r): assert add(mult[i], mult[j], a, p) == mult[(i + j) % r]  # group law = Z/r
                    curves[r] = (p, a, b, P, mult); done = True; break
            if done: break
        if done: break
    assert done, r
    p, a, b, P, mult = curves[r]; B = big[r]; q = B['q']; F = S.fej_table(q, r); nh, _ = S.decoder_table(q, r)
    for n in range(r):  # most likely correctly decoded outcome for this secret; recovered n checked as [n_hat]P == Q on the curve
        Pn = S.dist_n(F, q, r, n); i = int(np.argmax(np.where(nh == n, Pn, -1.0))); j, k = divmod(i, q); nhat = int(nh[j, k])
        assert nhat == n and mult[nhat] == mult[n]
# 5. Monte Carlo sampling of outcomes from the exact distribution; recovered n compared to the secret
rng = np.random.default_rng(11); z_worst = 0.0; tot = 0
for r, B in big.items():
    q = B['q']; F = S.fej_table(q, r); nh, _ = S.decoder_table(q, r); hits = 0; N = 0; ex = 0.0
    for n in range(r):
        Pn = S.dist_n(F, q, r, n).ravel(); Pn = Pn / Pn.sum(); s = rng.choice(q * q, size=400, p=Pn)
        hits += int((nh.ravel()[s] == n).sum()); N += 400; ex += B['rows'][n]['success_round'] * 400
    z = (hits - ex) / math.sqrt(max(1e-9, sum(B['rows'][n]['success_round'] * (1 - B['rows'][n]['success_round']) * 400 for n in range(r))))
    z_worst = max(z_worst, abs(z)); tot += N
assert z_worst < 4.5, z_worst
print(json.dumps({"ok": True, "primes": len(big), "table": summary, "mc_samples": tot, "mc_worst_z": round(z_worst, 2), "seconds": round(time.time() - t0, 1)}))
assert time.time() - t0 < 100
