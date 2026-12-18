#!/usr/bin/env python3
"""Reproduce script for T-0104 / R41.3 (T-1649).

1) certifies a prime-order j=0 curve y^2=x^3+b over p=2^24-c
   (r prime, cofactor 1 verified via [r]P2 = O, phi-consistent lambda),
2) solves one ECDLP instance end-to-end with the G6 DP class walk and
   checks [n_found]P == Q,
3) measures lag-2 fruitless-cycle rates of the random-signed G2 walk and the
   random-unit G6 walk at J=32, and their ratio,
4) prints a single JSON line (the expected final line).
"""
import json, random, sys, hashlib
sys.path.insert(0, "/Users/faddat/.zcode/workspace/1d78ada0-439f-4fcc-944f-f7b8c7fb305b")
import g6_clean as g

rng = random.Random(20261219)
k = 24
p, b, r = g.find_curve(k, rng)
assert p % 3 == 1 and g.is_prime(p) and g.is_prime(r)
beta, lam = g.setup(p, b, r, rng)
assert (lam * lam + lam + 1) % r == 0

# --- end-to-end G6 class-walk solve with DP ---
def h_index(Pt, J, salt=0):
    h = hashlib.sha256(("%d,%d,%d" % (Pt[0], Pt[1], salt)).encode()).digest()
    return int.from_bytes(h[:8], "big") % J

P = g.rand_point(p, b, rng)
n = rng.randrange(1, r)
Q = g.pmul(n, P, p, b)
J = 32
gs = [rng.randrange(1, r) for _ in range(J)]
jumps = [g.pmul(gi, P, p, b) for gi in gs]
beta2 = beta * beta % p
lam_pow = [1, lam, lam * lam % r]

def canon(T):
    best = None
    for x, kpow in ((T[0], 0), (beta * T[0] % p, 1), (beta2 * T[0] % p, 2)):
        for sgn in (1, -1):
            kk = (x, sgn * T[1] % p)
            if best is None or kk < best[0]: best = (kk, kpow, sgn)
    return best

def solve():
    table = {}
    dpmod = 1 << 8
    def trail(alpha0, beta0):
        R = g.padd(g.pmul(alpha0, P, p, b), g.pmul(beta0, Q, p, b), p, b)
        a, bb = alpha0 % r, beta0 % r
        window = []; salts = {}
        for _ in range(4 * g.isqrt(r) + 1000):
            if R is None: return None
            if R[0] % dpmod == 0:
                if R in table:
                    a2, b2 = table[R]
                    d = (bb - b2) % r
                    if d: return (a2 - a) * g.inv(d, r) % r
                else:
                    table[R] = (a, bb)
            if window and R in dict(window):
                sal = salts.get(R, 0) + 1
                salts[R] = sal
            else:
                sal = 0
            i = h_index(R, J, salt=sal)
            T = g.padd(R, jumps[i], p, b)
            (cx, cy), kpow, sgn = canon(T)
            u = sgn * lam_pow[kpow] % r
            a = u * (a + gs[i]) % r
            bb = u * bb % r
            R = (cx, cy)
            window.append((R, None))
            if len(window) > 8: window.pop(0)
        return None
    return trail(1, 0) or trail(0, 1)

nf = solve()
solve_ok = nf is not None and g.pmul(nf, P, p, b) == Q

# --- cycle-rate measurement at J=32 (random-signed/unit variants) ---
st2, _ = g.walk('g2r', p, b, r, lam, beta, J, 120000, random.Random(11), Pg=P, Qg=Q)
st6, _ = g.walk('g6r', p, b, r, lam, beta, J, 120000, random.Random(11), Pg=P, Qg=Q)
rate2 = st2['lags'].get(2, 0) / st2['adds']
rate6 = st6['lags'].get(2, 0) / st6['adds']
out = {
    "task": "T-0104/R41.3", "k": k, "p": p, "b": b, "r": r,
    "lam": lam, "beta": beta,
    "dlp_found": nf, "dlp_check": bool(solve_ok),
    "rate_g2r": round(rate2, 9), "rate_g6r": round(rate6, 9),
    "ratio_g2r_g6r": round(rate2 / rate6, 4) if rate6 else None,
    "predicted_ratio": 3.0,
    "pred_rate_g2r": round(1 / (2 * J), 9),
    "pred_rate_g6r": round(1 / (6 * J), 9),
}
print(json.dumps(out))
