# random (j != 0, 1728) prime-order short Weierstrass curves y^2 = x^3 + a x + b over F_p, order by BSGS on the Hasse interval
import json, math, random, sys
from tradeoff_lib import isp, sqrtmod
def add(P, Q, a, p):
    if P is None: return Q
    if Q is None: return P
    if P[0] == Q[0]:
        if (P[1] + Q[1]) % p == 0: return None
        l = (3 * P[0] * P[0] + a) * pow(2 * P[1], -1, p) % p
    else: l = (Q[1] - P[1]) * pow(Q[0] - P[0], -1, p) % p
    x = (l * l - P[0] - Q[0]) % p; return (x, (l * (P[0] - x) - P[1]) % p)
def mul(k, P, a, p):
    R = None
    while k:
        if k & 1: R = add(R, P, a, p)
        P = add(P, P, a, p); k >>= 1
    return R
def order_candidates(P, a, p):
    w = 2 * math.isqrt(p) + 2; lo = p + 1 - w; width = 2 * w + 1; m = math.isqrt(width) + 1
    baby = {}; R = None
    for j in range(m + 1):
        baby[R] = j if R not in baby else baby[R]; R = add(R, P, a, p)   # R = jP; key None = infinity
    G = mul(m, P, a, p); negG = None if G is None else (G[0], (-G[1]) % p)
    base = mul(lo, P, a, p); sols = set(); cur = base
    for i in range(m + 2):
        # cur = (lo + i m) P ; find j with cur = jP  -> multiple N = lo + i m - j ... use (lo + i*m) P = j P => N = lo + i*m - j
        if cur in baby: sols.add(lo + i * m - baby[cur])
        cur = add(cur, G, a, p)
    return sorted(s for s in sols if lo <= s <= p + 1 + w)
def curves(bits, want, seed):
    rng = random.Random(seed); out = []
    while len(out) < want:
        p = rng.randrange(1 << (bits - 1), 1 << bits) | 1
        if p % 3 == 2 and False: pass
        if not isp(p) or p < 100: continue
        a, b = rng.randrange(1, p), rng.randrange(1, p)
        if (4 * a ** 3 + 27 * b * b) % p == 0 or a == 0 or b == 0: continue
        # j = 0 iff a = 0, j = 1728 iff b = 0 (excluded above)
        for _ in range(3):
            x = rng.randrange(p); y = sqrtmod((x ** 3 + a * x + b) % p, p)
            if y is None: continue
            P = (x, y); c = [n for n in order_candidates(P, a, p) if mul(n, P, a, p) is None]
            if len(c) == 1 and isp(c[0]) and c[0] > 4 * math.isqrt(p):
                out.append(dict(bits=bits, p=p, a=a, b=b, r=c[0], P=list(P))); break
    return out
if __name__ == "__main__":
    cs = []
    for bits, seed in ((32, 1), (36, 2), (40, 3)): cs += curves(bits, 1, seed)
    json.dump(cs, open("curves.json", "w"))
    for c in cs: print(c['bits'], c['p'], c['r'], c['a'], c['b'])
