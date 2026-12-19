# Sparse (low-Hamming-weight) secret ECDLP: MITM vs uniform-rho calibration.
# Fresh script for R55 preliminary data. Curve: lab instance I-002 (32-bit field,
# base point P of prime order r = 676359617).
# Secret: n = sum of w distinct powers 2^i (positions unknown, uniform over C(b,w) sets).
# Solver: balanced-split MITM summed over all split balances (w1, w-w1):
#   store all subsets of low positions 0..h-1 of size w1, walk high subsets of size w-w1.
# Baseline: distinguished-point Pollard rho on the same instance (secret treated as uniform).
# Cost metric: group additions. Recovery verified by n*P == Q and n equals the drawn secret.
import json, math, random
from math import comb

p, A = 2705429201, 2326774431
P = (1058556315, 2126765909)
r = 676359617
b = r.bit_length()  # 30

def add(X, Y):
    if X is None: return Y
    if Y is None: return X
    x1, y1 = X; x2, y2 = Y
    if x1 == x2 and (y1 + y2) % p == 0: return None
    if X == Y:
        lam = (3*x1*x1 + A) * pow(2*y1, p-2, p) % p
    else:
        lam = (y2-y1) * pow(x2-x1, p-2, p) % p
    x3 = (lam*lam - x1 - x2) % p
    return (x3, (lam*(x1-x3) - y1) % p)

def mul(k, X):
    R = None; Q = X
    while k > 0:
        if k & 1: R = add(R, Q)
        Q = add(Q, Q); k >>= 1
    return R

assert mul(r, P) is None, "P is not of order r"
gens = [mul(1 << i, P) for i in range(b)]
ngens = [None if g is None else (g[0], (-g[1]) % p) for g in gens]

def draw_secret(w, rnd):
    while True:
        pos = sorted(rnd.sample(range(b), w))
        n = sum(1 << i for i in pos)
        if n < r:
            return n, pos

def mitm(n, Q, w):
    adds = 0
    h = b // 2
    found = None
    for w1 in range(0, w + 1):
        w2 = w - w1
        tab = {}
        def dfs_low(idx, size, acc, mask_low):
            nonlocal adds
            if size > w1 or size + (h - idx) < w1: return
            if idx == h:
                if size == w1:
                    tab.setdefault('inf' if acc is None else acc[0], []).append((acc, mask_low))
                return
            dfs_low(idx+1, size, acc, mask_low)
            dfs_low(idx+1, size+1, add(acc, gens[idx]), mask_low | (1 << idx)); adds += 1
        dfs_low(0, 0, None, 0)
        def dfs_high(idx, size, acc, mask):
            nonlocal adds, found
            if found: return
            if size > w2 or size + (b - idx) < w2: return
            if idx > h and size == 0: pass
            if idx == b:
                if size == w2:
                    key = 'inf' if acc is None else acc[0]
                    if key in tab:
                        for (_, lm) in tab[key]:
                            cand = lm | mask
                            if mul(cand, P) == Q:
                                adds += 1
                                found = cand
                                break
                return
            dfs_high(idx+1, size, acc, mask)
            dfs_high(idx+1, size+1, add(acc, ngens[idx]), mask | (1 << idx)); adds += 1
        dfs_high(h, 0, Q, 0)
        if found: break
    return (found == n), adds

def dp_rho(n, Q, seed):
    rnd = random.Random(seed)
    dpbits = 8
    dpmask = (1 << dpbits) - 1
    def walk(start, coeffa):
        X = start; ca = coeffa; adds = 0; steps = 0
        tab = {}
        while True:
            key = 'inf' if X is None else X[0]
            if (key == 'inf') or (key & dpmask) == 0:
                if key in tab:
                    return adds, steps
                tab[key] = (ca, steps)
            j = key % 16
            X = add(X, jump[j]); ca = (ca + J[j]) % r; adds += 1; steps += 1
            if steps > 200000: return adds, steps
    jump = [mul(rnd.randrange(r), P) for _ in range(16)]
    J = [rnd.randrange(r) for _ in range(16)]
    adds1, s1 = walk(P, 1)
    adds2, s2 = walk(Q, rnd.randrange(r))
    return adds1 + adds2

def main():
    out = []
    for w in (4, 6, 8, 10, 12, 14):
        for seed in range(2):
            rnd = random.Random(seed * 101 + w)
            n, pos = draw_secret(w, rnd)
            Q = mul(n, P)
            ok, adds = mitm(n, Q, w)
            rho = dp_rho(n, Q, seed)
            res = {'w': w, 'seed': seed, 'n': str(n), 'mitm_ok': ok,
                   'mitm_adds': adds, 'rho_adds': rho,
                   'sqrt_C': math.isqrt(comb(b, w)),
                   'table_max': comb(b//2, w//2)}
            out.append(res)
            print(json.dumps(res), flush=True)
    with open('/Users/faddat/.zcode/workspace/ecdlp/R55/mitm_results.json', 'w') as f:
        json.dump(out, f, indent=1)
    print('ALL_OK', all(x['mitm_ok'] for x in out))

if __name__ == '__main__':
    main()
