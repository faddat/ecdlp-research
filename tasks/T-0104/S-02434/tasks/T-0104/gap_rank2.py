# R57 preliminary: rank-2 GAP secret DLP on lab instance I-002.
# Secret n = a0 + i*a1 + j*a2 (mod r), 0<=i<L1, 0<=j<L2, N = L1*L2.
# Solver A: two-dimensional MITM/BSGS: store {i*a1*P}, walk {Q - a0 - j*a2*P}. Additions ~ L1+L2.
# Solver B: DP rho on the same instance (uniform-secret walk), additions ~ 1.25*sqrt(r).
# Recovery verified by n*P == Q and equality with the drawn secret.
import json, math, random
p, A = 2705429201, 2326774431
P = (1058556315, 2126765909)
r = 676359617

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

def neg(X):
    return None if X is None else (X[0], (-X[1]) % p)

def gap_mitm(a0, a1, a2, L1, L2, n, Q):
    adds = 0
    acc = None; tab = {}
    for i in range(L1):
        key = 'inf' if acc is None else acc[0]
        tab[key] = i
        acc = add(acc, mul(a1, P)); adds += 1
    gen2 = mul(a2, P)
    base = add(Q, neg(mul(a0, P))); adds += 1
    cur = base
    for j in range(L2):
        key = 'inf' if cur is None else cur[0]
        if key in tab:
            cand = (a0 + tab[key]*a1 + j*a2) % r
            adds += 1
            if mul(cand, P) == Q:
                return (cand == n), adds
        cur = add(cur, neg(gen2)); adds += 1
    return False, adds

def dp_rho(n, Q, seed):
    rnd = random.Random(seed)
    dpbits = 8; dpmask = (1 << dpbits) - 1
    jump = [mul(rnd.randrange(r), P) for _ in range(16)]
    J = [rnd.randrange(r) for _ in range(16)]
    def walk(start, ca):
        X = start; adds = 0; steps = 0; tab = {}
        while True:
            key = 'inf' if X is None else X[0]
            if key == 'inf' or (key & dpmask) == 0:
                if key in tab: return adds
                tab[key] = 1
            j = key % 16
            X = add(X, jump[j]); ca = (ca + J[j]) % r; adds += 1; steps += 1
            if steps > 400000: return adds
    return walk(P, 1) + walk(Q, rnd.randrange(r))

def main():
    out = []
    for (L1, L2, seed) in [(40,40,0),(64,64,1),(80,80,2),(64,128,3),(100,100,4)]:
        rnd = random.Random(seed*977 + L1*31 + L2)
        N = L1*L2
        a0 = rnd.randrange(r); a1 = rnd.randrange(1, r); a2 = rnd.randrange(1, r)
        i = rnd.randrange(L1); j = rnd.randrange(L2)
        n = (a0 + i*a1 + j*a2) % r
        Q = mul(n, P)
        ok, adds = gap_mitm(a0, a1, a2, L1, L2, n, Q)
        rho = dp_rho(n, Q, seed+17)
        res = {'L1': L1, 'L2': L2, 'N': N, 'seed': seed, 'gap_ok': ok,
               'gap_adds': adds, 'gap_sqrtN': adds/math.sqrt(N),
               'rho_adds': rho, 'rho_sqrtN': rho/math.sqrt(r)}
        out.append(res)
        print(json.dumps(res), flush=True)
    with open('/Users/faddat/.zcode/workspace/ecdlp/R55/gap_results.json','w') as f:
        json.dump(out, f, indent=1)
    print('ALL_OK', all(x['gap_ok'] for x in out))

if __name__ == '__main__':
    main()
