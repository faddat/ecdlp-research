# T-0104 contribution: sparse (weight-w) secret MITM on a j=0 pseudo-Mersenne curve,
# plain point storage versus order-6-folded u = x^3 storage.
# Question: the automorphism phi: x -> beta*x (order 3, with -1 giving order 6)
# folds stored class representatives. Measured: additions and peak table entries.
# All solves verified by n*P == Q.
import json, math, random
from math import comb

def find_curve(k, cmin, cmax):
    # search p = 2^k - c, p = 1 mod 3, curve y^2 = x^3 + b with #E prime
    rnd = random.Random(20261219)
    for c in range(cmin, cmax):
        p = 2**k - c
        if p % 3 != 1: continue
        if not isprime(p): continue
        for _ in range(6):
            b = rnd.randrange(2, p)
            N = group_order_hasse(p, b)
            if N and isprime(N):
                return p, b, N
    return None

def isprime(n):
    if n < 2: return False
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % q == 0: return n == q
    d = n-1; s = 0
    while d % 2 == 0: d//=2; s+=1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x = pow(a,d,n)
        if x in (1,n-1): continue
        for _ in range(s-1):
            x = x*x % n
            if x == n-1: break
        else: return False
    return True

def add(A, B, p):
    if A is None: return B
    if B is None: return A
    x1, y1 = A; x2, y2 = B
    if x1 == x2 and (y1 + y2) % p == 0: return None
    if A == B:
        lam = (3*x1*x1) * pow(2*y1, p-2, p) % p   # a = 0
    else:
        lam = (y2-y1) * pow(x2-x1, p-2, p) % p
    x3 = (lam*lam - x1 - x2) % p
    return (x3, (lam*(x1-x3) - y1) % p)

def mul(k, A, p):
    R = None; Q = A
    while k > 0:
        if k & 1: R = add(R, Q, p)
        Q = add(Q, Q, p); k >>= 1
    return R

def neg(A, p):
    return None if A is None else (A[0], (-A[1]) % p)

def point_order(P, p, cap):
    # BSGS: smallest k <= cap with kP = inf
    m = math.isqrt(cap) + 1
    tab = {}
    acc = None
    for j in range(m):
        key = 'inf' if acc is None else acc[0]
        tab.setdefault(key, j)
        acc = add(acc, P, p)
    step = neg(mul(m, P, p), p)
    cur = step
    for i in range(m + 2):
        key = 'inf' if cur is None else cur[0]
        if key in tab:
            o = (i+1)*m + tab[key]
            if o * 1 <= cap:
                return o
        cur = add(cur, step, p)
    return None

def group_order_hasse(p, b):
    lo, hi = p + 1 - 2*math.isqrt(p) - 2, p + 1 + 2*math.isqrt(p) + 2
    rnd = random.Random(b)
    for _ in range(30):
        x = rnd.randrange(p)
        v = (x*x*x + b) % p
        if v == 0 or pow(v, (p-1)//2, p) == 1:
            y = pow(v, (p+1)//4, p)
            if y*y % p != v: continue
            P = (x, y)
            o = point_order(P, p, hi)
            if o and lo <= o <= hi:
                return o
    return None

def group_order(p, b):
    rnd = random.Random(b)
    for _ in range(30):
        x = rnd.randrange(p)
        v = (x*x*x + b) % p
        if v == 0 or pow(v, (p-1)//2, p) == 1:
            y = pow(v, (p+1)//4, p) if (p % 4 == 3) else None
            if y is None or y*y % p != v: continue
            P = (x, y)
            o = point_order(P, p, p + 1 + 2*math.isqrt(p) + 2)
            if o: return o
    return None

def mitm_sparse(p, b_coeff, r, P, w, seed, fold):
    rnd = random.Random(seed)
    b = r.bit_length()
    # beta: cube root of unity
    beta = pow(3, (p-1)//3, p) if False else None
    # find beta: smallest g with g^((p-1)/3) != 1
    beta = None
    for g in range(2, 100):
        t = pow(g, (p-1)//3, p)
        if t != 1: beta = t; break
    assert beta is not None and (beta*beta % p)*(beta) % p == 1
    def cls(X):
        if fold and X is not None:
            return min(X[0], X[0]*beta % p, X[0]*beta % p * beta % p)
        return 'inf' if X is None else X[0]
    while True:
        pos = sorted(rnd.sample(range(b), w))
        n = sum(1 << i for i in pos)
        if n < r: break
    Q = mul(n, P, p)
    gens = [mul(1 << i, P, p) for i in range(b)]
    ngens = [neg(g, p) for g in gens]
    adds = 0
    h = b // 2
    found = None
    for w1 in range(w + 1):
        w2 = w - w1
        tab = {}
        def dfs_low(idx, size, acc, mask):
            nonlocal adds
            if size > w1 or size + (h - idx) < w1: return
            if idx == h:
                if size == w1:
                    tab.setdefault(cls(acc), []).append(mask)
                return
            dfs_low(idx+1, size, acc, mask)
            dfs_low(idx+1, size+1, add(acc, gens[idx], p), mask | (1 << idx)); adds += 1
        dfs_low(0, 0, None, 0)
        tab_keys = len(tab)
        def dfs_high(idx, size, acc, mask):
            nonlocal adds, found
            if found is not None: return
            if size > w2 or size + (b - idx) < w2: return
            if idx == b:
                if size == w2:
                    key = cls(acc)
                    if key in tab:
                        for lm in tab[key]:
                            cand = lm | mask
                            if mul(cand, P, p) == Q:
                                adds += 1
                                found = cand
                                break
                return
            dfs_high(idx+1, size, acc, mask)
            dfs_high(idx+1, size+1, add(acc, ngens[idx], p), mask | (1 << idx)); adds += 1
        dfs_high(h, 0, Q, 0)
        if found is not None: break
    return {'w': w, 'seed': seed, 'fold': fold, 'ok': found == n,
            'adds': adds, 'tab_keys': tab_keys,
            'table_w1_max': comb(h, min(w1, h))}

def main():
    k = 24
    print('searching curve...', flush=True)
    res = find_curve(k, 3, 3000)
    if not res:
        print('no curve found'); return
    p, b_coeff, r = res
    print('curve p=%d (2^24-%d), #E=%d, prime=%s' % (p, 2**k - p, r, isprime(r)), flush=True)
    # base point of full order r
    rnd = random.Random(7)
    P = None
    for _ in range(50):
        x = rnd.randrange(p); v = (x*x*x + b_coeff) % p
        if v == 0 or pow(v, (p-1)//2, p) == 1:
            y = pow(v, (p+1)//4, p)
            cand = (x, y)
            if point_order(cand, p, r) == r:
                P = cand; break
    assert P is not None
    out = []
    for w in (4, 6, 8):
        for seed in range(2):
            for fold in (False, True):
                res = mitm_sparse(p, b_coeff, r, P, w, seed, fold)
                res['table_bound'] = comb(12, min(w//2, 12))
                out.append(res)
                print(json.dumps(res), flush=True)
    print('ALL_OK', all(x['ok'] for x in out))
    with open('/Users/faddat/.zcode/workspace/ecdlp/R55/j0_results.json','w') as f:
        json.dump({'p': p, 'b': b_coeff, 'r': r, 'results': out}, f, indent=1)

if __name__ == '__main__':
    main()
