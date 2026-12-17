import json, math, random, sys, time
def isprime(n):
    if n < 2: return False
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % q == 0: return n == q
    d, s = n-1, 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x = pow(a, d, n)
        if x in (1, n-1): continue
        for _ in range(s-1):
            x = x*x % n
            if x == n-1: break
        else: return False
    return True
def sparse_prime(k):
    c = 1
    while True:
        p = (1 << k) - c
        if isprime(p) and p % 3 == 1: return p, c
        c += 1
def random_prime(k, rng):
    while True:
        p = rng.randrange(1 << (k-1), 1 << k) | 1
        if isprime(p) and p % 3 == 1: return p
def spf_sieve(N):
    spf = list(range(N+1))
    for i in range(2, int(N**0.5)+1):
        if spf[i] == i:
            for j in range(i*i, N+1, i):
                if spf[j] == j: spf[j] = i
    return spf
def largest_pf(x, spf):
    m = 1
    while x > 1:
        q = spf[x]; m = max(m, q)
        while x % q == 0: x //= q
    return m
def census(p, spf, bounds):
    """exact counts by Hamming weight of x in [1,p-1]: n_w, and #B-smooth for each B in bounds"""
    k = p.bit_length()
    n = [0]*(k+1); s = {B: [0]*(k+1) for B in bounds}
    for x in range(1, p):
        w = bin(x).count('1'); n[w] += 1
        lp = largest_pf(x, spf)
        for B in bounds:
            if lp <= B: s[B][w] += 1
    return n, s
def powcost_naive(k): return k            # squarings for x^(2^k)
def powcost_sparse(c):                     # x^(2^k) = x^(c+1) when x^p = x: squarings + multiplications
    e = c + 1
    return (e.bit_length()-1) + (bin(e).count('1')-1)
def reduce_cost_sparse(p, k, c, rng, trials=200):
    """shift-add count to reduce a random 2k-bit product modulo p = 2^k - c by folding: value = hi*c + lo"""
    adds = 0; folds = 0
    pc = bin(c).count('1')
    for _ in range(trials):
        v = rng.randrange(1 << (2*k))
        while v >= (1 << k):
            hi, lo = v >> k, v & ((1 << k) - 1)
            v = hi * c + lo; adds += pc; folds += 1      # hi*c costs popcount(c) shifted adds, +1 for lo ignored (same in all)
        while v >= p: v -= p; adds += 1
    return adds / trials, folds / trials
def rank_mod(rows, q, ncols):
    basis = {}
    r = 0
    for row in rows:
        v = [x % q for x in row]
        for col in range(ncols):
            if v[col] == 0: continue
            if col in basis:
                b = basis[col]; f = v[col]
                v = [(x - f*y) % q for x, y in zip(v, b)]
            else:
                inv = pow(v[col], -1, q); v = [x*inv % q for x in v]; basis[col] = v; r += 1; break
    return r
def small_primes(B): return [q for q in range(2, B+1) if all(q % d for d in range(2, int(q**0.5)+1))]
def relation_rank_curve(p, B, J, spf_small, g):
    """walk x = g^j mod p, j=0..J-1; smooth x give exponent vectors; return samples needed for full rank"""
    fb = small_primes(B); idx = {q: i for i, q in enumerate(fb)}; n = len(fb)
    basis = {}; r = 0; nsm = 0; first_full = None; x = 1; qmod = 1000003
    out = []
    for j in range(J):
        x = x * g % p
        y = x
        vec = [0]*n; ok = True
        for q in fb:
            while y % q == 0: y //= q; vec[idx[q]] += 1
        if y != 1: continue
        nsm += 1
        v = [t % qmod for t in vec]
        for col in range(n):
            if v[col] == 0: continue
            if col in basis:
                b = basis[col]; f = v[col]; v = [(a - f*c) % qmod for a, c in zip(v, b)]
            else:
                inv = pow(v[col], -1, qmod); v = [a*inv % qmod for a in v]; basis[col] = v; r += 1; break
        if r == n and first_full is None: first_full = j + 1
    return dict(fb=n, smooth=nsm, rank=r, first_full=first_full, J=J)
def primitive_root_small(p):
    fs = set(); m = p - 1; q = 2
    while q * q <= m:
        while m % q == 0: fs.add(q); m //= q
        q += 1
    if m > 1: fs.add(m)
    for g in range(2, p):
        if all(pow(g, (p-1)//q, p) != 1 for q in fs): return g

import json, math, random, time, statistics as S
def sqrt_neg3(p):
    # Tonelli-Shanks free: p = 1 mod 3; find cube root of unity beta via generator power
    for a in range(2, p):
        b = pow(a, (p-1)//3, p)
        if b != 1: return b
def main():
    t0 = time.time(); rng = random.Random(1315); out = {"census": [], "cost": [], "rank": []}
    ok = True
    spf = spf_sieve(1 << 20)
    for k in (16, 18, 20):
        sp, sc = sparse_prime(k)
        primes = [("sparse", sp)] + [("random", random_prime(k, rng)) for _ in range(3)]
        for kind, p in primes:
            c = (1 << k) - p
            B1, B2 = 1 << 5, 1 << 7
            n, s = census(p, spf, [B1, B2])
            ok &= sum(n) == p - 1
            tot = p - 1
            row = {"k": k, "kind": kind, "p": p, "c": c, "hw_c": bin(c).count('1'), "hw_p": bin(p).count('1'),
                   "smooth_B32": sum(s[B1]), "smooth_B128": sum(s[B2]), "n_by_weight": n, "s128_by_weight": s[B2]}
            row["frac_B32"] = sum(s[B1]) / tot; row["frac_B128"] = sum(s[B2]) / tot
            lo = sum(n[1:4]); slo = sum(s[B2][1:4])
            row["w_le3_count"] = lo; row["w_le3_smooth_B128"] = slo; row["w_le3_frac"] = slo / lo
            row["w_le3_share_of_all_smooth"] = slo / sum(s[B2])
            out["census"].append(row)
            # cost: Frobenius / power and reduction, plus G6 invariant, beta weight
            beta = sqrt_neg3(p)
            xs = [rng.randrange(1, p) for _ in range(20)]
            ok &= all(pow(x, 1 << k, p) == pow(x, c + 1, p) and pow(x, p, p) == x for x in xs)
            red, folds = (reduce_cost_sparse(p, k, c, rng) if c < (1 << (k // 2)) else (None, None))
            out["cost"].append({"k": k, "kind": kind, "p": p, "c": c, "mult_x2k_naive": powcost_naive(k), "mult_x2k_via_c": powcost_sparse(c),
                                "reduction_adds_fold": red, "folds": folds, "barrett_adds": 2 * k, "beta": beta, "hw_beta": bin(beta).count('1'), "g6_t_mults": 2})
            # relation rank: base 2 walk and generator walk
            for B in (64, 128):
                g = primitive_root_small(p)
                r2 = relation_rank_curve(p, B, 4000, None, 2)
                rg = relation_rank_curve(p, B, 4000, None, g)
                out["rank"].append({"k": k, "kind": kind, "p": p, "B": B, "base2": r2, "gen": rg})
    out["ok"] = bool(ok); out["seconds"] = round(time.time() - t0, 1)
    sp_rows = [r for r in out["census"] if r["kind"] == "sparse"]; rd_rows = [r for r in out["census"] if r["kind"] == "random"]
    summ = {}
    for k in (16, 18, 20):
        a = [r for r in sp_rows if r["k"] == k][0]; b = [r for r in rd_rows if r["k"] == k]
        summ[k] = {"sparse_frac_B128": round(a["frac_B128"], 5), "random_frac_B128": [round(r["frac_B128"], 5) for r in b],
                   "sparse_w_le3_frac": round(a["w_le3_frac"], 4), "random_w_le3_frac": [round(r["w_le3_frac"], 4) for r in b],
                   "sparse_w_le3_share": round(a["w_le3_share_of_all_smooth"], 5)}
    out["summary"] = summ
    return out
if __name__ == "__main__":
    o = main(); json.dump(o, open("hw_results.json", "w"))
    print(json.dumps({"ok": o["ok"], "seconds": o["seconds"], "summary": o["summary"]}))
