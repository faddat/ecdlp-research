"""Deterministic stdlib verifier for T-1751 (class-size bound for non-automorphism folds)."""
import json, math
D = {"j0": 3, "j1728": 2}          # degree of the generator psi: 1-w (norm 3), 1+i (norm 2)
Q = {"j0": 3, "j1728": 4}          # order of the unit eigenvalue
def is_prime(n):
    if n < 2: return False
    for p in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % p == 0: return n == p
    d = n-1; s = 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x = pow(a, d, n)
        if x in (1, n-1): continue
        for _ in range(s-1):
            x = x*x % n
            if x == n-1: break
        else: return False
    return True
def aut_set(kind, lam, r):
    if kind == "j0": return {(s*pow(lam, k, r)) % r for s in (1, -1) for k in range(3)}
    return {pow(lam, k, r) for k in range(4)}
def psi_of(kind, lam, r): return (1-lam) % r if kind == "j0" else (1+lam) % r
def class_index(kind, lam, r):
    """smallest e>=1 with psi^e in the automorphism eigenvalue set"""
    A = aut_set(kind, lam, r); h = psi_of(kind, lam, r); x = h; e = 1
    while x not in A:
        x = x*h % r; e += 1
        if e > r: raise SystemExit("no index")
    return e, len(A)
def lower_bound(r, d): return 2*math.log(math.sqrt(r)-1)/math.log(d)
def roots_of_unity(r, q):
    g = 2
    while True:
        lam = pow(g, (r-1)//q, r)
        if lam != 1 and pow(lam, q, r) == 1 and all(pow(lam, q//p, r) != 1 for p in (2,3) if q % p == 0): break
        g += 1
    return sorted({lam, pow(lam, q-1, r)})
def census(N):
    sieve = bytearray([1])*(N+1); sieve[0:2] = b"\0\0"
    for i in range(2, int(N**.5)+1):
        if sieve[i]:
            sieve[i*i::i] = bytearray(len(sieve[i*i::i]))
    rows = []
    for r in range(7, N+1):
        if not sieve[r]: continue
        for kind in ("j0", "j1728"):
            q = Q[kind]
            if (r-1) % q: continue
            for lam in roots_of_unity(r, q):
                e, na = class_index(kind, lam, r); rows.append((kind, r, lam, e, na))
    return rows
def zmul(kind, x, y):
    a, b = x; c, d = y
    return (a*c-b*d, a*d+b*c-b*d) if kind == "j0" else (a*c-b*d, a*d+b*c)
def znorm(kind, x):
    a, b = x; return a*a-a*b+b*b if kind == "j0" else a*a+b*b
def main():
    out = {"ok": True}
    # 1. census
    N = 60000; rows = census(N)
    viol = 0; mn = {}; cnt = {}
    for kind, r, lam, e, na in rows:
        if e > 1 or r > 1000:
            if e < lower_bound(r, D[kind]) - 1e-9: viol += 1
        if r > 1000: mn[kind] = min(mn.get(kind, 10**9), e)
        cnt[kind] = cnt.get(kind, 0) + 1
    out["census_limit"] = N; out["census_rows"] = len(rows); out["census_violations"] = viol
    out["census_min_index_r_gt_1000"] = mn
    big = {k: sum(1 for kd, r, l, e, na in rows if kd == k and r > 1000 and e >= 20) for k in D}
    tot = {k: sum(1 for kd, r, l, e, na in rows if kd == k and r > 1000) for k in D}
    out["census_fraction_index_ge_20"] = {k: round(big[k]/tot[k], 4) for k in D}
    # 2. extremal records
    recs = json.load(open("extremal.json"))
    best = {}; nrec = 0; v2 = 0
    for kind, e0, z, r in recs:
        assert is_prime(r) and r % Q[kind] == 1
        psi = (1, -1) if kind == "j0" else (1, 1)
        el = (1, 0)
        for _ in range(e0): el = zmul(kind, el, psi)
        el = zmul(kind, tuple(z), el); el = (el[0]-1, el[1])
        assert znorm(kind, el) % r == 0
        ok_root = False
        for lam in roots_of_unity(r, Q[kind]):
            if (el[0] + el[1]*lam) % r == 0:
                ok_root = True; e, na = class_index(kind, lam, r)
                assert e <= e0
                nrec += 1
                if e < lower_bound(r, D[kind]) - 1e-9: v2 += 1
                key = (kind, r.bit_length())
                if key not in best or e < best[key][0]: best[key] = (e, r)
        assert ok_root
    out["extremal_records"] = nrec; out["extremal_violations"] = v2
    tab = {}
    for (kind, b), (e, r) in sorted(best.items()):
        if b in (16, 24, 32, 40, 44, 48, 64):
            tab["%s_%d" % (kind, b)] = {"min_index_found": e, "r": r, "lower_bound": math.ceil(lower_bound(r, D[kind]) - 1e-9)}
    out["extremal_table"] = tab
    # 3. cost model: step cost c_add = 6 M (affine, batch inversion), psi evaluation mu M, class size A = |Haut| * e
    c = 6.0; model = {}
    for kind, mu, aut in (("j0", 5.0, 6), ("j1728", 5.0, 4)):
        for b in (16, 24, 32, 44, 64):
            r = 2**b; e = math.ceil(lower_bound(r, D[kind]))
            A = aut*e; base = c/math.sqrt(aut)
            rel = (c + (e-1)*mu)/math.sqrt(A)
            lowest = (c + (e-1)*math.log2(D[kind]))/math.sqrt(A)
            model["%s_%d" % (kind, b)] = {"e_min": e, "A": A, "cost_ratio_vs_aut_only": round(rel/base, 2),
                                          "cost_ratio_generous_mu_log2d": round(lowest/base, 2)}
    out["cost_model"] = model
    print(json.dumps(out, sort_keys=True, separators=(",", ":")))
main()
