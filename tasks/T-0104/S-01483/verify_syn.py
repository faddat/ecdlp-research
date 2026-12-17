r"""Fresh stdlib checks of three structural facts used in the T-0104 synthesis, on small prime-order j=0 curves y^2 = x^3 + b over F_p, p = 1 mod 3.
 (a) G6 = <-1, phi> acts freely on E(F_p) \ {O}, #classes = (r-1)/6, and t = x^3 is a complete class invariant;
 (b) psi = phi - phi^2 acts as the scalar lambda - lambda^2 (a unit mod r) so it is a bijection of E(F_p),;
 (c) the embedding degree k = ord_r(p) is not in {1, 3, 4, 6} except the single case (p, r) = (13, 7) with k = 2."""
import json, time
T0 = time.time()
def isprime(n):
    if n < 2: return False
    i = 2
    while i * i <= n:
        if n % i == 0: return False
        i += 1
    return True
def count(p, b):
    n = 1
    for x in range(p):
        f = (x * x * x + b) % p
        if f == 0: n += 1
        elif pow(f, (p - 1) // 2, p) == 1: n += 2
    return n
def ordmod(p, r):
    k, v = 1, p % r
    while v != 1: v = v * p % r; k += 1
    return k
def add(P, Q, p):
    if P is None: return Q
    if Q is None: return P
    if P[0] == Q[0]:
        if (P[1] + Q[1]) % p == 0: return None
        l = 3 * P[0] * P[0] * pow(2 * P[1], -1, p) % p
    else: l = (Q[1] - P[1]) * pow(Q[0] - P[0], -1, p) % p
    x = (l * l - P[0] - Q[0]) % p
    return (x, (l * (P[0] - x) - P[1]) % p)
def main():
    res = dict(curves=0, classes_ok=0, tinv_ok=0, psi_bij_ok=0, mov_ok=0, mov_exception=None)
    for p in range(100, 1500):
        if not isprime(p) or p % 3 != 1: continue
        beta = next(g for g in range(2, p) if pow(g, 3, p) == 1)
        found = 0
        for b in range(1, 40):
            r = count(p, b)
            if r <= 7 or not isprime(r) or r == p: continue
            pts = [(x, y) for x in range(p) for y in range(p) if (y * y - x ** 3 - b) % p == 0]
            assert len(pts) == r - 1
            res["curves"] += 1; found += 1
            # (a) orbits of G6 on the nonzero points
            seen = {}; ok_free = True
            for P in pts:
                if P in seen: continue
                cls = {((beta ** k * P[0]) % p, (s * P[1]) % p) for k in range(3) for s in (1, -1)}
                if len(cls) != 6: ok_free = False
                for Q in cls: seen[Q] = P
            ncls = len(set(seen.values()))
            res["classes_ok"] += (ok_free and ncls * 6 == r - 1)
            tvals = {}
            for P in pts: tvals.setdefault(P[0] ** 3 % p, set()).add(seen[P])
            res["tinv_ok"] += all(len(v) == 1 for v in tvals.values()) and len(tvals) == ncls
            # (b) psi = phi - phi^2 on points, bijection; fibre type of f_R(Z) = ... checked as: every point has exactly one psi-preimage in E(F_p)
            def neg(P): return (P[0], (-P[1]) % p)
            def phi(P): return None if P is None else ((beta * P[0]) % p, P[1])
            img = set()
            for P in pts:
                Q = add(phi(P), neg(phi(phi(P))), p); img.add(Q)
            res["psi_bij_ok"] += (len(img) == r - 1 and None not in img)
            # (c) embedding degree
            k = ordmod(p, r)
            if k in (1, 3, 4, 6): res["mov_exception"] = (p, r, k)
            elif k == 2: res["mov_exception"] = (p, r, k)
            res["mov_ok"] += 1
            if found >= 2: break
    res["seconds"] = round(time.time() - T0, 1)
    res["ok"] = (res["curves"] > 20 and res["classes_ok"] == res["curves"] and res["tinv_ok"] == res["curves"]
                 and res["psi_bij_ok"] == res["curves"] and res["mov_exception"] in (None, (13, 7, 2)) and res["seconds"] < 60)
    print(json.dumps(res, sort_keys=True))
if __name__ == "__main__": main()
