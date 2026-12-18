#!/usr/bin/env python3
"""T-1693 empirical component (stdlib, deterministic): on every certified j=0 lab instance
set available, verify (1) curve non-singular, (2) beta^3=1, beta!=1, beta in F_p,
(3) lam^2+lam+1 = 0 mod r and lam != 1 mod r (hence ord(lam)=3 exactly),
(4) the six automorphism maps (+-beta^k x, +-y) all map the curve to itself (Aut_Fp >= mu6
in its action), (5) [lam]P = (beta*x, y) i.e. the endomorphism action on the r-torsion is
scalar multiplication by lam, (6) lam^k P cycles through exactly 3 points for k=0,1,2 and
returns at k=3 (order-3 orbit), (7) no further root of unity mod r: the count of solutions
of x^3=1 mod r is gcd(3, r-1) = 3 (r prime), reported per instance."""
import json, sys, os

def isprime(n):
    if n < 2: return False
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % q == 0: return n == q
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

def ecadd(P,Q,a,b,p):
    if P is None: return Q
    if Q is None: return P
    if P[0]==Q[0]:
        if (P[1]+Q[1])%p==0: return None
        l=(3*P[0]*P[0]+a)*pow(2*P[1],-1,p)%p
    else:
        l=(Q[1]-P[1])*pow(Q[0]-P[0],-1,p)%p
    x=(l*l-P[0]-Q[0])%p
    return (x,(l*(P[0]-x)-P[1])%p)

def ecmul(k,P,a,b,p):
    R=None
    while k:
        if k&1:R=ecadd(R,P,a,b,p)
        P=ecadd(P,P,a,b,p);k>>=1
    return R

def check(c, b_override=None):
    p, b, r, P = c["p"], (b_override if b_override is not None else c.get("b")), c["r"], tuple(c["P"])
    res = {"p_bits": p.bit_length(), "r_bits": r.bit_length()}
    assert isprime(p) and isprime(r), "primality"
    assert (4*c.get("a",0)**3 + 27*b*b) % p != 0, "singular"
    assert (P[1]**2 - (P[0]**3 + b)) % p == 0, "P on curve"
    beta, lam = c["beta"], c["lam"]
    assert beta != 1 and pow(beta,3,p) == 1, "beta order 3"
    assert beta in range(p)
    assert (lam*lam + lam + 1) % r == 0 and lam % r != 1, "lam order 3"
    # count cube roots of unity mod r = gcd(3, r-1) = 3 for prime r != 3
    import math
    res["cube_roots"] = math.gcd(3, r-1)
    assert res["cube_roots"] == 3
    # endomorphism action: [lam]P = (beta x, y)
    a0 = c.get("a", 0)
    assert ecmul(lam, P, a0, b, p) == (beta*P[0] % p, P[1]), "phi acts as lam"
    # orbit of P under lam has exactly 3 distinct points, P restored at k=3
    orbit = [P]
    for _ in range(2): orbit.append(ecmul(lam, orbit[-1], a0, b, p))
    assert len({q[0] for q in orbit}) == 3, "orbit size 3"
    assert ecmul(lam, orbit[-1], a0, b, p) == P, "period exactly 3"
    # the six automorphism maps preserve the curve equation
    for k in range(3):
        x = pow(beta, k, p)*P[0] % p
        for s in (1, -1):
            y = s*P[1] % p
            assert (y*y - (x*x % p * x + b)) % p == 0, "automorphism preserves curve"
    # units mod r that are roots of unity of order dividing 6: exactly {1,lam,lam^2} x sign is in F_p not Z/r;
    # verify lam^3 = 1 and lam^2 != lam != 1
    l2 = lam*lam % r
    assert l2 != lam and l2 != 1 and pow(lam,3,r) == 1
    res["ord_lam"] = 3
    res["ok"] = True
    return res

def main():
    out = {"sets": []}
    total = 0
    # set 1: T-1566 curves (30 j=0, 40/44/48 bits)
    p1 = "curves1566.json"
    if os.path.exists(p1):
        d = json.load(open(p1))
        n = 0
        for bits, cs in d.items():
            for c in cs:
                check(c); n += 1
        out["sets"].append({"name": "curves1566 (T-1565/1566 certified j=0, 40/44/48 bits)", "n": n, "ok": True}); total += n
    # set 2: T-1637 curves (20 j=0, 44 bits)
    p2 = "../t1637/instances.json"
    if os.path.exists(p2):
        d = json.load(open(p2))
        seen = {}
        for rec in d:
            key = (rec["p"], rec["b"], rec["r"])
            if key in seen: continue
            seen[key] = True
            check(dict(p=rec["p"], b=rec["b"], r=rec["r"], P=rec["P"], beta=rec["beta"], lam=rec["lam"]))
        n = len(seen)
        out["sets"].append({"name": "T-1637 instances (j=0, 44 bits)", "n": n, "ok": True}); total += n
    # set 3: small_curves.json (j=0 small)
    p3 = "../work/small_curves.json" if os.path.exists("../work/small_curves.json") else "small_curves.json"
    if os.path.exists(p3):
        d = json.load(open(p3))
        n = 0
        for c in d:
            check(c); n += 1
        out["sets"].append({"name": "small j=0 curves (20-30 bits)", "n": n, "ok": True}); total += n
    # set 4: sibling T-1623 certified curve data (raw numeric data, re-verified here from scratch)
    p4 = "curves_t1623.txt"
    if os.path.exists(p4):
        n = 0
        for l in open(p4):
            t = list(map(int, l.split()))
            if len(t) < 8: continue
            check(dict(p=t[1], b=t[2], r=t[3], P=(t[4], t[5]), beta=t[6], lam=t[7]))
            n += 1
        out["sets"].append({"name": "T-1623 sibling certified curve data (j=0, 40/44/48 bits, re-verified from raw numbers)", "n": n, "ok": True}); total += n
    out["total_curves"] = total
    out["ok"] = True
    print(json.dumps(out, separators=(",", ":")))

if __name__ == "__main__":
    main()
