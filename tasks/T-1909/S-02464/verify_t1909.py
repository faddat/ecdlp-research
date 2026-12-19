#!/usr/bin/env python3
"""T-1909: Hasse-feasible region for (p, r) — stdlib-only verification.

Claims verified numerically here (proofs in the report):
  C1 (sharp lower bound on p): for prime p > 3 and ANY E/F_p, #E = p+1-t with
      |t| <= 2 sqrt p, so r | #E forces r <= p+1+floor(2 sqrt p), i.e.
      p >= (sqrt(r)-1)^2. Attained exactly: for every prime p > 3 there is
      E/F_p with #E = p (t = 1, Waterhouse/Silverman V Thm 4.1), so p/r = 1
      is achieved (r = p, any nonzero point has order p).
  C2 (no upper bound on p/r): for every prime p with 4 sqrt p >= 7 (p >= 4)
      some t in the Hasse range satisfies t = p+1 (mod 7); Waterhouse gives
      E/F_p with #E = p+1-t, so 7 | #E and a rational point of order 7
      exists: r = 7 fixed while p -> infinity over primes. p/r unbounded.

The script counts points by brute force for small primes, exhibits the curves
and the torsion points, verifies p*T == O / 7*T == O and orders, and prints
one JSON object on the last line.
"""
import json, math, random

def is_prime(n):
    if n < 2: return False
    for sp in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % sp == 0: return n == sp
    d, s = n - 1, 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        x = pow(a, d, n)
        if x in (1, n - 1): continue
        ok = False
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1: ok = True; break
        if not ok: return False
    return True

def leg(a, p):
    a %= p
    if a == 0: return 0
    l = pow(a, (p - 1) // 2, p)
    return 0 if l == 0 else (1 if l == 1 else -1)

def sqrt_mod(a, p):
    a %= p
    if a == 0: return 0
    if p % 4 == 3:
        r = pow(a, (p + 1) // 4, p)
        return r if r * r % p == a else None
    if leg(a, p) != 1: return None
    q, s = p - 1, 0
    while q % 2 == 0: q //= 2; s += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1: z += 1
    m, c, t, r = s, pow(z, q, p), pow(a, q, p), pow(a, (q + 1) // 2, p)
    while t != 1:
        i, t2 = 0, t
        while t2 != 1: t2 = t2 * t2 % p; i += 1
        b = pow(c, 1 << (m - i - 1), p)
        m, c, t, r = i, b * b % p, t * b * b % p, r * b % p
    return r

def curve_count(p, A, B):
    """#E(F_p) for y^2 = x^3 + A x + B by brute force (small p only)."""
    n = 1  # point at infinity
    s = 0
    for x in range(p):
        y2 = (x * x % p * x + A * x + B) % p
        s += 1 + leg(y2, p)   # 2 points if QR, 1 if y=0, 0 if non-residue
    return n + s

def on_curve(P, p, A, B):
    if P is None: return True
    x, y = P
    return (y * y - (x * x % p * x + A * x + B)) % p == 0

def ec_add(P, Q, p, A):
    if P is None: return Q
    if Q is None: return P
    x1, y1 = P; x2, y2 = Q
    if x1 == x2 and (y1 + y2) % p == 0: return None
    if P == Q:
        if y1 == 0: return None
        lam = (3 * x1 * x1 + A) % p * pow(2 * y1, p - 2, p) % p
    else:
        lam = (y2 - y1) * pow((x2 - x1) % p, p - 2, p) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)

def ec_mul(k, P, p, A):
    R = None; Q = P
    while k:
        if k & 1: R = ec_add(R, Q, p, A)
        Q = ec_add(Q, Q, p, A)
        k >>= 1
    return R

def point_order(P, p, A):
    if P is None: return 0
    Q = P; o = 1
    while Q is not None:
        Q = ec_add(Q, P, p, A); o += 1
        if o > 10 * p: return -1
    return o

def rand_point(p, A, B, rng):
    for _ in range(200):
        x = rng.randrange(p)
        y2 = (x * x % p * x + A * x + B) % p
        y = sqrt_mod(y2, p)
        if y is not None:
            return (x, y)
    return None

def main():
    rng = random.Random(1909)
    out = {"task": "T-1909"}

    # --- C1: t = 1 curves, #E = p, p/r = 1 attained ---
    c1 = []
    primes = [p for p in range(11, 3001) if is_prime(p)]
    sample = primes[::7][:12]
    import sys as _sys
    for p in sample:
        found = None
        for _ in range(2000):
            A = rng.randrange(p); B = rng.randrange(p)
            if (4 * A * A * A + 27 * B * B) % p == 0: continue
            n = curve_count(p, A, B)
            if n == p:
                T = rand_point(p, A, B, rng)
                if T is None: continue
                o = point_order(T, p, A)
                if o == p and ec_mul(p, T, p, A) is None:
                    found = {"p": p, "A": A, "B": B, "count": n,
                             "torsion_point": list(T), "order_of_T": o,
                             "p_times_T_is_O": True, "ratio_p_over_r": 1.0}
                    break
        _sys.stderr.write("p=%d found=%s\n" % (p, found is not None)); _sys.stderr.flush()
        c1.append(found if found else {"p": p, "failed": True})
    ok1 = all(x.get("p_times_T_is_O") for x in c1)
    out["C1_t1_curves_ratio_1"] = {"samples": len(c1), "all_ok": ok1, "records": c1}

    # --- C2: r = 7 family, p/r unbounded ---
    c2 = []
    for p in [pp for pp in primes if pp > 60][:12]:
        L = p + 1 - int(2 * math.sqrt(p))   # Hasse lower end
        H = p + 1 + int(2 * math.sqrt(p))   # Hasse upper end
        # t in [L - (p+1), H - (p+1)] with t = p+1 - n, want n = 0 mod 7:
        # choose t ≡ p+1 (mod 7) within Hasse range
        t0 = None
        for t in range(-(2 * int(math.sqrt(p)) + 7), 2 * int(math.sqrt(p)) + 8):
            if L <= p + 1 - t <= H and t % 7 == (p + 1) % 7:
                t0 = t; break
        if t0 is None:
            c2.append({"p": p, "no_t": True}); continue
        n_target = p + 1 - t0
        assert n_target % 7 == 0
        found = None
        for _ in range(800):
            A = rng.randrange(p); B = rng.randrange(p)
            if (4 * A * A * A + 27 * B * B) % p == 0: continue
            n = curve_count(p, A, B)
            if n == n_target:
                # find a point of order 7: cofactor division
                cof = n // 7
                for _ in range(50):
                    T = rand_point(p, A, B, rng)
                    if T is None: continue
                    T7 = ec_mul(cof, T, p, A)
                    if T7 is None: continue
                    o = point_order(T7, p, A)
                    if o == 7 and ec_mul(7, T7, p, A) is None:
                        found = {"p": p, "t": t0, "count": n, "A": A, "B": B,
                                 "torsion_point": list(T7), "order": 7,
                                 "p_over_r": p / 7.0}
                        break
                if found: break
        c2.append(found if found else {"p": p, "failed": True})
    ok2 = sum(1 for x in c2 if x.get("order") == 7)
    ps2 = [x["p"] for x in c2 if x.get("order") == 7]
    out["C2_r7_unbounded"] = {"samples_with_7torsion": ok2, "records": c2,
                              "primes": ps2,
                              "p_over_r_max": max((x["p_over_r"] for x in c2 if "p_over_r" in x), default=None)}

    # --- sharp integer lower bound check: minimal p with p+1+floor(2 sqrt p) >= r ---
    sharp = []
    for r in (101, 1009, 5003, 10007, 50021):
        pmin = None
        p = 2
        while True:
            if is_prime(p) and p + 1 + int(2 * math.sqrt(p)) >= r:
                pmin = p; break
            p += 1
        bound = (math.sqrt(r) - 1) ** 2
        sharp.append({"r": r, "minimal_feasible_prime_p": pmin,
                      "real_bound_(sqrt_r-1)^2": round(bound, 3),
                      "p_ge_bound": pmin >= bound - 1e-6})
    out["sharp_integer_lower_bound"] = sharp
    print(json.dumps(out))

if __name__ == "__main__":
    main()
