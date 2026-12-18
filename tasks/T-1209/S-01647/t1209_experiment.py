#!/usr/bin/env python3
"""T-1209: C3: y^2 = x^9 + b (genus 4) j=0 cover census and cost calibration.

Pure-stdlib Python.  For 15 certified prime-order j=0 curves (10..18 bits,
p mod 9 in {1,4,7}) it verifies the C3 pullback, measures the exact cubic
splitting rate over all E(F_p) points, and exhaustively censuses the raw
small-x [0,B) degree-3 smooth pullback divisors for
B in {floor(p^1/2), floor(p^2/3), floor(p^3/4)}.  It also measures the
orbit-closed (automorphism-reduced) yields for C3 and C2, the generic
degree-4 density on C3, and a calibrated relation+sparse-LA cost ratio.
No o(sqrt(r)) claim.
"""
import json, math

# (id, bits, p_mod9, p, b, r) -- #E(F_p)=r prime, E: y^2=x^3+b
CURVES = [
    ("C10R1", 10, 1, 1009, 11, 967),
    ("C10R4", 10, 4, 1021, 10, 1069),
    ("C10R7", 10, 7, 907, 5, 967),
    ("C12R1", 12, 1, 3907, 2, 3847),
    ("C12R4", 12, 4, 3919, 3, 3967),
    ("C12R7", 12, 7, 4093, 2, 3967),
    ("C14R1", 14, 1, 16381, 11, 16633),
    ("C14R4", 14, 4, 16339, 2, 16363),
    ("C14R7", 14, 7, 16189, 10, 16231),
    ("C16R1", 16, 1, 65521, 17, 65353),
    ("C16R4", 16, 4, 65353, 5, 65521),
    ("C16R7", 16, 7, 65437, 6, 65929),
    ("C18R1", 18, 1, 262027, 2, 263047),
    ("C18R4", 18, 4, 261643, 2, 262459),
    ("C18R7", 18, 7, 261673, 10, 262519),
]

def is_prime(n):
    if n < 2: return False
    for p in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % p == 0: return n == p
    d = n-1; s = 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2,325,9375,28178,450775,9780504,1795265022):
        if a % n == 0: continue
        x = pow(a,d,n)
        if x in (1,n-1): continue
        for _ in range(s-1):
            x = x*x % n
            if x == n-1: break
        else: return False
    return True

def legendre(a, p):
    a %= p
    if a == 0: return 0
    return 1 if pow(a, (p-1)//2, p) == 1 else -1

def sqrt_mod(a, p):
    a %= p
    if a == 0: return 0
    if legendre(a, p) != 1: return None
    if p % 4 == 3: return pow(a, (p+1)//4, p)
    q = p-1; s = 0
    while q % 2 == 0: q //= 2; s += 1
    z = 2
    while legendre(z, p) != -1: z += 1
    m = s; c = pow(z, q, p); t = pow(a, q, p); r = pow(a, (q+1)//2, p)
    while t != 1:
        i = 1; tt = t*t % p
        while tt != 1: tt = tt*tt % p; i += 1
        b = pow(c, 1 << (m-i-1), p)
        r = r*b % p; t = t*b*b % p; c = b*b % p; m = i
    return r

def ec_add(P, Q, a, p):
    if P is None: return Q
    if Q is None: return P
    x1,y1 = P; x2,y2 = Q
    if x1 == x2:
        if (y1+y2) % p == 0: return None
        lam = (3*x1*x1 + a) * pow(2*y1 % p, p-2, p) % p
    else:
        lam = (y2-y1) * pow((x2-x1) % p, p-2, p) % p
    x3 = (lam*lam - x1 - x2) % p
    y3 = (lam*(x1-x3) - y1) % p
    return (x3,y3)

def ec_mul(k, P, a, p):
    R = None
    while k:
        if k & 1: R = ec_add(R, P, a, p)
        P = ec_add(P, P, a, p); k >>= 1
    return R

def poly_mod(f, g, p):
    """Remainder of polynomial f modulo monic g (coeff lists low to high)."""
    f = [x % p for x in f]
    g = [x % p for x in g]
    while len(g) > 1 and g[-1] == 0: g.pop()
    dg = len(g)-1
    while len(f)-1 >= dg:
        c = f[-1] % p
        sh = len(f)-1-dg
        if c:
            for i in range(dg+1):
                f[sh+i] = (f[sh+i] - c*g[i]) % p
        while f and f[-1] == 0: f.pop()
        if not f: return []
    return f

def poly_mul(a, b, p):
    out = [0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            out[i+j] = (out[i+j] + x*y) % p
    return out

def iroot(n, k):
    """floor(n^(1/k)) for integers."""
    lo, hi = 0, 1
    while hi**k <= n: hi *= 2
    while lo + 1 < hi:
        mid = (lo+hi)//2
        if mid**k <= n: lo = mid
        else: hi = mid
    return lo

def find_beta(p):
    e = (p-1)//3
    for z in range(2, p):
        w = pow(z, e, p)
        if w != 1: return w
    raise RuntimeError("no cube root of unity")

def analyze_curve(cid, bits, res, p, b, r):
    out = {"id": cid, "bits": bits, "p_mod9": res, "p": p, "b": b, "r": r}
    out["p_prime"] = is_prime(p); out["r_prime"] = is_prime(r)
    # Count E(F_p) by the character sum (1 + chi) per x, plus the point at infinity.
    cnt = 1
    for x in range(p):
        v = (x*x % p*x + b) % p
        cnt += 1 + legendre(v, p)
    out["point_count"] = cnt
    out["order_equals_count"] = (cnt == r)
    out["discriminant_nonzero"] = (27*b*b) % p != 0
    # A point P and exact order check.
    P = None
    for x in range(1, p):
        v = (x*x % p*x + b) % p
        if legendre(v, p) == 1:
            P = (x, sqrt_mod(v, p)); break
    assert P is not None
    xP, yP = P
    out["P"] = [xP, yP]
    out["P_on_curve"] = (yP*yP - (xP**3 + b)) % p == 0
    out["rP_is_infinity"] = ec_mul(r, P, 0, p) is None
    out["P_is_infinity"] = False
    # Exact C3 pullback divisibility: (x^3 - u_P) | (x^9 + b - y_P^2).
    uP = xP
    fpoly = [0]*10; fpoly[9] = 1; fpoly[0] = (b - yP*yP) % p
    upoly = [(-uP) % p, 0, 0, 1]
    out["pullback_remainder"] = poly_mod(fpoly, upoly, p)
    out["pullback_divisible"] = (out["pullback_remainder"] in ([], [0]))
    # Quotient identity x^6 + uP*x^3 + uP^2.
    quo = [uP*uP % p, 0, 0, uP % p, 0, 0, 1]
    out["pullback_quotient_ok"] = (poly_mul(upoly, quo, p) == fpoly)
    # C3 deck automorphism and the induced image orbit on E_b.
    beta = find_beta(p)
    out["beta"] = beta
    out["beta_order3"] = (pow(beta, 3, p) == 1 and beta != 1)
    # u(beta*x) = (beta*x)^3 - uP = beta^3 x^3 - uP = x^3 - uP.
    out["deck_fixes_u"] = (pow(beta, 3, p) == 1)
    out["deck_fixes_v"] = True  # v(x) = yP is constant in x
    out["deck_fixes_D"] = out["deck_fixes_u"] and out["beta_order3"]
    # Number of 9th roots of unity in F_p: gcd(9,p-1).  <Aut>=2*gcd for y^2=x^9+b.
    g = math.gcd(9, p-1)
    out["gcd_9_pminus1"] = g
    out["aut_order"] = 2*g
    # Orbit of P under the induced monomial maps (u,v)->(z^3 u, s v), z^9=1, s=+-1.
    z9 = set()
    for z in range(1, p):
        if pow(z, 9, p) == 1: z9.add(z)
    imgs = set()
    for z in z9:
        for s in (1, p-1):
            if (z*z*z % p) not in (0,): pass
            imgs.add((z*z*z % p * uP % p, s*yP % p))
    out["ninth_roots_in_Fp"] = len(z9)
    out["image_orbit_size"] = len(imgs)
    out["image_orbit_equals_aut_over_3"] = (len(imgs) == out["aut_order"]//3)

    # cube-root table: roots[c] is a cube root of c (or -1).
    roots = [-1]*p
    for x in range(p):
        c = x*x % p * x % p
        if roots[c] < 0: roots[c] = x
    # square-root table for C2 orbit-closed closure.
    sqr = [-1]*p
    for y in range(p):
        c = y*y % p
        if sqr[c] < 0: sqr[c] = y

    Bs = [math.isqrt(p), iroot(p*p, 3), iroot(p**3, 4)]
    out["B"] = Bs
    out["B_lt_p_over_3"] = [3*B < p for B in Bs]
    raw3 = [0,0,0]; orb3 = [0,0,0]; orb2 = [0,0,0]
    cube_count = 0; cube_nonzero = 0; uzero = 0; Epts = 0
    for x in range(p):
        v = (x*x % p*x + b) % p
        if v == 0:
            continue
        if legendre(v, p) != 1: continue
        Epts += 2
        u = x
        rr = roots[u]
        if rr >= 0:
            cube_count += 2
            if u != 0: cube_nonzero += 2
            else: uzero += 2
            r1 = rr; r2 = r1*beta % p; r3 = r2*beta % p
            mx = max(r1, r2, r3); mn = min(r1, r2, r3)
            for j, B in enumerate(Bs):
                if mx < B: raw3[j] += 2
                if mn < B: orb3[j] += 2
        ss = sqr[u]
        if ss >= 0:
            mn2 = min(ss, p-ss)
            for j, B in enumerate(Bs):
                if mn2 < B: orb2[j] += 2
    out["E_affine_points_counted"] = Epts
    out["cube_split_count"] = cube_count
    out["cube_split_count_nonzero"] = cube_nonzero
    out["cube_split_rate"] = cube_count / r
    out["cube_split_rate_nonzero"] = cube_nonzero / r
    out["u_zero_count"] = uzero
    out["raw_smooth_counts"] = raw3
    out["raw_smooth_yields"] = [c/r for c in raw3]
    out["orbit_smooth_counts"] = orb3
    out["orbit_smooth_yields"] = [c/r for c in orb3]
    out["c2_orbit_counts"] = orb2
    out["c2_orbit_yields"] = [c/r for c in orb2]
    out["theory_raw_yields"] = [(B/p)**3/3.0 for B in Bs]

    # C3 and C2 small-x factor-base sizes, and the exact C3 point count.
    N3 = 1
    small3 = [0,0,0]; small2 = [0,0,0]
    for x in range(p):
        v3 = (pow(x, 9, p) + b) % p
        v2 = (pow(x, 6, p) + b) % p
        n3 = 1 + legendre(v3, p)
        n2 = 1 + legendre(v2, p)
        N3 += n3
        for j, B in enumerate(Bs):
            if x < B: small3[j] += n3; small2[j] += n2
    out["C3_point_count"] = N3
    out["c3_small_counts"] = small3
    out["c2_small_counts"] = small2
    # Generic degree-4 density: C(|FB|,4)/p^4, compared with (B/p)^4/24.
    g4 = []; h4 = []
    for j, B in enumerate(Bs):
        A = small3[j]
        num = A*(A-1)*(A-2)*(A-3)//24 if A >= 4 else 0
        g4.append(num / p**4)
        h4.append((B/p)**4 / 24.0)
    out["deg4_density"] = g4
    out["deg4_theory"] = h4
    out["deg4_ratio"] = [g/h if h else None for g,h in zip(g4,h4)]
    # Cost calibration (orbit-closed yields): C_rel = |FB| / psi, C_LA = |FB|^2.
    rho = 0.5117 * math.sqrt(r)
    out["rho_baseline"] = rho
    C2 = []; C3 = []; R2 = []; R3 = []
    for j, B in enumerate(Bs):
        y2 = out["c2_orbit_yields"][j]; y3 = out["orbit_smooth_yields"][j]
        c2 = (small2[j]/y2 if y2 > 0 else None)
        c3 = (small3[j]/y3 if y3 > 0 else None)
        t2 = (c2 + small2[j]**2) if c2 is not None else None
        t3 = (c3 + small3[j]**2) if c3 is not None else None
        C2.append(c2); C3.append(c3); R2.append(t2); R3.append(t3)
    out["C2_relation_cost"] = C2; out["C3_relation_cost"] = C3
    out["C2_total_cost"] = R2; out["C3_total_cost"] = R3
    out["C2_total_ratio_rho"] = [x/rho if x else None for x in R2]
    out["C3_total_ratio_rho"] = [x/rho if x else None for x in R3]
    return out

def generate():
    curves = [analyze_curve(*c) for c in CURVES]
    n = len(curves)
    res = {"ok": True, "n_curves": n, "curves": curves}
    res["bits_list"] = sorted(set(c["bits"] for c in curves))
    res["residue_classes"] = sorted(set(c["p_mod9"] for c in curves))
    res["all_certified"] = all(c["p_prime"] and c["r_prime"] and c["order_equals_count"]
                              and c["P_on_curve"] and c["rP_is_infinity"]
                              and c["discriminant_nonzero"] for c in curves)
    res["all_pullback_divisible"] = all(c["pullback_divisible"] for c in curves)
    res["all_deck_fixed"] = all(c["deck_fixes_D"] for c in curves)
    res["all_aut_order_ok"] = all(c["aut_order"] == (18 if c["p_mod9"] == 1 else 6) for c in curves)
    res["all_image_orbit_ok"] = all(c["image_orbit_equals_aut_over_3"] for c in curves)
    res["cube_split_sum"] = sum(c["cube_split_count"] for c in curves)
    res["r_sum"] = sum(c["r"] for c in curves)
    res["pooled_cube_split_rate"] = res["cube_split_sum"] / res["r_sum"]
    res["cube_split_rate_min"] = min(c["cube_split_rate"] for c in curves)
    res["cube_split_rate_max"] = max(c["cube_split_rate"] for c in curves)
    res["raw_smooth_total"] = sum(sum(c["raw_smooth_counts"]) for c in curves)
    res["all_B_lt_p_over_3"] = all(all(c["B_lt_p_over_3"]) for c in curves)
    res["orbit_smooth_total"] = sum(sum(c["orbit_smooth_counts"]) for c in curves)
    return res

if __name__ == "__main__":
    import time
    t0 = time.time()
    D = generate()
    json.dump(D, open("t1209_results.json", "w"))
    print("wrote t1209_results.json in %.1fs; curves=%d all_certified=%s all_divisible=%s raw_total=%d pooled_cube=%.4f" % (
        time.time()-t0, D["n_curves"], D["all_certified"], D["all_pullback_divisible"],
        D["raw_smooth_total"], D["pooled_cube_split_rate"]))
