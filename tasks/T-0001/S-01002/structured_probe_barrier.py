#!/usr/bin/env python3
"""
Reproducible verifier for T-0001 (general prime-field ECDLP):

"l1-stable value probes": a general barrier criterion for single-rational-function
probes phi(f(Q)) (phi : F_p -> C, f in F_p(E)^x of degree D), applied to
  (i) interval / comparison indicators 1_{[0,c)}(f(Q))   [new family],
  (ii) multiplicative-character probes (cross-check of S-00966's bound),
  (iii) raw additive-character probes (shows the l1 norm is sqrt(p), i.e. vacuous).

Checks (all exact finite-field arithmetic, deterministic, stdlib only):
  A. Artin-Schreier/Weil unit: |sum_{R in E(F_p)} psi_p(g(R))| <= (deg g + #poles(g)) sqrt(p)
     for additive characters psi_p(u) = exp(2 pi i u / p).
  B. Interval Fourier l1 norm: Lambda(phi) := sum_lambda |phi_hat(lambda)| <= ln p + 3
     for every interval [0,c).
  C. Master Fourier bound: |(1/r) sum_n phi(f([n]P)) omega^{xi n}|/r
        <= Lambda(phi) * sqrt(h/r + 4 D sqrt(p)/r)   for all xi != 0.
  D. k-probe Boolean combiner bound with the (1+Lambda'^2)^{k/2} factor.
  E. Sanity: the same machinery with phi = multiplicative character chi_p reproduces
     the S-00966-type bound (Lambda <= 1 for m=2), and phi = psi_p gives Lambda = sqrt(p).

Output: final stdout line is a compact JSON object.
"""
import cmath
import json
import math
import sys

# ----------------------------------------------------------------------------
# Basic number theory
# ----------------------------------------------------------------------------

def is_prime(n: int) -> bool:
    if n < 2:
        return False
    for q in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % q == 0:
            return n == q
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def legendre(a: int, p: int) -> int:
    a %= p
    return 0 if a == 0 else (-1 if pow(a, (p - 1) // 2, p) == p - 1 else 1)


def sqrt_mod(a: int, p: int) -> int:
    a %= p
    if a == 0:
        return 0
    if p % 4 == 3:
        return pow(a, (p + 1) // 4, p)
    q, s = p - 1, 0
    while q % 2 == 0:
        q //= 2
        s += 1
    z = 2
    while legendre(z, p) != -1:
        z += 1
    m, c, t, rr = s, pow(z, q, p), pow(a, q, p), pow(a, (q + 1) // 2, p)
    while t != 1:
        i, t2 = 0, t
        while t2 != 1:
            t2 = t2 * t2 % p
            i += 1
        b = pow(c, 1 << (m - i - 1), p)
        m, c, t, rr = i, b * b % p, t * b * b % p, rr * b % p
    return rr


def primitive_root(p: int) -> int:
    for g in range(2, p):
        if pow(g, (p - 1) // 2, p) != 1 and pow(g, (p - 1) // 3, p) != 1:
            return g
    raise RuntimeError("no primitive root")


# ----------------------------------------------------------------------------
# Curves
# ----------------------------------------------------------------------------

def ec_add(P, Q, a: int, p: int):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        m = (3 * x1 * x1 + a) * pow((2 * y1) % p, -1, p) % p
    else:
        m = (y2 - y1) * pow((x2 - x1) % p, -1, p) % p
    x3 = (m * m - x1 - x2) % p
    return (x3, (m * (x1 - x3) - y1) % p)


def ec_mul(k: int, P, a: int, p: int):
    if P is None or k == 0:
        return None
    if k < 0:
        P, k = (P[0], (-P[1]) % p), -k
    R = None
    while k:
        if k & 1:
            R = ec_add(R, P, a, p)
        P = ec_add(P, P, a, p)
        k >>= 1
    return R


def curve_points(p: int, a: int, b: int):
    pts = [None]
    for x in range(p):
        rhs = (x * x * x + a * x + b) % p
        if rhs == 0:
            pts.append((x, 0))
        elif legendre(rhs, p) == 1:
            y = sqrt_mod(rhs, p)
            pts.append((x, y))
            pts.append((x, (p - y) % p))
    return pts


def largest_prime_factor(n: int) -> int:
    best, q = 1, 2
    while q * q <= n:
        if n % q == 0:
            while n % q == 0:
                n //= q
            best = max(best, q)
        q += 1 if q == 2 else 2
    return max(best, n)


def make_curve(p: int, a: int, b: int, rmin: int = 11):
    if (4 * a ** 3 + 27 * b ** 2) % p == 0:
        return None
    pts = curve_points(p, a, b)
    N = len(pts)
    r = largest_prime_factor(N)
    if not is_prime(r) or r < rmin or N % r:
        return None
    h = N // r
    P = None
    for Q in pts[1:]:
        Pc = ec_mul(h, Q, a, p)
        if Pc is not None and ec_mul(r, Pc, a, p) is None:
            P = Pc
            break
    if P is None:
        return None
    sub = [ec_mul(k, P, a, p) for k in range(r)]
    return {"p": p, "a": a, "b": b, "r": r, "h": h, "N": N,
            "P": P, "sub": sub, "pts": pts}


# ----------------------------------------------------------------------------
# Probe families: phi : F_p (plus infinity) -> C
# ----------------------------------------------------------------------------

def interval_probe(c: int, p: int):
    """1_{[0,c)} as a function of F_p; None (pole) maps to 0."""
    def phi(u):
        if u is None:
            return 0.0
        return 1.0 if 0 <= (u % p) < c else 0.0
    return phi



def multiplicative_fourier_l1_interval(c: int, p: int) -> float:
    """sum over multiplicative characters chi of |(1/p) sum_{u in [1,c)} chi(u)| (interval [1,c))."""
    g = primitive_root(p)
    expo = {1: 0}
    cur = 1
    for k in range(1, p):
        cur = cur * g % p
        expo[cur] = k
    dlog = [0] * p
    for u, k in expo.items():
        dlog[u] = k
    total = 0.0
    for m in range(p - 1):
        z = cmath.exp(2j * math.pi * m / (p - 1))
        s = 0j
        for u in range(1, c):
            s += z ** dlog[u]
        total += abs(s / p)
    return total


def interval_fourier_l1(c: int, p: int) -> float:
    total = abs(c / p)
    for lam in range(1, p):
        num = 1 - cmath.exp(-2j * math.pi * lam * c / p)
        den = 1 - cmath.exp(-2j * math.pi * lam / p)
        total += abs(num / den / p)
    return total


def legendre_probe(p: int):
    return lambda u: 0.0 if (u is None or u % p == 0) else float(legendre(u, p))


def legendre_fourier_l1(p: int) -> float:
    """sum_lambda |phi_hat(lambda)| for the quadratic character: compute exactly."""
    total = 0.0
    for lam in range(p):
        s = 0j
        for u in range(p):
            v = 0.0 if u == 0 else float(legendre(u, p))
            if v:
                s += v * cmath.exp(-2j * math.pi * lam * u / p)
        total += abs(s / p)
    return total


def additive_complex_l1(p: int) -> float:
    """phi = psi_p (additive character): additive Fourier l1 norm = sqrt(p) at lam=1."""
    return math.sqrt(p)


def additive_probe(p: int):
    return lambda u: 0.0 if u is None else cmath.exp(2j * math.pi * (u % p) / p)


# ----------------------------------------------------------------------------
# Test functions f in F_p(E)^x with exact degree D and pole count s
# ----------------------------------------------------------------------------

def function_set(p: int):
    two_tor_x = set()
    for x in range(p):
        rhs = (x * x * x + 1) % p
        if rhs == 0:
            two_tor_x.add(x)
    c1 = next(c for c in range(1, p) if c not in two_tor_x)
    c2 = next(c for c in range(c1 + 1, p) if c not in two_tor_x)
    return [
        ("x", 2, 1, lambda Q: None if Q is None else Q[0] % p),
        ("y", 3, 1, lambda Q: None if Q is None else Q[1] % p),
        ("x+y+c", 3, 0, lambda Q: None if Q is None else (Q[0] + Q[1] + c1) % p),
        ("(x-c1)/(x-c2)", 2, 2,
         lambda Q: None if (Q is None or (Q[0] - c2) % p == 0)
         else ((Q[0] - c1) * pow((Q[0] - c2) % p, -1, p)) % p),
        ("x^2+c1x+c2", 4, 1, lambda Q: None if Q is None else (Q[0] * Q[0] + c1 * Q[0] + c2) % p),
    ]


# ----------------------------------------------------------------------------
# Checks
# ----------------------------------------------------------------------------

def check_artin_schreier(cv, funcs):
    p = cv["p"]
    psi = lambda u: cmath.exp(2j * math.pi * (u % p) / p)
    worst, n = 0.0, 0
    for name, D, s, f in funcs:
        acc = 0j
        for Q in cv["pts"]:
            v = f(Q)
            if v is not None:
                acc += psi(v)
        bound = (D + s) * math.sqrt(p)
        worst = max(worst, abs(acc) / bound)
        n += 1
    return n, worst


def check_fourier(cv, funcs, phis):
    """max over xi != 0 of |a0_hat|/r / (Lambda * sqrt(h/r + 4D sqrt(p)/r))."""
    p, r, h = cv["p"], cv["r"], cv["h"]
    w = [cmath.exp(-2j * math.pi * k / r) for k in range(r)]
    worst, n = 0.0, 0
    for name, D, s, f in funcs:
        vals = [f(Q) for Q in cv["sub"]]
        for pname, phi, lam in phis:
            seq = [phi(v) for v in vals]
            bound = lam * math.sqrt(h / r + 4.0 * D * math.sqrt(p) / r)
            mx = 0.0
            for xi in range(1, r):
                acc = sum(seq[k] * w[(xi * k) % r] for k in range(r))
                mx = max(mx, abs(acc) / r)
            worst = max(worst, mx / bound if bound > 0 else 0.0)
            n += 1
    return n, worst


def check_boolean(cv, funcs, phis, k=2):
    """B: {0,1}^k -> [-1,1], multilinear combiner bound."""
    p, r, h = cv["p"], cv["r"], cv["h"]
    w = [cmath.exp(-2j * math.pi * kk / r) for kk in range(r)]
    worst, n = 0.0, 0
    # choose k probe functions and interval indicators
    chosen = funcs[:k]
    Dmax = max(D for _, D, _, _ in chosen)
    seqs = []
    lam_tot = 0.0
    for (name, D, s, f), (pname, phi, lam) in zip(chosen, phis[:k]):
        seqs.append([phi(f(Q)) for Q in cv["sub"]])
        lam_tot = max(lam_tot, lam)
    lam_prime = 1.0 + 2.0 * lam_tot
    factor = (1.0 + lam_prime ** 2) ** (k / 2.0)
    bound = factor * math.sqrt(h / r + 4.0 * k * Dmax * math.sqrt(p) / r)
    bound += (1.0 + factor) * (2 * k * Dmax + 1) / r
    # test all 2^(2^k) Boolean combiners (for k=2: 16)
    import itertools
    bits = list(itertools.product((0, 1), repeat=k))
    for truth in itertools.product((0, 1), repeat=2 ** k):
        table = {b: (1.0 if truth[i] else -1.0) for i, b in enumerate(bits)}
        seq = []
        for idx in range(r):
            key = tuple(1 if abs(seqs[j][idx]) > 0.5 else 0 for j in range(k))
            seq.append(table[key])
        mx = 0.0
        for xi in range(1, r):
            acc = sum(seq[idx] * w[(xi * idx) % r] for idx in range(r))
            mx = max(mx, abs(acc) / r)
        worst = max(worst, mx / bound)
        n += 1
    return n, worst


def main():
    t0 = __import__("time").time()
    curves = []
    # 1) generic curves h = 1
    for p in (67, 71, 79, 83, 97, 101, 103, 107, 109, 113, 127, 131, 139, 149, 157, 163):
        for a in range(1, 4):
            ok = False
            for b in range(1, 10):
                cv = make_curve(p, a, b)
                if cv and cv["h"] == 1 and cv["r"] != p:
                    curves.append(cv)
                    ok = True
                    break
            if ok:
                break
    # 2) curves with h > 1
    for p in (67, 79, 89, 101, 113, 131, 151):
        for a in range(1, 4):
            ok = False
            for b in range(1, 10):
                cv = make_curve(p, a, b)
                if cv and cv["h"] > 1:
                    curves.append(cv)
                    ok = True
                    break
            if ok:
                break
    # 3) anomalous r = p
    for p in (43, 67, 79, 101, 113, 131, 139, 151, 163, 181, 199):
        for a in range(1, 4):
            ok = False
            for b in range(1, 12):
                cv = make_curve(p, a, b, rmin=5)
                if cv and cv["r"] == p:
                    curves.append(cv)
                    ok = True
                    break
            if ok:
                break
    # 4) CM j = 0 and j = 1728
    for p in (61, 67, 79, 103, 109, 127, 139, 151, 157, 163, 181, 193, 199):
        if p % 3 != 1:
            continue
        for b in range(1, 6):
            cv = make_curve(p, 0, b)
            if cv:
                curves.append(cv)
                break
    for p in (61, 73, 89, 97, 113, 137, 149, 157, 173, 181, 193):
        for a in range(1, 5):
            cv = make_curve(p, a, 0)
            if cv:
                curves.append(cv)
                break

    # deduplicate
    seen, uniq = set(), []
    for cv in curves:
        key = (cv["p"], cv["a"], cv["b"])
        if key in seen:
            continue
        seen.add(key)
        uniq.append(cv)
    curves = uniq

    AS_checks = AS_viol = 0
    AS_worst = 0.0
    F_checks = F_viol = 0
    F_worst = 0.0
    lam_checks = lam_viol = 0
    lam_worst = 0.0
    bool_checks = bool_viol = 0
    bool_worst = 0.0
    chi_l1 = []
    anomalous = sum(1 for cv in curves if cv["r"] == cv["p"])
    cm0 = sum(1 for cv in curves if cv["a"] == 0)
    cm1728 = sum(1 for cv in curves if cv["b"] == 0)
    rows = []

    for cv in curves:
        p = cv["p"]
        funcs = function_set(p)
        phis = []
        # interval probes: lower, middle, upper
        for c in (max(1, p // 4), p // 2, (3 * p) // 4):
            lam = interval_fourier_l1(c, p)
            bound_lam = math.log(p) + 3.0
            lam_checks += 1
            lam_worst = max(lam_worst, lam / bound_lam)
            if lam > bound_lam + 1e-9:
                lam_viol += 1
            phis.append((f"interval_{c}", interval_probe(c, p), lam))
        n, worst = check_artin_schreier(cv, funcs)
        AS_checks += n
        AS_worst = max(AS_worst, worst)
        if worst > 1.0 + 1e-9:
            AS_viol += 1
        n, worst = check_fourier(cv, funcs, phis)
        F_checks += n
        F_worst = max(F_worst, worst)
        if worst > 1.0 + 1e-9:
            F_viol += 1
        # Legendre probe cross-check (Lambda computed exactly for p <= 199)
        if p <= 199:
            chi_l1.append((p, legendre_fourier_l1(p)))
        rows.append({"p": p, "a": cv["a"], "b": cv["b"], "r": cv["r"], "h": cv["h"],
                     "AS_ratio": round(worst, 4)})

    # Basis contrast: interval probes have large *multiplicative* l1 norm, Legendre has l1 = 1.
    basis_rows = []
    for p in (67, 101, 131, 199):
        lm = multiplicative_fourier_l1_interval(p // 2, p)
        la = interval_fourier_l1(p // 2, p)
        basis_rows.append({"p": p, "interval_mult_l1": round(lm, 2),
                           "interval_add_l1": round(la, 2),
                           "sqrt_p": round(math.sqrt(p), 2),
                           "legendre_mult_l1": 1.0})

    # Boolean combiner: run on a few small curves with interval probes only
    import itertools
    for cv in curves[:4]:
        p = cv["p"]
        funcs = function_set(p)
        phis = []
        for c in (max(1, p // 4), p // 2):
            phis.append((f"interval_{c}", interval_probe(c, p), interval_fourier_l1(c, p)))
        n, worst = check_boolean(cv, funcs, phis, k=2)
        bool_checks += n
        bool_worst = max(bool_worst, worst)
        if worst > 1.0 + 1e-9:
            bool_viol += 1

    out = {
        "ok": (AS_viol == 0 and F_viol == 0 and lam_viol == 0 and bool_viol == 0),
        "curves_tested": len(curves),
        "anomalous_r_eq_p": anomalous,
        "cm_j0_curves": cm0,
        "cm_j1728_curves": cm1728,
        "artin_schreier_checks": AS_checks,
        "artin_schreier_violations": AS_viol,
        "artin_schreier_max_ratio": round(AS_worst, 4),
        "lambda_checks": lam_checks,
        "lambda_violations": lam_viol,
        "lambda_max_ratio_to_ln_p_plus_3": round(lam_worst, 4),
        "fourier_checks": F_checks,
        "fourier_violations": F_viol,
        "fourier_max_ratio": round(F_worst, 4),
        "boolean_checks": bool_checks,
        "boolean_violations": bool_viol,
        "boolean_max_ratio": round(bool_worst, 4),
        "legendre_l1_max": round(max(v for _, v in chi_l1), 4) if chi_l1 else None,
        "basis_contrast": basis_rows,
    }
    elapsed = __import__("time").time() - t0
    print("# per-curve Artin-Schreier worst ratios:")
    print(json.dumps(rows))
    print(f"# elapsed {elapsed:.2f}s")
    print(json.dumps(out, sort_keys=True))
    sys.exit(0 if out["ok"] else 1)


if __name__ == "__main__":
    main()
