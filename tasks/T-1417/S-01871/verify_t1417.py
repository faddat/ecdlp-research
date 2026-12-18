#!/usr/bin/env python3
"""T-1417 (R30.2): algebraic interpolation degree of n(x,y).

For prime-order E: y^2 = x^3 + a x + b over F_p, #E = r, P a generator,
D_min = minimal total degree of f in F_p[x,y] with f([n]P) = n mod p
for all n = 1..r-1 (the discrete log read in F_p; r is within the Hasse
interval of p, so this loses at most the n vs n+p ambiguity).

Pair reduction: reducing f modulo y^2 = x^3+ax+b gives f = A(x) + y B(x)
on E. For the m = (r-1)/2 pairs {Q,-Q}, Q=[n]P, n=1..m, consistency
forces A(x_Q) = r/2 and B(x_Q) = (2n-r)/(2 y_Q) in F_p (since
f(Q)+f(-Q) = r mod p). Hence B must equal the
unique interpolant B* (deg < m) of the values (2n-r)/(2y_Q) at the
distinct x_Q, and the constant A = r/2 always works. A total-degree-D polynomial attains exactly
the B with deg B <= floor(3(D-1)/2): monomials x^i y^(2k+1), i+2k+1<=D,
reduce to y x^i (x^3+ax+b)^k with leading term y x^(i+3k); every
t <= floor(3(D-1)/2) occurs as i+3k with i+2k+1<=D (take k >= t-D+1,
k <= t/3), so triangularity gives all B of degree <= floor(3(D-1)/2),
and no larger degree is possible. Therefore
    D_min = min{ D : floor(3(D-1)/2) >= deg B* }.
B* is computed exactly by Newton divided differences over F_p.
The smallest curve of each family is additionally checked by direct
Gaussian elimination on the full monomial evaluation matrix.
Pure stdlib.
"""
import json, math

# family, p, a, b, r, P   (r = #E(F_p) prime, certified below)
CURVES = [
    ("j0", 139, 0, 2, 163, (3, 53)),
    ("j0", 277, 0, 5, 283, (2, 104)),
    ("j0", 541, 0, 2, 571, (1, 57)),
    ("j0", 1033, 0, 5, 1087, (1, 218)),
    ("general", 131, 1, 9, 137, (0, 3)),
    ("general", 263, 1, 25, 269, (0, 5)),
    ("general", 521, 1, 12, 541, (2, 148)),
    ("general", 1031, 1, 17, 1061, (2, 462)),
]


def is_prime(n):
    if n < 2:
        return False
    i = 2
    while i * i <= n:
        if n % i == 0:
            return n == i
        i += 1 if i == 2 else 2
    return True


def add(P, Q, p, a):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2 and (y1 + y2) % p == 0:
        return None
    if P == Q:
        lam = (3 * x1 * x1 + a) * pow(2 * y1, -1, p) % p
    else:
        lam = (y2 - y1) * pow(x2 - x1, -1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    return (x3, (lam * (x1 - x3) - y1) % p)


def mul(P, n, p, a):
    R = None
    while n:
        if n & 1:
            R = add(R, P, p, a)
        P = add(P, P, p, a)
        n >>= 1
    return R


def points(p, a, b, r, P):
    """[n]P for n=1..r-1 by incremental addition."""
    out = []
    Q = P
    for n in range(1, r):
        out.append(Q)
        Q = add(Q, P, p, a)
    assert Q is None
    return out


def interp_degree(xs, ys, mod):
    """Exact degree of the unique interpolant (deg < len(xs)) over F_mod,
    via Newton divided differences converted to monomial coefficients."""
    m = len(xs)
    coef = ys[:]
    for j in range(1, m):
        for i in range(m - 1, j - 1, -1):
            coef[i] = (coef[i] - coef[i - 1]) * pow(xs[i] - xs[i - j], -1, mod) % mod
    # Newton basis -> monomial coefficients
    poly = [0] * m
    basis = [1]  # prod_{i<k} (x - xs[i])
    for k in range(m):
        for i, c in enumerate(basis):
            poly[i] = (poly[i] + coef[k] * c) % mod
        if k < m - 1:
            nb = [0] * (len(basis) + 1)
            for i, c in enumerate(basis):
                nb[i] = (nb[i] - c * xs[k]) % mod
                nb[i + 1] = (nb[i + 1] + c) % mod
            basis = nb
    deg = max(i for i, c in enumerate(poly) if c % mod != 0)
    return deg, poly


def brute_consistent(pts, p, D):
    """Direct Gaussian elimination over F_p: does a total-degree-D f with
    f([n]P)=n mod p for all n exist? pts[n-1] = [n]P."""
    mons = [(i, j) for i in range(D + 1) for j in range(D + 1 - i)]
    rows = []
    for n, (x, y) in enumerate(pts, start=1):
        xp = [1] * (D + 1)
        yp = [1] * (D + 1)
        for i in range(1, D + 1):
            xp[i] = xp[i - 1] * x % p
            yp[i] = yp[i - 1] * y % p
        rows.append([xp[i] * yp[j] % p for i, j in mons] + [n % p])
    ncols = len(mons)
    piv_row = 0
    for col in range(ncols):
        piv = next((i for i in range(piv_row, len(rows)) if rows[i][col] % p), None)
        if piv is None:
            continue
        rows[piv_row], rows[piv] = rows[piv], rows[piv_row]
        inv = pow(rows[piv_row][col], -1, p)
        prow = [v * inv % p for v in rows[piv_row]]
        rows[piv_row] = prow
        for i in range(len(rows)):
            if i != piv_row and rows[i][col]:
                factor = rows[i][col]
                rows[i] = [(v - factor * pv) % p for v, pv in zip(rows[i], prow)]
        piv_row += 1
        if piv_row == len(rows):
            break
    return all(any(row[c] for c in range(ncols)) or row[ncols] == 0
               for row in rows)


def analyze(family, p, a, b, r, P, brute=False):
    assert is_prime(p) and is_prime(r)
    assert (4 * a ** 3 + 27 * b * b) % p != 0
    assert (P[1] ** 2 - P[0] ** 3 - a * P[0] - b) % p == 0
    assert mul(P, r, p, a) is None
    assert abs(p + 1 - r) <= 2 * math.isqrt(p) + 1  # Hasse: #E = r
    pts = points(p, a, b, r, P)
    m = (r - 1) // 2
    xs = [pts[n - 1][0] for n in range(1, m + 1)]
    assert len(set(xs)) == m  # x distinct on +- pairs
    ys = [(2 * n - r) % p * pow(2 * pts[n - 1][1], -1, p) % p
          for n in range(1, m + 1)]
    deg_b, poly = interp_degree(xs, ys, p)
    # verify B* interpolates and f(Q)=y*B*(x) gives n for all n
    for n in range(1, r):
        x, y = pts[n - 1]
        bv = 0
        for c in reversed(poly):
            bv = (bv * x + c) % p
        assert (2 * y * bv + r) % p == 2 * n % p  # f = r/2 + y B*(x)
    d_min = 1
    while (3 * (d_min - 1)) // 2 < deg_b:
        d_min += 1
    counting = 0
    while (counting + 1) * (counting + 2) // 2 < r - 1:
        counting += 1
    out = {"family": family, "p": p, "a": a, "b": b, "r": r, "m": m,
           "deg_Bstar": deg_b, "D_min": d_min,
           "counting_bound_D": counting,
           "sqrt_2r": round(math.sqrt(2 * r), 2),
           "D_over_r": round(d_min / r, 4)}
    if brute:
        out["brute_Dmin_consistent"] = brute_consistent(pts, p, d_min)
        out["brute_Dmin_minus1_consistent"] = brute_consistent(pts, p, d_min - 1)
        assert out["brute_Dmin_consistent"] is True
        assert out["brute_Dmin_minus1_consistent"] is False
    return out


def main():
    out = []
    seen = set()
    for c in CURVES:
        brute = c[0] not in seen
        seen.add(c[0])
        out.append(analyze(*c, brute=brute))
    summary = {
        "ok": True,
        "curves": len(out),
        "j0_D_min": [o["D_min"] for o in out if o["family"] == "j0"],
        "general_D_min": [o["D_min"] for o in out if o["family"] == "general"],
        "j0_r": [o["r"] for o in out if o["family"] == "j0"],
        "general_r": [o["r"] for o in out if o["family"] == "general"],
        "deg_Bstar_eq_m_minus_1": sum(1 for o in out
                                      if o["deg_Bstar"] == o["m"] - 1),
        "brute_checked": sum(1 for o in out if "brute_Dmin_consistent" in o),
    }
    print(json.dumps({"summary": summary, "per_curve": out}, indent=1))
    return summary


if __name__ == "__main__":
    main()
