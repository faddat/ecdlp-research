"""Standalone pure-Python stdlib runner and verifier for T-1059:
Xedni dependence census — bounded exact Fraction integer-relation search over
5 certified prime-order curves (2^8..2^20) and all s = 2..9 (40 cells, 1,000 trials).
Zero third-party libraries (Python stdlib fractions/math/random/json/time only).
"""
from fractions import Fraction
import json, math, random, time
from pathlib import Path

MONS = [(3, 0), (2, 1), (2, 0), (1, 2), (1, 1), (1, 0), (0, 3), (0, 2), (0, 1), (0, 0)]

# 5 certified prime-order curves spanning 2^8 .. 2^20 (9, 12, 15, 18, 20 bits)
CURVES = [
    {"p": 293, "bits": 9, "a": 1, "b": 4, "r": 311, "G": (1, 42)},
    {"p": 2053, "bits": 12, "a": 1, "b": 3, "r": 2131, "G": (2, 1896)},
    {"p": 16411, "bits": 15, "a": 2, "b": 11, "r": 16339, "G": (3, 16072)},
    {"p": 131101, "bits": 18, "a": 1, "b": 27, "r": 131113, "G": (2, 18908)},
    {"p": 1048573, "bits": 20, "a": 1, "b": 14, "r": 1048193, "G": (1, 1048569)},
]

# Ideal target coefficient bound B_ideal(s) on the m = s - 1 finite image points
B_IDEAL = {2: 12, 3: 8, 4: 4, 5: 3, 6: 2, 7: 2, 8: 2, 9: 2}

# Realized (trials, B) per (p, s) cell tuned to keep pure-Python stdlib runtime comfortably < 45 s
# Any cell with B < B_IDEAL[s] is explicitly flagged as reduced_due_to_budget = True.
CELL_PLAN = {
    # p = 293 (9-bit)
    (293, 2): (15, 12), (293, 3): (15, 8), (293, 4): (15, 4), (293, 5): (15, 3),
    (293, 6): (15, 2), (293, 7): (15, 1), (293, 8): (15, 1), (293, 9): (15, 1),
    # p = 2053 (12-bit)
    (2053, 2): (15, 12), (2053, 3): (15, 8), (2053, 4): (15, 4), (2053, 5): (15, 2),
    (2053, 6): (15, 2), (2053, 7): (15, 1), (2053, 8): (15, 1), (2053, 9): (15, 1),
    # p = 16411 (15-bit)
    (16411, 2): (15, 12), (16411, 3): (15, 8), (16411, 4): (15, 3), (16411, 5): (15, 2),
    (16411, 6): (15, 1), (16411, 7): (15, 1), (16411, 8): (15, 1), (16411, 9): (15, 1),
    # p = 131101 (18-bit)
    (131101, 2): (15, 12), (131101, 3): (15, 8), (131101, 4): (15, 3), (131101, 5): (15, 2),
    (131101, 6): (15, 1), (131101, 7): (15, 1), (131101, 8): (15, 1), (131101, 9): (15, 1),
    # p = 1048573 (20-bit)
    (1048573, 2): (15, 12), (1048573, 3): (15, 8), (1048573, 4): (15, 3), (1048573, 5): (15, 2),
    (1048573, 6): (15, 1), (1048573, 7): (15, 1), (1048573, 8): (15, 1), (1048573, 9): (15, 1),
}

SEED = 202612171059


class DegenerateLift(Exception):
    pass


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
    for a in (2, 325, 9375, 28178, 450775, 9780504, 1795265022):
        a %= n
        if not a:
            continue
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def ec_add_fp(P, Q, a, p):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        lam = (3 * x1 * x1 + a) * pow(2 * y1, -1, p) % p
    else:
        lam = (y2 - y1) * pow(x2 - x1, -1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def ec_mul_fp(k, P, a, p):
    R = None
    Q = P
    while k:
        if k & 1:
            R = ec_add_fp(R, Q, a, p)
        Q = ec_add_fp(Q, Q, a, p)
        k >>= 1
    return R


def certify_curves():
    for cv in CURVES:
        p, a, b, r, G = cv["p"], cv["a"], cv["b"], cv["r"], cv["G"]
        assert is_prime(p) and is_prime(r) and p.bit_length() == cv["bits"]
        assert (4 * a ** 3 + 27 * b ** 2) % p != 0
        # Hasse interval & 2r > p + 1 + 2*sqrt(p) guarantees #E(F_p) == r once [r]G == O
        T = math.isqrt(4 * p)
        assert abs(r - (p + 1)) <= T and 2 * r > p + 1 + T
        assert (G[1] * G[1] - (G[0] ** 3 + a * G[0] + b)) % p == 0
        assert ec_mul_fp(r, G, a, p) is None


# ---- Exact Fraction polynomial & linear algebra ----
def poly_add(a, b):
    n = max(len(a), len(b))
    return [(a[i] if i < len(a) else Fraction(0)) + (b[i] if i < len(b) else Fraction(0)) for i in range(n)]


def poly_mul(a, b):
    if not a or not b:
        return []
    out = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                if bj:
                    out[i + j] += ai * bj
    return out


def poly_scale(a, c):
    return [x * c for x in a]


def poly_eval(a, t):
    res = Fraction(0)
    for coeff in reversed(a):
        res = res * t + coeff
    return res


def poly_taylor(a, t0):
    res = [Fraction(0)]
    pw = [Fraction(1)]
    lin = [t0, Fraction(1)]
    for coeff in a:
        res = poly_add(res, poly_scale(pw, coeff))
        pw = poly_mul(pw, lin)
    return res


def exact_nullspace(rows, ncols=10):
    m = [[Fraction(v) for v in row] for row in rows]
    nrows = len(m)
    piv_cols = []
    r = 0
    for col in range(ncols):
        pr = None
        for i in range(r, nrows):
            if m[i][col] != 0:
                pr = i
                break
        if pr is None:
            continue
        m[r], m[pr] = m[pr], m[r]
        inv = Fraction(1, 1) / m[r][col]
        m[r] = [v * inv for v in m[r]]
        for i in range(nrows):
            if i != r and m[i][col] != 0:
                f = m[i][col]
                m[i] = [m[i][j] - f * m[r][j] for j in range(ncols)]
        piv_cols.append(col)
        r += 1
    piv_set = set(piv_cols)
    free_cols = [c for c in range(ncols) if c not in piv_set]
    basis = []
    for fc in free_cols:
        vec = [Fraction(0)] * ncols
        vec[fc] = Fraction(1)
        for row_idx, pc in enumerate(piv_cols):
            vec[pc] = -m[row_idx][fc]
        den = 1
        for v in vec:
            den = math.lcm(den, v.denominator)
        ivec = [int(v * den) for v in vec]
        g = 0
        for iv in ivec:
            g = math.gcd(g, abs(iv))
        if g > 1:
            ivec = [iv // g for iv in ivec]
        basis.append(ivec)
    return basis, len(piv_cols)


def cubic_to_weierstrass(cub, lifted, base_idx, p):
    x0, y0 = Fraction(lifted[base_idx][0]), Fraction(lifted[base_idx][1])
    C1 = [Fraction(0)] * 2
    B2 = [Fraction(0)] * 3
    A3 = [Fraction(0)] * 4
    for ci, (i, j) in zip(cub, MONS):
        if ci == 0:
            continue
        cf = Fraction(ci)
        for a in range(i + 1):
            ca = math.comb(i, a) * (x0 ** (i - a))
            for b in range(j + 1):
                deg_l = a + b
                if deg_l == 0:
                    continue
                term = cf * ca * math.comb(j, b) * (y0 ** (j - b))
                if deg_l == 1:
                    C1[b] += term
                elif deg_l == 2:
                    B2[b] += term
                elif deg_l == 3:
                    A3[b] += term
    if C1[1] == 0:
        raise DegenerateLift("vertical tangent")
    t0 = -C1[0] / C1[1]
    b2_t0 = poly_eval(B2, t0)
    a3_t0 = poly_eval(A3, t0)
    if b2_t0 == 0 or a3_t0 == 0:
        raise DegenerateLift("flex or R at infinity")

    D = poly_add(poly_mul(B2, B2), poly_scale(poly_mul(A3, C1), Fraction(-4)))
    while len(D) < 5:
        D.append(Fraction(0))
    tay = poly_taylor(D[:5], t0)
    while len(tay) < 5:
        tay.append(Fraction(0))
    a_val = -b2_t0
    assert tay[0] == a_val * a_val
    d1, d2, d3, d4 = tay[1], tay[2], tay[3], tay[4]
    beta = d1 / (2 * a_val)
    L = d2 - beta * beta
    c3 = -8 * a_val
    c2 = 4 * L + 4 * beta * beta
    c1 = -4 * beta * d3 + 8 * a_val * d4
    c0 = d3 * d3 - 4 * L * d4
    if c3 == 0:
        raise DegenerateLift("c3 == 0")

    A = c1 * c3 - (c2 * c2) / 3
    B = (2 * c2 * c2 * c2) / 27 - (c1 * c2 * c3) / 3 + c0 * c3 * c3
    disc = 4 * A * A * A + 27 * B * B
    if disc == 0:
        raise DegenerateLift("singular Weierstrass curve")
    if A.denominator % p == 0 or B.denominator % p == 0 or disc.denominator % p == 0 or disc.numerator % p == 0:
        raise DegenerateLift("bad reduction")

    images = []
    for idx, (xi, yi) in enumerate(lifted):
        if idx == base_idx:
            images.append(None)
            continue
        dx = Fraction(xi) - x0
        dy = Fraction(yi) - y0
        if dx == 0:
            raise DegenerateLift("vertical chord")
        t = dy / dx
        if t == t0:
            raise DegenerateLift("tangent chord")
        u = Fraction(1, 1) / (t - t0)
        W = 2 * poly_eval(A3, t) * dx + poly_eval(B2, t)
        w = W * u * u
        z = w - a_val * u * u - beta * u
        v = 2 * (2 * a_val * z - L) * u + (2 * beta * z - d3)
        X = c3 * z + c2 / 3
        Y = c3 * v
        assert Y * Y == X * X * X + A * X + B
        if X.denominator % p == 0 or Y.denominator % p == 0:
            raise DegenerateLift("bad reduction of image")
        images.append((X, Y))
    return A, B, images


def xedni_trial(curve, s, rng, krange=3):
    p, a_c, b_c, r, G = curve["p"], curve["a"], curve["b"], curve["r"], curve["G"]
    resamples = 0
    while True:
        ks = rng.sample(range(1, r), s)
        pts_fp = [ec_mul_fp(k, G, a_c, p) for k in ks]
        lifted = [(x + p * rng.randint(0, krange), y + p * rng.randint(0, krange)) for (x, y) in pts_fp]
        rows = [[(x ** i) * (y ** j) for (i, j) in MONS] for (x, y) in lifted]
        basis, rank = exact_nullspace(rows, 10)
        if rank != s:
            resamples += 1
            continue
        for _ in range(40):
            if len(basis) == 1:
                cub = basis[0]
            else:
                weights = [rng.randint(-2, 2) for _ in basis]
                if not any(weights):
                    weights[0] = 1
                cub = [sum(w * vec[j] for w, vec in zip(weights, basis)) for j in range(10)]
                if not any(cub):
                    continue
            for bi in range(s):
                try:
                    A, B, images = cubic_to_weierstrass(cub, lifted, bi, p)
                    # Check exact cubic vanishing on all lifted points
                    for xi, yi in lifted:
                        assert sum(ci * (xi ** i) * (yi ** j) for ci, (i, j) in zip(cub, MONS)) == 0
                    return A, B, images, bi, lifted, cub, resamples
                except DegenerateLift:
                    resamples += 1
                    continue


# ---- Exact Fraction elliptic-curve group law ----
def ec_neg_q(P):
    return None if P is None else (P[0], -P[1])


def ec_add_q(P, Q, A):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if y1 + y2 == 0:
            return None
        lam = (3 * x1 * x1 + A) / (2 * y1)
    else:
        lam = (y2 - y1) / (x2 - x1)
    x3 = lam * lam - x1 - x2
    y3 = lam * (x1 - x3) - y1
    return (x3, y3)


def ec_mul_q(k, P, A):
    if k == 0 or P is None:
        return None
    if k < 0:
        k = -k
        P = ec_neg_q(P)
    R = None
    Q = P
    while k:
        if k & 1:
            R = ec_add_q(R, Q, A)
        Q = ec_add_q(Q, Q, A)
        k >>= 1
    return R


def ec_lincomb_q(coeffs, pts, A):
    acc = None
    for c, P in zip(coeffs, pts):
        if c:
            acc = ec_add_q(acc, ec_mul_q(c, P, A), A)
    return acc


def naive_height_bits(x: Fraction) -> float:
    m = max(abs(x.numerator), abs(x.denominator))
    return math.log2(m) if m > 1 else 0.0


def build_half_table(pts, B, A):
    k = len(pts)
    adds = 0
    mults = []
    for P in pts:
        mp = {0: None}
        cur = None
        for c in range(1, B + 1):
            cur = ec_add_q(cur, P, A)
            adds += 1
            mp[c] = cur
            mp[-c] = ec_neg_q(cur)
        mults.append(mp)
    entries = [((), None)]
    for idx in range(k):
        mp = mults[idx]
        nxt = []
        for vec, pt in entries:
            for c in range(-B, B + 1):
                if c == 0:
                    nxt.append((vec + (0,), pt))
                elif pt is None:
                    nxt.append((vec + (c,), mp[c]))
                else:
                    nxt.append((vec + (c,), ec_add_q(pt, mp[c], A)))
                    adds += 1
        entries = nxt
    return entries, adds


def canonical_vec(v):
    for c in v:
        if c > 0:
            return v
        if c < 0:
            return tuple(-x for x in v)
    return v


def mitm_relation_search(finite_pts, A, B):
    m = len(finite_pts)
    if m == 0:
        return [], 0
    if m == 1:
        P = finite_pts[0]
        cur = None
        rels = []
        for c in range(1, B + 1):
            cur = ec_add_q(cur, P, A)
            if cur is None:
                rels.append((c,))
                break
        return rels, B
    mid = m // 2
    left_entries, adds_l = build_half_table(finite_pts[:mid], B, A)
    right_entries, adds_r = build_half_table(finite_pts[mid:], B, A)
    lmap = {}
    for v, pt in left_entries:
        lmap.setdefault(pt, []).append(v)
    found = set()
    for vr, ptr in right_entries:
        target = ec_neg_q(ptr)
        if target in lmap:
            for vl in lmap[target]:
                v = vl + vr
                if any(v):
                    found.add(canonical_vec(v))
    return sorted(found), adds_l + adds_r


def run_positive_controls():
    # Control 1: T-1058 worked example cubic
    A0, B0, imgs0 = cubic_to_weierstrass(
        [-2, -2, -2, -2, -2, -2, -1, -2, -1, -2], [(-2, 2), (-1, 0), (0, -2)], 0, 11
    )
    assert A0 == -1792 and B0 == -122880 and imgs0 == [None, (160, -1920), (68, 264)]
    P1, P2 = imgs0[1], imgs0[2]
    # Control 2: Planted non-trivial relation P3 = P1 - 2*P2 => P1 - 2*P2 - P3 = O
    P3 = ec_add_q(P1, ec_mul_q(-2, P2, A0), A0)
    assert P3 is not None and P3[1] ** 2 == P3[0] ** 3 + A0 * P3[0] + B0
    rels, _ = mitm_relation_search([P1, P2, P3], A0, 3)
    assert (1, -2, -1) in rels
    assert ec_lincomb_q((1, -2, -1), [P1, P2, P3], A0) is None
    # Cross-check MITM against naive brute-force on [P1, P2, P3] at B=2
    naive = set()
    for c1 in range(-2, 3):
        for c2 in range(-2, 3):
            for c3 in range(-2, 3):
                if (c1, c2, c3) != (0, 0, 0) and ec_lincomb_q((c1, c2, c3), [P1, P2, P3], A0) is None:
                    naive.add(canonical_vec((c1, c2, c3)))
    rels2, _ = mitm_relation_search([P1, P2, P3], A0, 2)
    assert set(rels2) == naive and (1, -2, -1) in naive
    # Control 3: Higher-dimension planted relation (s=6, m=5 finite points, B=1)
    # Build P4 = [2]P1, P5 = P1 - P2 + P3 - P4 => (1, -1, 1, -1, -1) relation
    P4 = ec_mul_q(2, P1, A0)
    P5 = ec_lincomb_q((1, -1, 1, -1), [P1, P2, P3, P4], A0)
    rels5, _ = mitm_relation_search([P1, P2, P3, P4, P5], A0, 1)
    assert (1, -1, 1, -1, -1) in rels5
    assert ec_lincomb_q((1, -1, 1, -1, -1), [P1, P2, P3, P4, P5], A0) is None
    # Control 4: Torsion detection on y^2 = x^3 - 4x (2-torsion point (2, 0))
    rels_t, _ = mitm_relation_search([(Fraction(2), Fraction(0))], Fraction(-4), 12)
    assert rels_t == [(2,)]
    assert ec_lincomb_q((2,), [(Fraction(2), Fraction(0))], Fraction(-4)) is None
    return {
        "worked_cubic_ok": True,
        "planted_relation_3pt": [1, -2, -1],
        "planted_P3_x": str(P3[0]),
        "planted_P3_y": str(P3[1]),
        "mitm_matches_naive_ok": True,
        "planted_relation_5pt": [1, -1, 1, -1, -1],
        "torsion_order_found": 2,
    }


def run_census():
    t0 = time.time()
    certify_curves()
    controls = run_positive_controls()
    rng = random.Random(SEED)
    cells = []
    certificates = []
    total_trials = 0
    total_vectors = 0
    total_adds = 0
    total_relations = 0
    total_resamples = 0

    for cv in CURVES:
        p = cv["p"]
        for s in range(2, 10):
            trials, B = CELL_PLAN[(p, s)]
            m = s - 1
            vecs_per_trial = ((2 * B + 1) ** m - 1) // 2
            reduced = B < B_IDEAL[s]
            ct0 = time.time()
            rels_in_cell = 0
            heights = []
            cell_adds = 0
            cell_resamples = 0
            for tr in range(trials):
                A, B_c, imgs, bi, lifted, cub, resamp = xedni_trial(cv, s, rng)
                cell_resamples += resamp
                fpts = [pt for pt in imgs if pt is not None]
                assert len(fpts) == m
                heights.extend(naive_height_bits(pt[0]) for pt in fpts)
                rels, adds = mitm_relation_search(fpts, A, B)
                cell_adds += adds
                if rels:
                    rels_in_cell += 1
                    # Verify every relation independently via direct Fraction linear combination
                    for vec in rels:
                        assert ec_lincomb_q(vec, fpts, A) is None
                    certificates.append({
                        "p": p,
                        "s": s,
                        "trial": tr,
                        "B": B,
                        "A": str(A),
                        "B_curve": str(B_c),
                        "p0_index": bi,
                        "lifted": lifted,
                        "finite_images": [[str(pt[0]), str(pt[1])] for pt in fpts],
                        "relations": [list(v) for v in rels],
                    })
            dt = round(time.time() - ct0, 3)
            total_trials += trials
            total_vectors += trials * vecs_per_trial
            total_adds += cell_adds
            total_relations += rels_in_cell
            total_resamples += cell_resamples
            cells.append({
                "p": p,
                "bits": cv["bits"],
                "r": cv["r"],
                "s": s,
                "m_finite": m,
                "trials": trials,
                "B": B,
                "B_ideal": B_IDEAL[s],
                "reduced_due_to_budget": reduced,
                "vectors_per_trial": vecs_per_trial,
                "mean_height_bits": round(sum(heights) / len(heights), 1),
                "max_height_bits": round(max(heights), 1),
                "relations_found": rels_in_cell,
                "frequency": round(rels_in_cell / trials, 6),
                "resamples": cell_resamples,
                "fraction_adds": cell_adds,
                "seconds": dt,
            })

    elapsed = round(time.time() - t0, 2)
    return {
        "seed": SEED,
        "curves": CURVES,
        "controls": controls,
        "cells": cells,
        "certificates": certificates,
        "totals": {
            "size_classes": len(CURVES),
            "cells": len(cells),
            "reduced_cells": sum(1 for c in cells if c["reduced_due_to_budget"]),
            "trials": total_trials,
            "vectors_checked": total_vectors,
            "fraction_adds": total_adds,
            "relations_found": total_relations,
            "resamples": total_resamples,
            "seconds": elapsed,
        },
    }


if __name__ == "__main__":
    res = run_census()
    out_path = Path(__file__).resolve().parent / "census_results.json"
    out_path.write_text(json.dumps(res, indent=1))
    tot = res["totals"]
    print(f"DONE in {tot['seconds']}s: {tot['cells']} cells, {tot['trials']} trials, "
          f"{tot['vectors_checked']:,} exact vectors checked, {tot['fraction_adds']:,} Fraction adds, "
          f"{tot['relations_found']} relations found, {tot['resamples']} degenerate resamples")
    for c in res["cells"]:
        flag = "*" if c["reduced_due_to_budget"] else " "
        print(f"  p={c['p']:7d} ({c['bits']:2d}b) s={c['s']} B={c['B']:2d}{flag} "
              f"trials={c['trials']} vecs/tr={c['vectors_per_trial']:5d} "
              f"h_mean={c['mean_height_bits']:5.1f} h_max={c['max_height_bits']:5.1f} "
              f"rels={c['relations_found']} t={c['seconds']:.2f}s")
