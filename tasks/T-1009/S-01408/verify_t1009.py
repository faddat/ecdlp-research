#!/usr/bin/env python3
"""
Standalone pure-Python verifier for T-1009 (R15.2):
  1. Re-evaluates all 52 explicit straight-line program certificates in certificates.json.
  2. Verifies k=0 match with R8 generic counting optimum, R15.1 degree bounds,
     Bell partition bounds, and first full-recovery query budgets t*(r, k).
  3. Exhaustively checks the k=2 quartic affine-reduction lemma for all r^4 monic
     quadratic pairs across r in {5, 7, 11, 13} (46,228 pairs).
  4. Live-runs Method 1 (special-partition linear algebra with exact orbit-coverage
     assertions cov == r!/(r-s)!) on (11,1,4), (13,1,4), and (13,2,4) in W_3 and W_4,
     and checks exact agreement with proof_orbits.json.
  5. Live-runs Method 2 (independent second implementations with different enumeration
     orders):
       - Direct canonical 5-pattern triple x all r^3 fourth quadratics on (11,1,4) & (13,1,4)
       - Independent s=6 omitted-pair incremental-projection proof of M < 13 on (13,2,4)
         for both W_3 and W_4 (with exact 5-prefix orbit-coverage assertions)
       - Direct brute-force normalized enumeration on (5,0,3), (7,0,3), and (5,1,3).
"""
import itertools
import json
import math
import resource
import time
from pathlib import Path

BELL = {1: 1, 2: 2, 3: 5, 4: 15, 5: 52, 6: 203}


def verify_slp_certificate(cell):
    r = cell["r"]
    k = cell["k"]
    t = cell["t"]
    muls = cell["muls"]
    labels = cell["labels"]
    assert isinstance(muls, list) and len(muls) <= k, (r, k, t, len(muls))
    assert isinstance(labels, list) and len(labels) == t, (r, k, t, len(labels))
    n_regs = 2 + len(muls)
    for m_idx, pair in enumerate(muls):
        assert len(pair) == 2
        a_vec, b_vec = pair
        avail = 2 + m_idx
        assert len(a_vec) == avail and len(b_vec) == avail
        assert all(isinstance(c, int) and 0 <= c < r for c in a_vec)
        assert all(isinstance(c, int) and 0 <= c < r for c in b_vec)
    for l_vec in labels:
        assert len(l_vec) == n_regs
        assert all(isinstance(c, int) and 0 <= c < r for c in l_vec)

    pats = set()
    for n in range(r):
        regs = [1, n]
        for a_vec, b_vec in muls:
            va = sum(c * regs[i] for i, c in enumerate(a_vec)) % r
            vb = sum(c * regs[i] for i, c in enumerate(b_vec)) % r
            regs.append((va * vb) % r)
        seen = {}
        nxt = 0
        pat = []
        for l_vec in labels:
            val = sum(c * regs[i] for i, c in enumerate(l_vec)) % r
            cid = seen.get(val)
            if cid is None:
                cid = nxt
                nxt += 1
                seen[val] = cid
            pat.append(cid)
        pats.add(tuple(pat))
    return len(pats)


def verify_quartic_reduction():
    """Verify span{1,n,n^2,(n^2+an+b)(n^2+cn+d)} -> span{1,m,m^2,m^4} under n = m - (a+c)/4."""
    total = 0
    for r in (5, 7, 11, 13):
        inv4 = pow(4, r - 2, r)
        for a in range(r):
            for b in range(r):
                for c in range(r):
                    for d in range(r):
                        shift = ((a + c) * inv4) % r
                        vals = []
                        for m in range(r):
                            n = (m - shift) % r
                            uv = ((n * n + a * n + b) * (n * n + c * n + d)) % r
                            vals.append((uv - pow(m, 4, r)) % r)
                        for m in range(r):
                            d3 = (
                                vals[(m + 3) % r]
                                - 3 * vals[(m + 2) % r]
                                + 3 * vals[(m + 1) % r]
                                - vals[m]
                            ) % r
                            assert d3 == 0, (r, a, b, c, d, m, d3)
                        total += 1
    return total


# ---------------------------------------------------------------------------
# Method 1: Special-partition linear algebra (independent implementation)
# ---------------------------------------------------------------------------
M1_PART_DEF = {
    "Q":  ((0, 1, 2, 3),),
    "T3": ((0, 1, 2), (3,)),
    "T2": ((0, 1, 3), (2,)),
    "T1": ((0, 2, 3), (1,)),
    "T0": ((0,), (1, 2, 3)),
    "P1": ((0, 1), (2, 3)),
    "P2": ((0, 2), (1, 3)),
    "P3": ((0, 3), (1, 2)),
}
M1_NAMES = list(M1_PART_DEF.keys())
M1_D2N = {v: k for k, v in M1_PART_DEF.items()}
M1_EQS = {
    "Q":  ((1, 0, 0), (0, 1, 0), (0, 0, 1)),
    "T3": ((1, 0, 0), (0, 1, 0)),
    "T2": ((1, 0, 0), (0, 0, 1)),
    "T1": ((0, 1, 0), (0, 0, 1)),
    "T0": ((1, -1, 0), (1, 0, -1)),
    "P1": ((1, 0, 0), (0, 1, -1)),
    "P2": ((0, 1, 0), (1, 0, -1)),
    "P3": ((0, 0, 1), (1, -1, 0)),
}


def m1_s4_maps():
    out = []
    for perm in itertools.permutations(range(4)):
        mp = {}
        for nm, pd in M1_PART_DEF.items():
            nb = tuple(sorted(tuple(sorted(perm[i] for i in blk)) for blk in pd))
            mp[nm] = M1_D2N[nb]
        out.append(mp)
    return out


M1_S4 = m1_s4_maps()


def m1_rref_null(rows, ncols, p):
    mat = [row[:] for row in rows]
    m = len(mat)
    pivs = []
    rr = 0
    for c in range(ncols):
        piv = -1
        for i in range(rr, m):
            if mat[i][c]:
                piv = i
                break
        if piv == -1:
            continue
        mat[rr], mat[piv] = mat[piv], mat[rr]
        inv = pow(mat[rr][c], p - 2, p)
        row_r = [(v * inv) % p for v in mat[rr]]
        mat[rr] = row_r
        for i in range(m):
            if i != rr and mat[i][c]:
                fac = mat[i][c]
                row_i = mat[i]
                for j in range(c, ncols):
                    row_i[j] = (row_i[j] - fac * row_r[j]) % p
        pivs.append(c)
        rr += 1
        if rr == m:
            break
    ps = set(pivs)
    basis = []
    for fc in range(ncols):
        if fc in ps:
            continue
        vec = [0] * ncols
        vec[fc] = 1
        for ri, pc in enumerate(pivs):
            vec[pc] = (p - mat[ri][fc]) % p
        basis.append(vec)
    return basis


def m1_count4(r, pow_tab, d, vec):
    c1, c2, c3 = vec[:d], vec[d:2 * d], vec[2 * d:]
    pats = set()
    for n in range(r):
        pv = pow_tab[n]
        v1 = sum(c1[j] * pv[j] for j in range(d)) % r
        v2 = sum(c2[j] * pv[j] for j in range(d)) % r
        v3 = sum(c3[j] * pv[j] for j in range(d)) % r
        b1 = 0 if v1 == 0 else 1
        b2 = 0 if v2 == 0 else (b1 if v2 == v1 else b1 + 1)
        b3 = 0 if v3 == 0 else (b1 if v3 == v1 else (b2 if v3 == v2 else (b2 if b2 > b1 else b1) + 1))
        pats.add((b1, b2, b3))
    return len(pats)


def m1_prove_t4(r, exps, s, aut_mode):
    d = len(exps)
    ncols = 3 * d
    pow_tab = [[pow(n, e, r) for e in exps] for n in range(r)]
    eq_tab = {}
    for nm, eqs in M1_EQS.items():
        for x in range(r):
            pv = pow_tab[x]
            rlist = []
            for c1, c2, c3 in eqs:
                row = [0] * ncols
                if c1:
                    c1m = c1 % r
                    for j in range(d):
                        row[j] = (c1m * pv[j]) % r
                if c2:
                    c2m = c2 % r
                    for j in range(d):
                        row[d + j] = (c2m * pv[j]) % r
                if c3:
                    c3m = c3 % r
                    for j in range(d):
                        row[2 * d + j] = (c3m * pv[j]) % r
                rlist.append(row)
            eq_tab[(nm, x)] = rlist

    seen = set()
    orbits = []
    for sub in itertools.combinations(M1_NAMES, s):
        fsub = frozenset(sub)
        if fsub in seen:
            continue
        for mp in M1_S4:
            seen.add(frozenset(mp[x] for x in sub))
        stab = sorted(
            set(
                tuple(sub.index(mp[x]) for x in sub)
                for mp in M1_S4
                if frozenset(mp[x] for x in sub) == fsub
            )
        )
        orbits.append((sub, stab))

    expected_cov = math.perm(r, s)
    total_sys = 0
    total_sols = 0
    best_all = 0
    per_orbit = []

    for sub, stab in orbits:
        reps = []
        if aut_mode == "aff":
            for rest in itertools.permutations(range(2, r), s - 2):
                xs = (0, 1) + rest
                ok = True
                for perm in stab:
                    y0, y1 = xs[perm[0]], xs[perm[1]]
                    inv = pow((y1 - y0) % r, r - 2, r)
                    mapped = tuple(((xs[perm[k]] - y0) * inv) % r for k in range(s))
                    if mapped < xs:
                        ok = False
                        break
                if ok:
                    reps.append(xs)
            cov = 0
            for xs in reps:
                st_sz = 0
                for perm in stab:
                    y0, y1 = xs[perm[0]], xs[perm[1]]
                    a = ((xs[1] - xs[0]) * pow((y1 - y0) % r, r - 2, r)) % r
                    b = (xs[0] - a * y0) % r
                    if all((a * xs[perm[k]] + b) % r == xs[k] for k in range(s)):
                        st_sz += 1
                cov += (len(stab) * r * (r - 1)) // st_sz
        else:
            for z in range(s):
                non_z = [i for i in range(s) if i != z]
                fnz, onz = non_z[0], non_z[1:]
                for rest in itertools.permutations(range(2, r), len(onz)):
                    xl = [0] * s
                    xl[z] = 0
                    xl[fnz] = 1
                    for pos, val in zip(onz, rest):
                        xl[pos] = val
                    xs = tuple(xl)
                    ok = True
                    for perm in stab:
                        ys = [xs[perm[k]] for k in range(s)]
                        fv = next(v for v in ys if v != 0)
                        inv = pow(fv, r - 2, r)
                        mapped = tuple((v * inv) % r for v in ys)
                        if mapped < xs:
                            ok = False
                            break
                    if ok:
                        reps.append(xs)
            for rest in itertools.permutations(range(2, r), s - 1):
                xs = (1,) + rest
                ok = True
                for perm in stab:
                    ys = [xs[perm[k]] for k in range(s)]
                    inv = pow(ys[0], r - 2, r)
                    mapped = tuple((v * inv) % r for v in ys)
                    if mapped < xs:
                        ok = False
                        break
                if ok:
                    reps.append(xs)
            cov = 0
            for xs in reps:
                st_sz = 0
                for perm in stab:
                    ys = [xs[perm[k]] for k in range(s)]
                    idx = next(k for k in range(s) if xs[k] != 0)
                    if ys[idx] == 0:
                        continue
                    a = (xs[idx] * pow(ys[idx], r - 2, r)) % r
                    if all((a * ys[k]) % r == xs[k] for k in range(s)):
                        st_sz += 1
                cov += (len(stab) * (r - 1)) // st_sz

        assert cov == expected_cov, (r, exps, s, sub, cov, expected_cov)
        orb_best = 0
        orb_sols = 0
        for xs in reps:
            rows = []
            for nm, x in zip(sub, xs):
                rows.extend(eq_tab[(nm, x)])
            basis = m1_rref_null(rows, ncols, r)
            nd = len(basis)
            for lead in range(nd):
                for tail in itertools.product(range(r), repeat=nd - 1 - lead):
                    coeffs = [0] * lead + [1] + list(tail)
                    vec = [0] * ncols
                    for ci, bv in zip(coeffs, basis):
                        if ci:
                            for j in range(ncols):
                                vec[j] = (vec[j] + ci * bv[j]) % r
                    orb_sols += 1
                    m = m1_count4(r, pow_tab, d, vec)
                    if m > orb_best:
                        orb_best = m
        total_sys += len(reps)
        total_sols += orb_sols
        if orb_best > best_all:
            best_all = orb_best
        per_orbit.append((list(sub), len(reps), orb_sols, orb_best))

    return {
        "total_systems": total_sys,
        "total_projective_sols": total_sols,
        "best_M": best_all,
        "per_orbit": per_orbit,
    }


# ---------------------------------------------------------------------------
# Method 2a: Direct canonical 5-pattern triple x all r^3 fourth quadratics
#            (completely different algorithm and enumeration order from M1)
# ---------------------------------------------------------------------------
def m2_direct_k1_t4(r):
    ns = list(range(r))
    f1_vals = [(n * (n - 1)) % r for n in ns]
    n2 = [(n * n) % r for n in ns]

    triples = []
    for x2 in range(2, r):
        for c in range(1, r):
            f2_vals = [(c * n * (n - x2)) % r for n in ns]
            p3_code = [0] * r
            pats3 = set()
            for n in ns:
                v1, v2 = f1_vals[n], f2_vals[n]
                if v1 == 0 and v2 == 0:
                    code = 0
                elif v1 == 0:
                    code = 1
                elif v2 == 0:
                    code = 2
                elif v1 == v2:
                    code = 3
                else:
                    code = 4
                p3_code[n] = code
                pats3.add(code)
            if len(pats3) == 5:
                triples.append((x2, c, f2_vals, p3_code))

    all_q = [
        [(a0 + a1 * n + a2 * n2[n]) % r for n in ns]
        for a0 in range(r)
        for a1 in range(r)
        for a2 in range(r)
    ]

    best = 0
    for _x2, _c, f2_vals, p3_code in triples:
        for qv in all_q:
            mask = 0
            for n in ns:
                v3 = qv[n]
                if v3 == 0:
                    mc = 0
                elif v3 == f1_vals[n]:
                    mc = 1
                elif v3 == f2_vals[n]:
                    mc = 2
                else:
                    mc = 3
                mask |= 1 << (p3_code[n] * 4 + mc)
            cnt = mask.bit_count()
            if cnt > best:
                best = cnt
    return len(triples), len(triples) * len(all_q), best


# ---------------------------------------------------------------------------
# Method 2b: Independent s=6 omitted-pair incremental-projection proof of
#            M < 13 for (r=13, k=2, t=4) in W_3 and W_4
# ---------------------------------------------------------------------------
def m2_s6_impossibility_r13(exps, aut_mode):
    r = 13
    d = len(exps)
    ncols = 3 * d
    pow_tab = [[pow(n, e, r) for e in exps] for n in range(r)]
    eq_tab = {}
    for nm, eqs in M1_EQS.items():
        for x in range(r):
            pv = pow_tab[x]
            rlist = []
            for c1, c2, c3 in eqs:
                row = [0] * ncols
                if c1:
                    c1m = c1 % r
                    for j in range(d):
                        row[j] = (c1m * pv[j]) % r
                if c2:
                    c2m = c2 % r
                    for j in range(d):
                        row[d + j] = (c2m * pv[j]) % r
                if c3:
                    c3m = c3 % r
                    for j in range(d):
                        row[2 * d + j] = (c3m * pv[j]) % r
                rlist.append(row)
            eq_tab[(nm, x)] = rlist

    # Enumerate 6-subsets by their 2 omitted special partitions (5 S_4-orbits, 28 pairs)
    seen_om = set()
    orbits6 = []
    for om in itertools.combinations(M1_NAMES, 2):
        fom = frozenset(om)
        if fom in seen_om:
            continue
        for mp in M1_S4:
            seen_om.add(frozenset(mp[x] for x in om))
        sub = tuple(x for x in M1_NAMES if x not in fom)
        stab = sorted(
            set(
                tuple(sub.index(mp[x]) for x in sub)
                for mp in M1_S4
                if frozenset(mp[x] for x in om) == fom
            )
        )
        orbits6.append((om, sub, stab))
    assert len(seen_om) == 28 and len(orbits6) == 5

    expected_5cov = math.perm(r, 5)
    total_prefixes = 0
    total_6sols = 0
    best_m = 0

    for _om, sub, stab in orbits6:
        best_last = max(range(6), key=lambda idx: sum(1 for p in stab if p[idx] == idx))
        order = [i for i in range(6) if i != best_last] + [best_last]
        sub_ord = tuple(sub[i] for i in order)
        inv_ord = {old: new for new, old in enumerate(order)}
        stab5 = sorted(
            set(
                tuple(inv_ord[p[order[k]]] for k in range(5))
                for p in stab
                if p[best_last] == best_last
            )
        )
        p5_nm = sub_ord[5]
        prefixes = []

        if aut_mode == "aff":
            for rest in itertools.permutations(range(2, r), 3):
                xs5 = (0, 1) + rest
                ok = True
                for perm in stab5:
                    y0, y1 = xs5[perm[0]], xs5[perm[1]]
                    inv = pow((y1 - y0) % r, r - 2, r)
                    mp = tuple(((xs5[perm[k]] - y0) * inv) % r for k in range(5))
                    if mp < xs5:
                        ok = False
                        break
                if ok:
                    prefixes.append(xs5)
            cov = 0
            for xs5 in prefixes:
                st_sz = 0
                for perm in stab5:
                    y0, y1 = xs5[perm[0]], xs5[perm[1]]
                    a = ((xs5[1] - xs5[0]) * pow((y1 - y0) % r, r - 2, r)) % r
                    b = (xs5[0] - a * y0) % r
                    if all((a * xs5[perm[k]] + b) % r == xs5[k] for k in range(5)):
                        st_sz += 1
                cov += (len(stab5) * r * (r - 1)) // st_sz
        else:
            for z in range(5):
                non_z = [i for i in range(5) if i != z]
                fnz, onz = non_z[0], non_z[1:]
                for rest in itertools.permutations(range(2, r), 3):
                    xl = [0] * 5
                    xl[z] = 0
                    xl[fnz] = 1
                    for pos, val in zip(onz, rest):
                        xl[pos] = val
                    xs5 = tuple(xl)
                    ok = True
                    for perm in stab5:
                        ys = [xs5[perm[k]] for k in range(5)]
                        fv = next(v for v in ys if v != 0)
                        inv = pow(fv, r - 2, r)
                        mp = tuple((v * inv) % r for v in ys)
                        if mp < xs5:
                            ok = False
                            break
                    if ok:
                        prefixes.append(xs5)
            for rest in itertools.permutations(range(2, r), 4):
                xs5 = (1,) + rest
                ok = True
                for perm in stab5:
                    ys = [xs5[perm[k]] for k in range(5)]
                    inv = pow(ys[0], r - 2, r)
                    mp = tuple((v * inv) % r for v in ys)
                    if mp < xs5:
                        ok = False
                        break
                if ok:
                    prefixes.append(xs5)
            cov = 0
            for xs5 in prefixes:
                st_sz = 0
                for perm in stab5:
                    ys = [xs5[perm[k]] for k in range(5)]
                    idx = next(k for k in range(5) if xs5[k] != 0)
                    if ys[idx] == 0:
                        continue
                    a = (xs5[idx] * pow(ys[idx], r - 2, r)) % r
                    if all((a * ys[k]) % r == xs5[k] for k in range(5)):
                        st_sz += 1
                cov += (len(stab5) * (r - 1)) // st_sz

        assert cov == expected_5cov, (exps, sub_ord, cov, expected_5cov)

        for xs5 in prefixes:
            total_prefixes += 1
            rows5 = []
            for nm, x in zip(sub_ord[:5], xs5):
                rows5.extend(eq_tab[(nm, x)])
            basis = m1_rref_null(rows5, ncols, r)
            nd = len(basis)
            if nd == 0:
                continue
            used = set(xs5)
            for x5 in range(r):
                if x5 in used:
                    continue
                eqs6 = eq_tab[(p5_nm, x5)]
                proj = [
                    [sum(row[j] * bv[j] for j in range(ncols)) % r for bv in basis]
                    for row in eqs6
                ]
                cbasis = m1_rref_null(proj, nd, r)
                cnd = len(cbasis)
                if cnd == 0:
                    continue
                for lead in range(cnd):
                    for tail in itertools.product(range(r), repeat=cnd - 1 - lead):
                        cc = [0] * lead + [1] + list(tail)
                        bcoeffs = [0] * nd
                        for ci, cb in zip(cc, cbasis):
                            if ci:
                                for u in range(nd):
                                    bcoeffs[u] = (bcoeffs[u] + ci * cb[u]) % r
                        vec = [0] * ncols
                        for bi, bv in zip(bcoeffs, basis):
                            if bi:
                                for j in range(ncols):
                                    vec[j] = (vec[j] + bi * bv[j]) % r
                        total_6sols += 1
                        m = m1_count4(r, pow_tab, d, vec)
                        if m > best_m:
                            best_m = m

    return total_prefixes, total_6sols, best_m


# ---------------------------------------------------------------------------
# Method 2c: Direct normalized brute-force enumeration on small t=3 cells
# ---------------------------------------------------------------------------
def m2_direct_t3(r, deg):
    """Enumerate all normalized (0, f1, f2) in span{1,..,n^deg} with leading coeff of f1 in {0,1}."""
    pow_tab = [[pow(n, e, r) for e in range(deg + 1)] for n in range(r)]
    # WLOG f0 = 0, and f1 != 0 has its first nonzero coeff equal to 1 (global label scaling)
    f1_list = []
    for lead in range(deg + 1):
        for tail in itertools.product(range(r), repeat=deg - lead):
            f1_list.append((0,) * lead + (1,) + tail)
    f2_list = list(itertools.product(range(r), repeat=deg + 1))
    best = 0
    for c1 in f1_list:
        v1s = [sum(c1[j] * pow_tab[n][j] for j in range(deg + 1)) % r for n in range(r)]
        for c2 in f2_list:
            mask = 0
            for n in range(r):
                v1 = v1s[n]
                v2 = sum(c2[j] * pow_tab[n][j] for j in range(deg + 1)) % r
                if v1 == 0 and v2 == 0:
                    code = 0
                elif v1 == 0:
                    code = 1
                elif v2 == 0:
                    code = 2
                elif v1 == v2:
                    code = 3
                else:
                    code = 4
                mask |= 1 << code
            cnt = mask.bit_count()
            if cnt > best:
                best = cnt
    return len(f1_list) * len(f2_list), best


def main():
    t0 = time.time()
    here = Path(__file__).resolve().parent
    cert_data = json.loads((here / "certificates.json").read_text())
    orb_data = json.loads((here / "proof_orbits.json").read_text())
    cells = cert_data["cells"]

    # 1. Verify all 52 certificates and table completeness
    assert len(cells) == 52, len(cells)
    expected_first_t = {
        (5, 0): 4,  (5, 1): 3,  (5, 2): 3,
        (7, 0): 4,  (7, 1): 4,  (7, 2): 4,
        (11, 0): 5, (11, 1): 5, (11, 2): 4,
        (13, 0): 6, (13, 1): 5, (13, 2): 5,
    }
    seen_keys = set()
    tight_r15 = 0
    nontight_r15 = 0
    nontight_comb = 0
    k0_checked = 0

    for cell in cells:
        r, k, t = cell["r"], cell["k"], cell["t"]
        seen_keys.add((r, k, t))
        got = verify_slp_certificate(cell)
        assert got == cell["opt_num"], (r, k, t, got, cell["opt_num"])
        r15_ub = min(r, (2 ** k) * math.comb(t, 2) + 1)
        bell_ub = min(r, BELL[t])
        comb_ub = min(r15_ub, bell_ub)
        assert cell["r15_1_ub"] == r15_ub
        assert cell["bell_ub"] == bell_ub
        assert cell["combined_ub"] == comb_ub
        assert cell["tight_r15_1"] == (got == r15_ub)
        assert cell["tight_combined"] == (got == comb_ub)
        if cell["tight_r15_1"]:
            tight_r15 += 1
        else:
            nontight_r15 += 1
        if not cell["tight_combined"]:
            nontight_comb += 1
        if k == 0:
            assert got == r15_ub
            k0_checked += 1
        if t == expected_first_t[(r, k)]:
            assert got == r
        else:
            assert got < r

    # Verify contiguous coverage t = 1 .. t*(r, k) with zero gaps or caps
    for (r, k), t_star in expected_first_t.items():
        for t in range(1, t_star + 1):
            assert (r, k, t) in seen_keys
    assert len(seen_keys) == 52 and k0_checked == 19
    assert tight_r15 == 35 and nontight_r15 == 17 and nontight_comb == 3

    # 2. Verify k=2 quartic affine-reduction lemma exhaustively
    quartic_pairs = verify_quartic_reduction()
    assert quartic_pairs == 5**4 + 7**4 + 11**4 + 13**4

    # 3. Live Method 1 special-partition proofs + exact agreement with proof_orbits.json
    m1_11_1 = m1_prove_t4(11, [0, 1, 2], 4, "aff")
    m1_13_1 = m1_prove_t4(13, [0, 1, 2], 4, "aff")
    m1_13_2_w3 = m1_prove_t4(13, [0, 1, 2, 3], 5, "aff")
    m1_13_2_w4 = m1_prove_t4(13, [0, 1, 2, 4], 5, "mul")

    for key, res in (
        ("r11_k1_t4", m1_11_1),
        ("r13_k1_t4", m1_13_1),
        ("r13_k2_t4_W3", m1_13_2_w3),
        ("r13_k2_t4_W4", m1_13_2_w4),
    ):
        stored = orb_data[key]
        assert res["total_systems"] == stored["total_systems"]
        assert res["total_projective_sols"] == stored["total_projective_sols"]
        assert res["best_M"] == stored["best_M"]
        for (sub, nsys, nsol, bm), st_orb in zip(res["per_orbit"], stored["orbits"]):
            assert sub == st_orb["subset"]
            assert nsys == st_orb["systems"]
            assert nsol == st_orb["projective_sols"]
            assert bm == st_orb["best_M"]

    assert m1_11_1["best_M"] == 8  # < 11 => opt(11,1,4) = 10/11
    assert m1_13_1["best_M"] == 8  # < 13 => opt(13,1,4) = 10/13
    assert m1_13_2_w3["best_M"] == 11  # W_3 max = 11/13
    assert m1_13_2_w4["best_M"] == 12  # W_4 max = 12/13, 13/13 impossible!

    # 4. Live Method 2 independent cross-checks (different algorithms & enumeration orders)
    tr11, ev11, m2_11_1 = m2_direct_k1_t4(11)
    tr13, ev13, m2_13_1 = m2_direct_k1_t4(13)
    assert tr11 == 72 and m2_11_1 == 8
    assert tr13 == 110 and m2_13_1 == 8

    p_w3, s_w3, m2_s6_w3 = m2_s6_impossibility_r13([0, 1, 2, 3], "aff")
    p_w4, s_w4, m2_s6_w4 = m2_s6_impossibility_r13([0, 1, 2, 4], "mul")
    assert m2_s6_w3 < 13 and m2_s6_w4 < 13

    _, m2_5_0_3 = m2_direct_t3(5, 1)
    _, m2_7_0_3 = m2_direct_t3(7, 1)
    _, m2_5_1_3 = m2_direct_t3(5, 2)
    assert m2_5_0_3 == 4 and m2_7_0_3 == 4 and m2_5_1_3 == 5

    elapsed = round(time.time() - t0, 3)
    rss_kb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    # On macOS ru_maxrss is in bytes; on Linux it is in KB.
    rss_mb = round(rss_kb / (1024 * 1024) if rss_kb > 10**7 else rss_kb / 1024, 2)

    result = {
        "ok": True,
        "exact_cells": len(cells),
        "capped_cells": 0,
        "unresolved_cells": 0,
        "k0_r8_matches": k0_checked,
        "r15_1_tight_cells": tight_r15,
        "r15_1_nontight_cells": nontight_r15,
        "combined_nontight_cells": nontight_comb,
        "quartic_reduction_pairs_verified": quartic_pairs,
        "m1_r11_k1_t4_s4_max": m1_11_1["best_M"],
        "m1_r13_k1_t4_s4_max": m1_13_1["best_M"],
        "m1_r13_k2_t4_w3_max": m1_13_2_w3["best_M"],
        "m1_r13_k2_t4_w4_max": m1_13_2_w4["best_M"],
        "m2_r11_k1_t4_p5_max": m2_11_1,
        "m2_r13_k1_t4_p5_max": m2_13_1,
        "m2_r13_k2_t4_s6_w3_max": m2_s6_w3,
        "m2_r13_k2_t4_s6_w4_max": m2_s6_w4,
        "m2_small_cells": {"r5_k0_t3": m2_5_0_3, "r7_k0_t3": m2_7_0_3, "r5_k1_t3": m2_5_1_3},
        "seconds": elapsed,
        "seconds_lt_120": elapsed < 120.0,
        "rss_mb_lt_512": rss_mb < 512.0,
    }
    print("ECDLP_RESULT_JSON: " + json.dumps(result, sort_keys=True))


if __name__ == "__main__":
    main()
