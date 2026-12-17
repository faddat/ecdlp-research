#!/usr/bin/env python3
"""
Exact solver and certificate generator for T-1009 (R15.2):
Non-adaptive generic algorithms over Z_r (r in {5, 7, 11, 13}) with at most
k in {0, 1, 2} multiplication-oracle calls and t output labels.

Produces:
  - certificates.json : explicit straight-line program certificates for all 52 cells
                        (t = 1 .. t*(r, k), zero capped/unresolved cells)
  - proof_orbits.json : full per-orbit exhaustive proof breakdown for all t = 4
                        non-full cells: (11,1,4), (13,1,4), (13,2,4) in W_3 and W_4.
"""
import itertools
import json
import math
import random
import time
from pathlib import Path

BELL = {1: 1, 2: 2, 3: 5, 4: 15, 5: 52, 6: 203}

# The 8 special set partitions of {0, 1, 2, 3} (out of B_4 = 15).
# With f_0 = 0, each special partition at x imposes >= 2 linear equations on (f_1, f_2, f_3).
PART_DEF = {
    "Q":  ((0, 1, 2, 3),),
    "T3": ((0, 1, 2), (3,)),
    "T2": ((0, 1, 3), (2,)),
    "T1": ((0, 2, 3), (1,)),
    "T0": ((0,), (1, 2, 3)),
    "P1": ((0, 1), (2, 3)),
    "P2": ((0, 2), (1, 3)),
    "P3": ((0, 3), (1, 2)),
}
SPEC_NAMES = list(PART_DEF.keys())
DEF_TO_NAME = {v: k for k, v in PART_DEF.items()}

SPECIAL_EQS = {
    "Q":  ((1, 0, 0), (0, 1, 0), (0, 0, 1)),
    "T3": ((1, 0, 0), (0, 1, 0)),
    "T2": ((1, 0, 0), (0, 0, 1)),
    "T1": ((0, 1, 0), (0, 0, 1)),
    "T0": ((1, -1, 0), (1, 0, -1)),
    "P1": ((1, 0, 0), (0, 1, -1)),
    "P2": ((0, 1, 0), (1, 0, -1)),
    "P3": ((0, 0, 1), (1, -1, 0)),
}


def build_s4_maps():
    maps = []
    for perm in itertools.permutations(range(4)):
        mp = {}
        for name, pdef in PART_DEF.items():
            nb = tuple(sorted(tuple(sorted(perm[i] for i in blk)) for blk in pdef))
            mp[name] = DEF_TO_NAME[nb]
        maps.append(mp)
    return maps


S4_MAPS = build_s4_maps()


def get_subset_orbits(s):
    """Exact S_4-orbits of s-element subsets of the 8 special partitions."""
    seen = set()
    orbits = []
    for sub in itertools.combinations(SPEC_NAMES, s):
        fsub = frozenset(sub)
        if fsub in seen:
            continue
        for mp in S4_MAPS:
            seen.add(frozenset(mp[x] for x in sub))
        stab = sorted(
            set(
                tuple(sub.index(mp[x]) for x in sub)
                for mp in S4_MAPS
                if frozenset(mp[x] for x in sub) == fsub
            )
        )
        orbits.append((sub, stab))
    return orbits


def eval_slp_patterns(r, muls, labels):
    """Evaluate a straight-line program on every n in Z_r and count distinct patterns."""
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
            idx = seen.get(val)
            if idx is None:
                idx = nxt
                nxt += 1
                seen[val] = idx
            pat.append(idx)
        pats.add(tuple(pat))
    return len(pats)


def rref_nullspace(rows, ncols, p):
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


def count_patterns_4(r, pow_table, d, vec):
    c1 = vec[0:d]
    c2 = vec[d:2 * d]
    c3 = vec[2 * d:3 * d]
    pats = set()
    for n in range(r):
        pv = pow_table[n]
        v1 = sum(c1[j] * pv[j] for j in range(d)) % r
        v2 = sum(c2[j] * pv[j] for j in range(d)) % r
        v3 = sum(c3[j] * pv[j] for j in range(d)) % r
        b1 = 0 if v1 == 0 else 1
        b2 = 0 if v2 == 0 else (b1 if v2 == v1 else b1 + 1)
        b3 = 0 if v3 == 0 else (b1 if v3 == v1 else (b2 if v3 == v2 else (b2 if b2 > b1 else b1) + 1))
        pats.add((b1, b2, b3))
    return len(pats)


def prove_special_partitions_t4(r, exps, s, aut_mode):
    """
    Exhaustively enumerate all s-tuples of distinct points in F_r assigned to s
    special partitions modulo S_4 x Aut(W), verify exact orbit coverage
    cov == r!/(r-s)! on every orbit, solve every resulting linear system over F_r,
    and evaluate every projective solution.
    """
    t0 = time.time()
    d = len(exps)
    ncols = 3 * d
    pow_table = [[pow(n, e, r) for e in exps] for n in range(r)]
    eq_tab = {}
    for nm, eqs in SPECIAL_EQS.items():
        for x in range(r):
            pv = pow_table[x]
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

    total_ordered = math.perm(r, s)
    orbits = get_subset_orbits(s)
    orbit_records = []
    overall_best = 0
    overall_witness = None
    total_systems = 0
    total_sols = 0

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
        elif aut_mode == "mul":
            # Case A: 0 in xs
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
            # Case B: 0 not in xs -> WLOG xs[0] = 1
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
        else:
            raise ValueError(aut_mode)

        assert cov == total_ordered, (r, exps, s, sub, cov, total_ordered)

        orb_best = 0
        orb_max_nd = 0
        orb_sols = 0
        orb_wit = None
        for xs in reps:
            rows = []
            for nm, x in zip(sub, xs):
                rows.extend(eq_tab[(nm, x)])
            basis = rref_nullspace(rows, ncols, r)
            nd = len(basis)
            if nd > orb_max_nd:
                orb_max_nd = nd
            for lead in range(nd):
                for tail in itertools.product(range(r), repeat=nd - 1 - lead):
                    coeffs = [0] * lead + [1] + list(tail)
                    vec = [0] * ncols
                    for ci, bv in zip(coeffs, basis):
                        if ci:
                            for j in range(ncols):
                                vec[j] = (vec[j] + ci * bv[j]) % r
                    orb_sols += 1
                    m = count_patterns_4(r, pow_table, d, vec)
                    if m > orb_best:
                        orb_best = m
                        orb_wit = {"xs": list(xs), "vec": vec[:]}
        total_systems += len(reps)
        total_sols += orb_sols
        if orb_best > overall_best:
            overall_best = orb_best
            overall_witness = orb_wit
        orbit_records.append(
            {
                "subset": list(sub),
                "stab_order": len(stab),
                "systems": len(reps),
                "coverage": cov,
                "expected_coverage": total_ordered,
                "max_null_dim": orb_max_nd,
                "projective_sols": orb_sols,
                "best_M": orb_best,
                "witness": orb_wit,
            }
        )

    return {
        "r": r,
        "exps": exps,
        "s": s,
        "aut_mode": aut_mode,
        "orbits_count": len(orbit_records),
        "total_systems": total_systems,
        "total_projective_sols": total_sols,
        "best_M": overall_best,
        "witness": overall_witness,
        "seconds": round(time.time() - t0, 3),
        "orbits": orbit_records,
    }


def find_certificate(r, k, t, target_m, rng, prefer_w4=False):
    """Construct an explicit straight-line program certificate achieving target_m."""
    if k == 0:
        muls = []
        d = 2
        if t == 1:
            labels = [[0, 0]]
        elif t == 2:
            labels = [[0, 0], [0, 1]]
        else:
            labels = None
            for _ in range(100000):
                cand = [[0, 0], [0, 1]] + [[rng.randrange(r), rng.randrange(r)] for _ in range(t - 2)]
                if eval_slp_patterns(r, muls, cand) == target_m:
                    labels = cand
                    break
            assert labels is not None, (r, k, t, target_m)
        return muls, labels, "W1=span{1,n}"

    if k == 1:
        muls = [[[0, 1], [0, 1]]]  # R[2] = n * n = n^2
        if t == 1:
            labels = [[0, 0, 0]]
        elif t == 2:
            labels = [[0, 0, 0], [0, 1, 0]]
        elif t == 3:
            # Explicit universal Bell-3 family for all prime r >= 5:
            # f0 = 0, f1 = n^2 - n, f2 = 2n^2 - 4n (attains all 5 partitions)
            labels = [[0, 0, 0], [0, r - 1, 1], [0, (r - 4) % r, 2]]
            assert eval_slp_patterns(r, muls, labels) == 5
        else:
            labels = None
            for _ in range(200000):
                cand = [[0, 0, 0]] + [[rng.randrange(r) for _ in range(3)] for _ in range(t - 1)]
                if eval_slp_patterns(r, muls, cand) == target_m:
                    labels = cand
                    break
            assert labels is not None, (r, k, t, target_m)
        return muls, labels, "W2=span{1,n,n^2}"

    if k == 2:
        if t <= 3 or (r == 7 and t == 4) or (r == 13 and t == 5):
            # Can use 1 multiplication (<= 2) or 2 multiplications; we use an explicit
            # k=2 SLP (with <= 2 muls; using 1 mul is strictly allowed by "at most k").
            # To keep the basis uniform we reuse the W2 certificate (len(muls)=1 <= 2).
            muls, labels, sub = find_certificate(r, 1, t, target_m, rng)
            return muls, labels, sub + " (uses 1<=2 muls)"
        if r == 11 and t == 4 and target_m == 11:
            # Explicit W_3 certificate (n^2, n^3):
            muls = [[[0, 1], [0, 1]], [[0, 1, 0], [0, 0, 1]]]
            labels = [[0, 0, 0, 0], [0, 2, 4, 5], [0, 9, 10, 1], [0, 3, 4, 2]]
            assert eval_slp_patterns(r, muls, labels) == 11
            return muls, labels, "W3=span{1,n,n^2,n^3}"
        if r == 13 and t == 4 and target_m == 12:
            # Explicit W_4 certificate (n^2, n^4):
            muls = [[[0, 1], [0, 1]], [[0, 0, 1], [0, 0, 1]]]
            labels = [[0, 0, 0, 0], [0, 4, 4, 5], [0, 1, 0, 12], [3, 8, 1, 1]]
            assert eval_slp_patterns(r, muls, labels) == 12
            return muls, labels, "W4=span{1,n,n^2,n^4}"
        raise ValueError((r, k, t, target_m))


def main():
    out_dir = Path(__file__).resolve().parent
    rng = random.Random(20261217)

    # Exact exhaustive special-partition proofs for all t=4 non-full cells
    proofs = {}
    print("Running exact special-partition proofs...", flush=True)
    proofs["r11_k1_t4"] = prove_special_partitions_t4(11, [0, 1, 2], 4, "aff")
    print(f"  r11_k1_t4: best_s>=4={proofs['r11_k1_t4']['best_M']}/11 ({proofs['r11_k1_t4']['seconds']}s)")
    proofs["r13_k1_t4"] = prove_special_partitions_t4(13, [0, 1, 2], 4, "aff")
    print(f"  r13_k1_t4: best_s>=4={proofs['r13_k1_t4']['best_M']}/13 ({proofs['r13_k1_t4']['seconds']}s)")
    proofs["r13_k2_t4_W3"] = prove_special_partitions_t4(13, [0, 1, 2, 3], 5, "aff")
    print(f"  r13_k2_t4_W3: best_s>=5={proofs['r13_k2_t4_W3']['best_M']}/13 ({proofs['r13_k2_t4_W3']['seconds']}s)")
    proofs["r13_k2_t4_W4"] = prove_special_partitions_t4(13, [0, 1, 2, 4], 5, "mul")
    print(f"  r13_k2_t4_W4: best_s>=5={proofs['r13_k2_t4_W4']['best_M']}/13 ({proofs['r13_k2_t4_W4']['seconds']}s)")

    assert proofs["r11_k1_t4"]["best_M"] < 11
    assert proofs["r13_k1_t4"]["best_M"] < 13
    assert proofs["r13_k2_t4_W3"]["best_M"] == 11
    assert proofs["r13_k2_t4_W4"]["best_M"] == 12

    # Exact optimal table (all 52 cells up to first t reaching success = 1)
    EXACT_TABLE = {
        (5, 0):  [1, 2, 4, 5],
        (5, 1):  [1, 2, 5],
        (5, 2):  [1, 2, 5],
        (7, 0):  [1, 2, 4, 7],
        (7, 1):  [1, 2, 5, 7],
        (7, 2):  [1, 2, 5, 7],
        (11, 0): [1, 2, 4, 7, 11],
        (11, 1): [1, 2, 5, 10, 11],
        (11, 2): [1, 2, 5, 11],
        (13, 0): [1, 2, 4, 7, 11, 13],
        (13, 1): [1, 2, 5, 10, 13],
        (13, 2): [1, 2, 5, 12, 13],
    }

    cells = []
    for r in [5, 7, 11, 13]:
        for k in [0, 1, 2]:
            opt_list = EXACT_TABLE[(r, k)]
            for idx, opt_m in enumerate(opt_list):
                t = idx + 1
                muls, labels, subspace = find_certificate(r, k, t, opt_m, rng)
                got = eval_slp_patterns(r, muls, labels)
                assert got == opt_m, (r, k, t, got, opt_m)
                r15_1_ub = min(r, (2 ** k) * math.comb(t, 2) + 1)
                bell_ub = min(r, BELL[t])
                comb_ub = min(r15_1_ub, bell_ub)
                if opt_m == r:
                    ub_proof = "full_recovery_r"
                elif k == 0:
                    ub_proof = "affine_counting_C(t,2)+1"
                elif opt_m == bell_ub:
                    ub_proof = f"bell_partition_B_{t}={BELL[t]}"
                else:
                    ub_proof = "exhaustive_special_partition_linear_algebra"
                cells.append(
                    {
                        "r": r,
                        "k": k,
                        "t": t,
                        "opt_num": opt_m,
                        "opt_den": r,
                        "opt_str": f"{opt_m}/{r}",
                        "r15_1_ub": r15_1_ub,
                        "bell_ub": bell_ub,
                        "combined_ub": comb_ub,
                        "tight_r15_1": opt_m == r15_1_ub,
                        "tight_combined": opt_m == comb_ub,
                        "ub_proof": ub_proof,
                        "subspace": subspace,
                        "muls": muls,
                        "labels": labels,
                    }
                )

    (out_dir / "certificates.json").write_text(json.dumps({"cells": cells}, indent=2))
    (out_dir / "proof_orbits.json").write_text(json.dumps(proofs, indent=2))

    tight_r15 = sum(1 for c in cells if c["tight_r15_1"])
    nontight_r15 = len(cells) - tight_r15
    nontight_comb = [c for c in cells if not c["tight_combined"]]
    print(f"Wrote {len(cells)} certificates: R15.1 tight={tight_r15}, non-tight={nontight_r15}")
    print("Strictly below combined min(r, B_t, 2^k C(t,2)+1):")
    for c in nontight_comb:
        print(f"  (r={c['r']}, k={c['k']}, t={c['t']}): opt={c['opt_str']} vs combined_ub={c['combined_ub']}/{c['r']}")


if __name__ == "__main__":
    main()
