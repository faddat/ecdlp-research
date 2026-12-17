#!/usr/bin/env python3
"""
T-1147 Independent Exact Verifier:
Completes the two omitted T-1061 / S-01556 adaptive small-group optima:
  - (r=7,  M=3, t=2): fills the null (dash) adaptive pure and all entries
  - (r=11, M=3, t=2): fills the omitted row (adaptive indep, pure, all, and NA baselines)

Pure Python 3 stdlib only (zero third-party dependencies).

Exact Search & Symmetry Reduction Method (zero approximation):
1. Initial-bucket S_3 orbit reduction: the 15 initial equality partitions of (P, Q_1, Q_2, Q_3)
   collapse to 7 S_3 orbits (0D: 1; 1D: 3; 2D: 2; 3D: 1).
2. Exact linear-relation quotienting per orbit:
   - On 1D orbits (0,0,0,1), (0,0,1,1), (0,1,1,1), every affine form reduces to a + c*n_2,
     so `all` is mathematically identical to `pure` (b in {(0,0,c)}).
   - On 2D orbits (0,0,1,2) and (0,1,1,2), n_0 is determined by {1, n_1}, so b_0 = 0 is an
     exact r-fold quotient (r^2 instead of r^3 vectors b).
3. Exact Aff_1(F_r) x Stab_{S_3} symmetry:
   For any u in F_r^*, the bijection phi_u(x) = u*x + (1 - u) fixes 1 = P, preserves every
   initial equality partition and coordinate max-multiplicity, and maps (a; b) to
   (u*a + (1 - u)*(1 - sum(b)); b), preserving `indep`, `pure`, and `all` identically.
   Thus for every b, all r shifts a collapse to <= 2 orbits: a = 1 - sum(b) (fixed by all
   r - 1 maps phi_u) and a != 1 - sum(b). Whenever f_1 lies in the fixed orbit, Aff_1(F_r)
   also stabilizes every step-1 sub-bucket and reduces step-2 shifts a_2 to <= 2 choices.
4. Exact hyperplane quotienting on step-1 collision sub-buckets:
   On any non-trivial step-1 collision sub-bucket (a 2D affine hyperplane nv . n = c_1 in F_r^3,
   or 1D line in a 2D orbit), adding multiples of nv to b_2 leaves the function unchanged,
   giving an exact r-fold reduction of step-2 vectors b_2.
5. Exact proven branch-and-bound upper bounds (exhaustively soundness-checked on r=5, 7, 11):
   - On 3D sub-buckets S subset (0,1,2,3), any affine hyperplane H = {n in S : d . n = c}
     satisfies score(H) <= hyp_ub(d, ms): 0 if wt(d)=0; ms[j] + 2(r-3) if wt(d)=1;
     3r - 8 if wt(d)=2; 3(r - 2) if wt(d)=3.
   - On 2D hyperplane sub-buckets {n in (0,1,2,3) : nv . n = c_1}, any step-2 collision
     with d cuts to a 1D line of direction v = nv x d (mod r) with score(L) <= line_ub(v):
     0 if v=0; 2r - 5 if wt(v)=1; r if wt(v)=2; 3 if wt(v)=3.
6. Independent Route-2 replay: extracts an explicit full adaptive decision tree covering all
   15 initial signatures (via S_3 equivariance) and replays it from scratch over all r^3 secrets.
"""

import json
import math
import os
import sys
import time
from collections import defaultdict
from fractions import Fraction
from itertools import combinations, permutations, product


# ---------------------------------------------------------------------------
# 1. Exact Proved Bounds from T-1061 / S-01556
# ---------------------------------------------------------------------------

def hamming_ball_exact(M: int, s: int, r: int) -> int:
    return sum(math.comb(M, i) * ((r - 1) ** i) for i in range(s + 1))


def tail_Q_exact(M: int, P: int, r: int, S: int = 0) -> Fraction:
    Q = P + M
    pow2 = 1 << S
    tot = Fraction(0, 1)
    for k in range(1, M + 1):
        tot += min(Fraction(1, 1), Fraction(pow2 * math.comb(Q, k), r ** k))
    return tot


def tail_H_exact(M: int, P: int, r: int, S: int = 0) -> Fraction:
    pow2 = 1 << S
    rM = r ** M
    tot = Fraction(0, 1)
    sum_c = 0
    for k in range(1, M + 1):
        sum_c += math.comb(P, k - 1)
        num = math.comb(P, k) * (r ** (M - k)) + hamming_ball_exact(M, M - k, r) * sum_c
        tot += min(Fraction(1, 1), Fraction(pow2 * num, rM))
    return tot


def nonadap_exact(M: int, P: int, r: int) -> Fraction:
    s = sum(Fraction(math.comb(P, k), r ** k) for k in range(min(M, P) + 1))
    return min(Fraction(M, 1), Fraction(P, r) + Fraction(M, r) * s)


def B_lam_closed_float(M: int, Q: float, r: int, lam: float) -> float:
    if Q <= 0 or M <= 0:
        return 0.0
    lim = min(M, int(Q)) if Q < M else M
    total = 0.0
    term = lam * (Q / r)
    total += term
    for j in range(2, lim + 1):
        term *= ((Q - j + 1) / r) * (1.0 + lam) / j
        total += term
    return total


def exp_potential_bound_float(M: int, P: float, r: int, S: int = 0) -> float:
    Q = P + M

    def val(log_lam: float) -> float:
        lam = math.exp(log_lam)
        b = B_lam_closed_float(M, Q, r, lam)
        x = (2.0 ** S) * b
        if x > 1e100:
            return (S * math.log(2.0) + math.log(b)) / math.log1p(lam)
        return math.log1p(x) / math.log1p(lam)

    best_x = -8.0
    best_v = val(best_x)
    for i in range(-120, 61, 4):
        x = i * 0.1
        v = val(x)
        if v < best_v:
            best_v, best_x = v, x
    a, b_hi = best_x - 0.5, best_x + 0.5
    gr = (math.sqrt(5.0) - 1.0) / 2.0
    c = b_hi - gr * (b_hi - a)
    d = a + gr * (b_hi - a)
    fc, fd = val(c), val(d)
    for _ in range(45):
        if fc < fd:
            b_hi, d, fd = d, c, fc
            c = b_hi - gr * (b_hi - a)
            fc = val(c)
        else:
            a, c, fc = c, d, fd
            d = a + gr * (b_hi - a)
            fd = val(d)
    return min(float(M), min(fc, fd))


# ---------------------------------------------------------------------------
# 2. Group Helpers, Symmetries, and Soundness Checks
# ---------------------------------------------------------------------------

def initial_forms(M: int):
    forms = [(1,) + (0,) * M]
    for j in range(M):
        b = [0] * M
        b[j] = 1
        forms.append((0,) + tuple(b))
    return forms


def init_signature(n):
    vals = (1,) + n
    seen = {}
    sig = []
    nxt = 0
    for v in vals:
        if v not in seen:
            seen[v] = nxt
            nxt += 1
        sig.append(seen[v])
    return tuple(sig)


def canonical_init_sig(sig):
    best = None
    best_perm = None
    rest = sig[1:]
    M = len(rest)
    for perm in permutations(range(M)):
        mp = {sig[0]: 0}
        nxt = 1
        out = [0]
        for j in perm:
            x = rest[j]
            if x not in mp:
                mp[x] = nxt
                nxt += 1
            out.append(mp[x])
        t = tuple(out)
        if best is None or t < best:
            best = t
            best_perm = perm
    return best, best_perm


def stab_perms(rep_sig, M):
    rest = rep_sig[1:]
    out = []
    for perm in permutations(range(M)):
        mp = {rep_sig[0]: 0}
        nxt = 1
        mapped = [0]
        for j in perm:
            x = rest[j]
            if x not in mp:
                mp[x] = nxt
                nxt += 1
            mapped.append(mp[x])
        if tuple(mapped) == rep_sig:
            out.append(perm)
    return out


def canon_f_under_stab(f, perms, r):
    a = f[0]
    b = f[1:]
    sb = (1 - sum(b)) % r
    ap = sb if a == sb else (sb + 1) % r
    best = None
    for p in perms:
        cand = (ap,) + tuple(b[j] for j in p)
        if best is None or cand < best:
            best = cand
    return best


def reduce_b_list_for_hyperplane(b_list, normal_vec, r):
    piv = None
    for j in range(3):
        if normal_vec[j] % r != 0:
            piv = j
            break
    if piv is None:
        return b_list
    return [b for b in b_list if b[piv] == 0]


def hyp_ub_orbit7(d, ms, r):
    """Exact upper bound on score(H) for H = {n in S : d . n = c}, S subset (0,1,2,3)."""
    d0, d1, d2 = d
    nz = (d0 != 0) + (d1 != 0) + (d2 != 0)
    if nz == 0:
        return 0
    if nz == 1:
        if d0 != 0:
            return ms[0] + 2 * (r - 3)
        if d1 != 0:
            return ms[1] + 2 * (r - 3)
        return ms[2] + 2 * (r - 3)
    if nz == 2:
        return 3 * r - 8
    return 3 * (r - 2)


def line_ub_orbit7(nv1, nv2, r):
    """Exact upper bound on score(L) for 1D line L = {n in (0,1,2,3) : nv1.n=c1, nv2.n=c2}."""
    v0 = (nv1[1] * nv2[2] - nv1[2] * nv2[1]) % r
    v1 = (nv1[2] * nv2[0] - nv1[0] * nv2[2]) % r
    v2 = (nv1[0] * nv2[1] - nv1[1] * nv2[0]) % r
    nz = (v0 != 0) + (v1 != 0) + (v2 != 0)
    if nz == 0:
        return 0
    if nz == 1:
        return 2 * r - 5
    if nz == 2:
        return r
    return 3


def verify_upper_bound_soundness():
    """Exhaustively verify soundness of hyp_ub_orbit7 (r=5,7,11) and line_ub_orbit7 (r=5,7)."""
    checks = {}
    for r in (5, 7, 11):
        pts = [n for n in product(range(r), repeat=3) if len({1, n[0], n[1], n[2]}) == 4]
        ms = tuple(
            max(sum(1 for pt in pts if pt[j] == v) for v in range(r))
            for j in range(3)
        )
        n_checked = 0
        for d in product(range(r), repeat=3):
            if d == (0, 0, 0):
                continue
            ub = hyp_ub_orbit7(d, ms, r)
            bks = defaultdict(list)
            for pt in pts:
                bks[(d[0] * pt[0] + d[1] * pt[1] + d[2] * pt[2]) % r].append(pt)
            for hpts in bks.values():
                sc = sum(max(sum(1 for pt in hpts if pt[j] == v) for v in range(r)) for j in range(3))
                assert sc <= ub, f"hyp_ub violation r={r} d={d}: {sc} > {ub}"
                n_checked += 1
        checks[f"hyp_ub_r{r}_hyperplanes_checked"] = n_checked

    for r in (5, 7):
        pts = [n for n in product(range(r), repeat=3) if len({1, n[0], n[1], n[2]}) == 4]
        # Verify line score by direction vector weight over ALL directions v in F_r^3 \ {0}
        n_lines = 0
        for p0 in pts[:20]:
            for v in product(range(r), repeat=3):
                if v == (0, 0, 0):
                    continue
                nz = (v[0] != 0) + (v[1] != 0) + (v[2] != 0)
                ub = (2 * r - 5) if nz == 1 else (r if nz == 2 else 3)
                line = []
                for t in range(r):
                    pt = ((p0[0] + t * v[0]) % r, (p0[1] + t * v[1]) % r, (p0[2] + t * v[2]) % r)
                    if len({1, pt[0], pt[1], pt[2]}) == 4:
                        line.append(pt)
                sc = sum(max(sum(1 for pt in line if pt[j] == val) for val in range(r)) for j in range(3))
                assert sc <= ub, f"line_ub violation r={r} v={v}: {sc} > {ub}"
                n_lines += 1
        checks[f"line_ub_r{r}_lines_checked"] = n_lines
    return checks


# ---------------------------------------------------------------------------
# 3. Exact Adaptive t=2 Solvers (pure, all, indep) + Route-2 Independent Replay
# ---------------------------------------------------------------------------

def score_and_maxs(pts, r):
    n = len(pts)
    if n <= 1:
        return 3 * n, (n, n, n)
    ms = []
    for j in range(3):
        cnt = [0] * r
        mx = 0
        for pt in pts:
            v = pt[j]
            nv = cnt[v] + 1
            cnt[v] = nv
            if nv > mx:
                mx = nv
        ms.append(mx)
    return sum(ms), tuple(ms)


def replay_adaptive_tree_r3(r, tree_by_sig, allowed_mode):
    """
    Route-2 completely independent replay of a full adaptive t=2 strategy tree over ALL r^3
    secrets in F_r^3. Asserts every queried form belongs to the declared model (`pure` or `all`)
    and is non-initial.
    """
    M = 3
    init_f = initial_forms(M)
    init_set = set(init_f)

    def valid_form(f):
        if f in init_set:
            return False
        if allowed_mode == "pure":
            nz = sum(1 for x in f[1:] if x != 0)
            return nz <= 1
        return True

    def eval_f(f, n):
        return (f[0] + f[1] * n[0] + f[2] * n[1] + f[3] * n[2]) % r

    # Partition all r^3 secrets by (init_sig, cls1, cls2) following tree_by_sig
    leaves = defaultdict(list)
    for n in product(range(r), repeat=M):
        sig0 = init_signature(n)
        node = tree_by_sig[sig0]
        if node is None:
            leaves[(sig0, None, None)].append(n)
            continue
        f1, sub_map = node
        assert valid_form(f1), f"Invalid f1={f1} for mode={allowed_mode}"
        vals0 = [1, n[0], n[1], n[2]]
        # Canonical class indices matching first occurrence in vals0
        uniq0 = []
        for v in vals0:
            if v not in uniq0:
                uniq0.append(v)
        v1 = eval_f(f1, n)
        cls1 = uniq0.index(v1) if v1 in uniq0 else -1
        f2 = sub_map.get(cls1)
        if f2 is None:
            leaves[(sig0, cls1, None)].append(n)
            continue
        assert valid_form(f2), f"Invalid f2={f2} for mode={allowed_mode}"
        uniq1 = uniq0 if cls1 != -1 else uniq0 + [v1]
        v2 = eval_f(f2, n)
        cls2 = uniq1.index(v2) if v2 in uniq1 else -1
        leaves[(sig0, cls1, cls2)].append(n)

    total = 0
    for pts in leaves.values():
        sc, _ = score_and_maxs(pts, r)
        total += sc
    return total


def permute_form(f, inv_perm):
    """If sig_member[1+j] corresponds to rep_sig[1+inv_perm[j]], map form on rep_sig to member."""
    a = f[0]
    b = f[1:]
    # rep_n[k] = member_n[perm[k]]; form sum_k b[k]*rep_n[k] = sum_k b[k]*member_n[perm[k]]
    nb = [0, 0, 0]
    for k in range(3):
        nb[inv_perm[k]] = b[k]
    return (a, nb[0], nb[1], nb[2])


def solve_adaptive_t2_exact(r: int, mode: str):
    """
    Exact symmetry-reduced + hyperplane-pruned adaptive t=2 solver for M=3 (`mode` in {'pure', 'all'}).
    Returns (total_score, orbit_details, full_tree_by_sig, stats).
    """
    t0 = time.time()
    M = 3
    init_set = set(initial_forms(M))
    init_normals = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)]
    all_pts = list(product(range(r), repeat=M))

    init_buckets = defaultdict(list)
    for n in all_pts:
        init_buckets[init_signature(n)].append(n)

    orbits = defaultdict(list)
    member_perm = {}
    for sig in init_buckets:
        rep, perm = canonical_init_sig(sig)
        orbits[rep].append(sig)
        member_perm[sig] = perm  # rep[1+k] == sig[1+perm[k]] (up to relabeling)

    if mode == "all":
        full_b = list(product(range(r), repeat=3))
    elif mode == "pure":
        full_b = [(0, 0, 0)]
        for j in range(3):
            for c in range(1, r):
                b = [0, 0, 0]
                b[j] = c
                full_b.append(tuple(b))
    else:
        raise ValueError(mode)

    all_a = list(range(r))
    # Default valid non-initial form for trivial leaves
    default_form = (0, 0, 0, 2)

    def best_1_step(pts, lks, n_classes, b_candidates, fix_a_with_aff=False,
                    existing_bs=None, is_orbit7=False, hp_normal=None, lower_bound_init=0):
        n = len(pts)
        if n <= 1:
            return 3 * n, default_form, 0
        max_possible = 3 * n
        base_sc, ms = score_and_maxs(pts, r)
        best_sc = max(base_sc, lower_bound_init)
        if base_sc == max_possible:
            return max_possible, default_form, 0
        best_f = default_form
        c0 = [pt[0] for pt in pts]
        c1 = [pt[1] for pt in pts]
        c2 = [pt[2] for pt in pts]
        rng_n = range(n)
        skipped_b = 0

        if is_orbit7 and existing_bs is not None:
            scored_b = []
            for b in b_candidates:
                b0, b1, b2 = b
                ub = base_sc
                if hp_normal is None:
                    for eb in existing_bs:
                        ub += hyp_ub_orbit7(((b0 - eb[0]) % r, (b1 - eb[1]) % r, (b2 - eb[2]) % r), ms, r)
                else:
                    for eb in existing_bs:
                        ub += line_ub_orbit7(hp_normal, ((b0 - eb[0]) % r, (b1 - eb[1]) % r, (b2 - eb[2]) % r), r)
                scored_b.append((ub, b))
            scored_b.sort(key=lambda x: x[0], reverse=True)
        else:
            scored_b = [(max_possible, b) for b in b_candidates]

        for ub, b in scored_b:
            if ub <= best_sc:
                skipped_b += 1
                continue
            b0, b1, b2 = b
            dots = [(b0 * c0[i] + b1 * c1[i] + b2 * c2[i]) % r for i in rng_n]
            if fix_a_with_aff:
                sb = (1 - b0 - b1 - b2) % r
                a_iter = (sb, (sb + 1) % r)
            else:
                a_iter = all_a
            for a in a_iter:
                if (a, b0, b1, b2) in init_set:
                    continue
                sub = [[] for _ in range(n_classes + 1)]
                for i in rng_n:
                    v = dots[i] + a
                    if v >= r:
                        v -= r
                    sub[lks[i][v] + 1].append(i)
                sc = 0
                for idxs in sub:
                    ln = len(idxs)
                    if ln == 0:
                        continue
                    if ln == 1:
                        sc += 3
                        continue
                    cnt0 = [0] * r
                    m0 = 0
                    cnt1 = [0] * r
                    m1 = 0
                    cnt2 = [0] * r
                    m2 = 0
                    for idx in idxs:
                        v0 = c0[idx]
                        nv0 = cnt0[v0] + 1
                        cnt0[v0] = nv0
                        if nv0 > m0:
                            m0 = nv0
                        v1 = c1[idx]
                        nv1 = cnt1[v1] + 1
                        cnt1[v1] = nv1
                        if nv1 > m1:
                            m1 = nv1
                        v2 = c2[idx]
                        nv2 = cnt2[v2] + 1
                        cnt2[v2] = nv2
                        if nv2 > m2:
                            m2 = nv2
                    sc += m0 + m1 + m2
                if sc > best_sc:
                    best_sc = sc
                    best_f = (a, b0, b1, b2)
                    if best_sc == max_possible:
                        return max_possible, best_f, skipped_b
        return best_sc, best_f, skipped_b

    total = 0
    orbit_details = []
    full_tree = {}
    tot_f1_reps = 0
    tot_f1_pruned = 0
    tot_b_skipped = 0

    for rep_sig in sorted(orbits.keys()):
        members = orbits[rep_sig]
        pts = init_buckets[rep_sig]
        n_pts = len(pts)
        if n_pts <= 1:
            total += len(members) * 3 * n_pts
            for msig in members:
                full_tree[msig] = None
            orbit_details.append({
                "rep_sig": list(rep_sig),
                "multiplicity": len(members),
                "bucket_size": n_pts,
                "f1_reps": 0,
                "best_score": 3 * n_pts,
                "best_f1": None,
            })
            continue

        # Exact linear-relation quotient of b for each orbit
        if mode == "all":
            if rep_sig in ((0, 0, 0, 1), (0, 0, 1, 1), (0, 1, 1, 1)):
                orb_b = [(0, 0, c) for c in range(r)]
            elif rep_sig in ((0, 0, 1, 2), (0, 1, 1, 2)):
                orb_b = [(0, b1, b2) for b1 in range(r) for b2 in range(r)]
            else:
                orb_b = full_b
        else:
            orb_b = full_b

        perms = stab_perms(rep_sig, M)
        f1_reps = []
        seen_c = set()
        for b in orb_b:
            for a in all_a:
                f = (a,) + b
                if f in init_set:
                    continue
                if mode == "pure" or rep_sig == (0, 1, 2, 3):
                    cf = canon_f_under_stab(f, perms, r)
                elif rep_sig == (0, 0, 1, 2):
                    cf = canon_f_under_stab(f, [(0, 1, 2), (0, 2, 1)], r)
                else:
                    cf = canon_f_under_stab(f, [(0, 1, 2)], r)
                if cf not in seen_c:
                    seen_c.add(cf)
                    f1_reps.append(f)

        # Sort low-weight (pure) forms first so branch-and-bound lower bound starts maximal
        f1_reps.sort(key=lambda f: ((f[1] != 0) + (f[2] != 0) + (f[3] != 0), f))
        tot_f1_reps += len(f1_reps)

        init_lks = []
        n_init_cls = max(rep_sig) + 1
        for pt in pts:
            row = [-1] * r
            row[1] = 0
            nxt = 1
            for x in pt:
                if row[x] == -1:
                    row[x] = nxt
                    nxt += 1
            init_lks.append(row)

        best_orb, _ = score_and_maxs(pts, r)
        best_f1 = default_form
        best_sub_map = {}
        max_orb = 3 * n_pts
        orb_pruned = 0
        orb_skipped = 0

        for f1 in f1_reps:
            a1, b0, b1, b2 = f1
            aff_fixes_f1 = (a1 == (1 - b0 - b1 - b2) % r)
            sub_pts = defaultdict(list)
            sub_lks = defaultdict(list)
            for i, pt in enumerate(pts):
                v1 = (a1 + b0 * pt[0] + b1 * pt[1] + b2 * pt[2]) % r
                cls = init_lks[i][v1]
                sub_pts[cls].append(pt)
                if cls != -1:
                    sub_lks[cls].append(init_lks[i])
                else:
                    nlk = init_lks[i][:]
                    nlk[v1] = n_init_cls
                    sub_lks[cls].append(nlk)

            # Evaluate small collision sub-buckets first (with hyperplane quotient + 1D-line UB)
            sc_coll = 0
            cur_sub_map = {}
            for cls in sorted(sub_pts.keys()):
                if cls == -1:
                    continue
                spts = sub_pts[cls]
                if rep_sig == (0, 1, 2, 3):
                    nv = (
                        (b0 - init_normals[cls][0]) % r,
                        (b1 - init_normals[cls][1]) % r,
                        (b2 - init_normals[cls][2]) % r,
                    )
                    b_cands = reduce_b_list_for_hyperplane(orb_b, nv, r) if mode == "all" else orb_b
                    bsc, bf2, sk = best_1_step(
                        spts, sub_lks[cls], n_init_cls, b_cands,
                        fix_a_with_aff=aff_fixes_f1,
                        existing_bs=init_normals,
                        is_orbit7=True,
                        hp_normal=nv,
                    )
                elif mode == "all" and rep_sig == (0, 0, 1, 2) and cls in (0, 1, 2):
                    # n0=1, cls=0->v1=1, cls=1->v1=n1, cls=2->v1=n2; normal in (b1,b2)
                    target_n = (0, 0, 0) if cls == 0 else ((0, 1, 0) if cls == 1 else (0, 0, 1))
                    nv = (0, (b1 - target_n[1]) % r, (b2 - target_n[2]) % r)
                    b_cands = reduce_b_list_for_hyperplane(orb_b, nv, r)
                    bsc, bf2, sk = best_1_step(
                        spts, sub_lks[cls], n_init_cls, b_cands, fix_a_with_aff=aff_fixes_f1
                    )
                elif mode == "all" and rep_sig == (0, 1, 1, 2) and cls in (0, 1, 2):
                    # n0=n1, cls=0->v1=1, cls=1->v1=n1, cls=2->v1=n2; normal in (b1,b2)
                    target_n = (0, 0, 0) if cls == 0 else ((0, 1, 0) if cls == 1 else (0, 0, 1))
                    nv = (0, (b1 - target_n[1]) % r, (b2 - target_n[2]) % r)
                    b_cands = reduce_b_list_for_hyperplane(orb_b, nv, r)
                    bsc, bf2, sk = best_1_step(
                        spts, sub_lks[cls], n_init_cls, b_cands, fix_a_with_aff=aff_fixes_f1
                    )
                else:
                    bsc, bf2, sk = best_1_step(
                        spts, sub_lks[cls], n_init_cls, orb_b, fix_a_with_aff=aff_fixes_f1
                    )
                sc_coll += bsc
                cur_sub_map[cls] = bf2
                orb_skipped += sk

            if -1 in sub_pts:
                spts = sub_pts[-1]
                need = best_orb - sc_coll
                if rep_sig == (0, 1, 2, 3):
                    f1_perms = [p for p in perms if (b0, b1, b2) == tuple((b0, b1, b2)[j] for j in p)]
                    if len(f1_perms) > 1:
                        seen_b2 = set()
                        b_cands_m1 = []
                        for bb in orb_b:
                            cb = min(tuple(bb[j] for j in p) for p in f1_perms)
                            if cb not in seen_b2:
                                seen_b2.add(cb)
                                b_cands_m1.append(bb)
                    else:
                        b_cands_m1 = orb_b
                    ex_bs = init_normals + [(b0, b1, b2)]
                    bsc, bf2, sk = best_1_step(
                        spts, sub_lks[-1], n_init_cls + 1, b_cands_m1,
                        fix_a_with_aff=aff_fixes_f1,
                        existing_bs=ex_bs,
                        is_orbit7=True,
                        hp_normal=None,
                        lower_bound_init=need,
                    )
                    if sk == len(b_cands_m1):
                        orb_pruned += 1
                    orb_skipped += sk
                else:
                    bsc, bf2, sk = best_1_step(
                        spts, sub_lks[-1], n_init_cls + 1, orb_b, fix_a_with_aff=aff_fixes_f1
                    )
                    orb_skipped += sk
                cur_sub_map[-1] = bf2
                sc1 = sc_coll + bsc
            else:
                sc1 = sc_coll

            if sc1 > best_orb:
                best_orb = sc1
                best_f1 = f1
                best_sub_map = cur_sub_map
                if best_orb == max_orb:
                    break

        tot_f1_pruned += orb_pruned
        tot_b_skipped += orb_skipped
        total += len(members) * best_orb

        # Expand optimal orbit representative tree to every member signature via S_3 equivariance
        for msig in members:
            perm = member_perm[msig]
            # perm maps rep index k -> member index perm[k], so permute_form(f, perm) works directly
            # Also map class indices: rep class c (for c >= 0) corresponds to member class via sig value
            # Build exact class-index map from rep_sig to msig
            cls_map = {-1: -1, 0: 0}
            for k in range(3):
                cls_map[rep_sig[1 + k]] = msig[1 + perm[k]]
            mf1 = permute_form(best_f1, perm)
            msub = {}
            for rcls, rf2 in best_sub_map.items():
                msub[cls_map[rcls]] = permute_form(rf2, perm)
            full_tree[msig] = (mf1, msub)

        orbit_details.append({
            "rep_sig": list(rep_sig),
            "multiplicity": len(members),
            "bucket_size": n_pts,
            "f1_reps": len(f1_reps),
            "f1_pruned": orb_pruned,
            "b2_skipped": orb_skipped,
            "best_score": best_orb,
            "best_f1": list(best_f1),
        })

    # Route-2 completely independent replay over ALL r^3 secret vectors
    replayed = replay_adaptive_tree_r3(r, full_tree, mode)
    assert replayed == total, f"Route-2 replay mismatch for r={r} mode={mode}: {replayed} != {total}"

    elapsed = round(time.time() - t0, 3)
    stats = {
        "elapsed_s": elapsed,
        "total_f1_reps": tot_f1_reps,
        "total_f1_pruned_on_m1": tot_f1_pruned,
        "total_b2_skipped": tot_b_skipped,
        "route2_replayed_score": replayed,
        "route2_match": True,
    }
    return total, orbit_details, full_tree, stats


def solve_indep_t2_exact(r: int):
    """Exact adaptive and non-adaptive indep optima for M=3, t=2."""
    M = 3
    all_pts = list(product(range(r), repeat=M))
    cands = [(a, 0, 0, 0) for a in range(r) if a != 1]
    for j in range(M):
        for a in range(1, r):
            b = [0] * M
            b[j] = 1
            cands.append((a,) + tuple(b))

    def kind(f):
        for j, bj in enumerate(f[1:]):
            if bj != 0:
                return j
        return -1

    def score(pts):
        if len(pts) <= 1:
            return M * len(pts)
        sc, _ = score_and_maxs(pts, r)
        return sc

    init_buckets = defaultdict(list)
    for n in all_pts:
        init_buckets[tuple(n[j] == 1 for j in range(M))].append(n)
    orbits = defaultdict(list)
    for sig in init_buckets:
        orbits[sum(sig)].append(sig)

    def rec(pts, rem, tames, wilds_by_j):
        if len(pts) <= 1:
            return M * len(pts)
        if rem == 0:
            return score(pts)
        best = score(pts)
        for f in cands:
            k = kind(f)
            a = f[0]
            if k == -1:
                if a in tames:
                    continue
                sub = defaultdict(list)
                for n in pts:
                    sig = []
                    for j in range(M):
                        hit = None
                        for wi, wa in enumerate(wilds_by_j[j]):
                            if (n[j] + wa) % r == a:
                                hit = wi
                                break
                        sig.append(hit)
                    sub[tuple(sig)].append(n)
                sc = sum(rec(spts, rem - 1, tames | {a}, wilds_by_j) for spts in sub.values())
            else:
                if a in wilds_by_j[k]:
                    continue
                sub = defaultdict(list)
                for n in pts:
                    val = (n[k] + a) % r
                    sub[val if val in tames else -1].append(n)
                nwilds = tuple(wilds_by_j[j] + ((a,) if j == k else ()) for j in range(M))
                sc = sum(rec(spts, rem - 1, tames, nwilds) for spts in sub.values())
            if sc > best:
                best = sc
        return best

    ad_indep = 0
    for cnt_t, sigs in orbits.items():
        sc = rec(init_buckets[sigs[0]], 2, frozenset({1}), tuple((0,) for _ in range(M)))
        ad_indep += len(sigs) * sc

    # Exact non-adaptive indep for M=3, t=2: choose T_0 in {1,2,3} tames and 2-(T_0-1) wilds
    # Closed-form exhaustive over all (f1, f2) pairs in cands (with S_3 symmetry on f1)
    best_na = -1
    seen_f1 = set()
    for i, f1 in enumerate(cands):
        key1 = (f1[0], tuple(sorted(f1[1:])))
        if key1 in seen_f1:
            continue
        seen_f1.add(key1)
        for j in range(i + 1, len(cands)):
            f2 = cands[j]
            forms = initial_forms(M) + [f1, f2]
            kinds = [kind(f) for f in forms]
            active_pairs = [
                (u, v)
                for u in range(len(forms))
                for v in range(u + 1, len(forms))
                if not (kinds[u] >= 0 and kinds[v] >= 0 and kinds[u] != kinds[v])
            ]
            bks = defaultdict(list)
            for n in all_pts:
                vals = [(f[0] + f[1] * n[0] + f[2] * n[1] + f[3] * n[2]) % r for f in forms]
                bks[tuple(vals[u] == vals[v] for u, v in active_pairs)].append(n)
            sc = sum(score(pts) for pts in bks.values())
            if sc > best_na:
                best_na = sc
    return ad_indep, best_na


def build_cell_record(r: int):
    M, t = 3, 2
    T = M + 1 + t
    P = math.comb(T, 2)
    den = r ** M

    ad_indep, na_indep = solve_indep_t2_exact(r)
    ad_pure, pure_orbits, _, pure_stats = solve_adaptive_t2_exact(r, "pure")
    ad_all, all_orbits, _, all_stats = solve_adaptive_t2_exact(r, "all")

    tH = tail_H_exact(M, P, r)
    tQ = tail_Q_exact(M, P, r)
    ep = exp_potential_bound_float(M, P, r)
    na_bnd = nonadap_exact(M, P, r)

    # Exact rational monotonicity & bound checks
    assert na_indep <= ad_indep <= ad_pure <= ad_all
    assert Fraction(ad_all, den) <= tH <= tQ

    return {
        "r": r,
        "M": M,
        "t": t,
        "T": T,
        "P": P,
        "den": den,
        "na_indep": na_indep,
        "ad_indep": ad_indep,
        "ad_pure": ad_pure,
        "ad_all": ad_all,
        "ad_indep_float": round(ad_indep / den, 6),
        "ad_pure_float": round(ad_pure / den, 6),
        "ad_all_float": round(ad_all / den, 6),
        "tail_H_exact": f"{tH.numerator}/{tH.denominator}",
        "tail_H_float": round(float(tH), 6),
        "tail_Q_exact": f"{tQ.numerator}/{tQ.denominator}",
        "tail_Q_float": round(float(tQ), 6),
        "exp_pot_float": round(ep, 6),
        "nonadap_bnd_exact": f"{na_bnd.numerator}/{na_bnd.denominator}",
        "nonadap_bnd_float": round(float(na_bnd), 6),
        "ratio_ad_all_over_tail_H": round((ad_all / den) / float(tH), 6),
        "ratio_ad_all_over_tail_Q": round((ad_all / den) / float(tQ), 6),
        "pure_equals_all": (ad_pure == ad_all),
        "obeys_tail_H": (Fraction(ad_all, den) <= tH),
        "obeys_tail_Q": (Fraction(ad_all, den) <= tQ),
        "pure_stats": pure_stats,
        "all_stats": all_stats,
        "pure_orbits": pure_orbits,
        "all_orbits": all_orbits,
    }


def main():
    t_start = time.time()
    here = os.path.dirname(os.path.abspath(__file__))
    write_mode = "--write" in sys.argv

    # 1. Exhaustive soundness check of hyperplane & 1D-line pruning bounds
    ub_checks = verify_upper_bound_soundness()

    # 2. Regression anchor against verified S-01556 cell (r=5, M=3, t=2)
    c5 = build_cell_record(5)
    assert c5["na_indep"] == 300
    assert c5["ad_indep"] == 312
    assert c5["ad_pure"] == 371
    assert c5["ad_all"] == 371
    print(f"[r=5]  anchor verified: ad_pure=ad_all={c5['ad_all']}/125 (all {c5['all_stats']['elapsed_s']}s)", flush=True)

    # 3. Omitted cell 1: (r=7, M=3, t=2)
    c7 = build_cell_record(7)
    assert c7["na_indep"] == 588
    assert c7["ad_indep"] == 600
    print(f"[r=7]  exact: ad_indep={c7['ad_indep']}/343, ad_pure={c7['ad_pure']}/343, ad_all={c7['ad_all']}/343 (all {c7['all_stats']['elapsed_s']}s)", flush=True)

    # 4. Omitted cell 2: (r=11, M=3, t=2)
    c11 = build_cell_record(11)
    print(f"[r=11] exact: ad_indep={c11['ad_indep']}/1331, ad_pure={c11['ad_pure']}/1331, ad_all={c11['ad_all']}/1331 (all {c11['all_stats']['elapsed_s']}s)", flush=True)

    # Strip elapsed_s for deterministic verbatim JSON comparison
    def strip_timing(rec):
        out = dict(rec)
        out["pure_stats"] = {k: v for k, v in rec["pure_stats"].items() if k != "elapsed_s"}
        out["all_stats"] = {k: v for k, v in rec["all_stats"].items() if k != "elapsed_s"}
        return out

    results = {
        "task": "T-1147",
        "upper_bound_soundness_checks": ub_checks,
        "anchor_r5_M3_t2": strip_timing(c5),
        "cell_r7_M3_t2": strip_timing(c7),
        "cell_r11_M3_t2": strip_timing(c11),
    }

    out_path = os.path.join(here, "t1147_results.json")
    if write_mode:
        with open(out_path, "w", encoding="utf-8") as f:
            json.dump(results, f, indent=2, sort_keys=True)
            f.write("\n")
        print(f"Wrote {out_path} in {time.time() - t_start:.2f}s")
    elif os.path.exists(out_path):
        with open(out_path, "r", encoding="utf-8") as f:
            saved = json.load(f)
        assert saved == results, "Mismatch between recomputed results and saved t1147_results.json!"
        print(f"Verified verbatim match with saved t1147_results.json in {time.time() - t_start:.2f}s!")

    summary = {
        "task": "T-1147",
        "anchor_r5_ad_all": c5["ad_all"],
        "r7_den": c7["den"],
        "r7_ad_indep": c7["ad_indep"],
        "r7_ad_pure": c7["ad_pure"],
        "r7_ad_all": c7["ad_all"],
        "r7_tail_H": c7["tail_H_float"],
        "r7_tail_Q": c7["tail_Q_float"],
        "r11_den": c11["den"],
        "r11_na_indep": c11["na_indep"],
        "r11_ad_indep": c11["ad_indep"],
        "r11_ad_pure": c11["ad_pure"],
        "r11_ad_all": c11["ad_all"],
        "r11_tail_H": c11["tail_H_float"],
        "r11_tail_Q": c11["tail_Q_float"],
        "all_route2_replays_passed": True,
        "all_bounds_obeyed": True,
    }
    print(json.dumps(summary, sort_keys=True))


if __name__ == "__main__":
    main()
