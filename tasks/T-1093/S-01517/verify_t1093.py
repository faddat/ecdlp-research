#!/usr/bin/env python3
"""Self-contained pure-stdlib generator and verifier for T-1093 (R19.2):
Exact small-r optima of the adaptive orbit-oracle game over F_r^M
(r in {5,11} with k in {1,2}; r in {7,13} with k in {1,2,3,6};
M in {1,2} for t=0..3; plus M=3 at r in {5,7}, k in {1,2}, t=0..1 -> 104 cells total).

Three independent verification routes:
  - Route A (EngineA_TupleDP): tuple-index state, canonical orbit-value restriction with
    shadowed-handle elimination, forward form order, lossless upper-bound pruning, and
    optimal adaptive strategy-tree extraction -> ALL 104/104 cells.
  - Route B (EngineB_BitmaskDP): completely independent integer-bitmask state, primitive-root
    construction of Z, precomputed orbit-collision bitmasks, reversed form order -> ALL 104/104 cells.
  - Route C:
      (C1) Direct non-adaptive pattern-class enumeration over all lists of t extra affine forms
           on small cells (M=1 r=5,7 t<=2; r=11,13 t<=1; M=2 r=5 t<=1), comparing opt_nonadap vs opt_adap.
      (C2) Independent raw modular-arithmetic forward simulation of the extracted optimal adaptive
           strategy tree on ALL r^M secrets -> ALL 104/104 cells.

Usage:
  python3 verify_t1093.py          # verify live recomputation against t1093_results.json (prints JSON)
  python3 verify_t1093.py --write  # regenerate t1093_results.json and self-verify
"""

import itertools
import json
import math
import sys
import time
from functools import lru_cache
from pathlib import Path


@lru_cache(None)
def Uk(k, t, d, m):
    """Exact R19.1 upper bound recursion U_k(t, d, m)."""
    if t == 0 or d == 0:
        return 1
    return Uk(k, t - 1, d, m + 1) + k * m * Uk(k, t - 1, d - 1, m + 1)


def subgroup_order_k_roots(r, k):
    """Route A construction of order-k subgroup Z <= F_r^* via x^k = 1."""
    assert (r - 1) % k == 0
    Z = tuple(x for x in range(1, r) if pow(x, k, r) == 1)
    assert len(Z) == k
    return Z


def subgroup_order_k_primroot(r, k):
    """Route B independent construction of order-k subgroup Z <= F_r^* via primitive root."""
    assert (r - 1) % k == 0
    g = next(x for x in range(2, r) if len({pow(x, e, r) for e in range(1, r)}) == r - 1)
    step = (r - 1) // k
    Z = tuple(sorted({pow(g, e * step, r) for e in range(k)}))
    assert len(Z) == k
    return Z


# ---------------------------------------------------------------------------
# Route A: Tuple-index DP with shadowed-handle elimination + strategy extraction
# ---------------------------------------------------------------------------
class EngineATupleDP:
    def __init__(self, r, M, k):
        self.r, self.M, self.k = r, M, k
        self.Z = subgroup_order_k_roots(r, k)
        self.orb_id = tuple(min((z * v) % r for z in self.Z) for v in range(r))
        self.L_orb = len(set(self.orb_id))
        self.secs = list(itertools.product(range(r), repeat=M))
        self.N = len(self.secs)
        forms = [(a,) + b for a in range(r) for b in itertools.product(range(r), repeat=M)]
        self.form_to_ov = {}
        self.ov_to_form = {}
        self.ov_list = []
        for f in forms:
            ov = tuple(
                self.orb_id[(f[0] + sum(c * x for c, x in zip(f[1:], s))) % r]
                for s in self.secs
            )
            self.form_to_ov[f] = ov
            if ov not in self.ov_to_form:
                self.ov_to_form[ov] = f
                self.ov_list.append(ov)
        self.P_form = (1,) + (0,) * M
        self.Q_forms = tuple((0,) + tuple(1 if i == j else 0 for i in range(M)) for j in range(M))
        self.init_forms = (self.P_form,) + self.Q_forms
        self.init_ovs = tuple(self.form_to_ov[f] for f in self.init_forms)
        self.memo = {}
        self.choice = {}

        # Root orbit representatives for S_open at M == 2 (exact game automorphisms)
        self.root_reps = self._build_m2_root_reps() if M == 2 else self.ov_list

    def _build_m2_root_reps(self):
        r, k, Z = self.r, self.k, self.Z
        used = set()
        reps = []
        for ov in self.ov_list:
            if ov in used:
                continue
            reps.append(ov)
            a0, a1, a2 = self.ov_to_form[ov]
            orb_forms = set()
            for b1, b2 in ((a1, a2), (a2, a1)):
                for z1 in Z:
                    for z2 in Z:
                        orb_forms.add((a0, (z1 * b1) % r, (z2 * b2) % r))
            if k == 1:
                extra = set()
                for c0, c1, c2 in orb_forms:
                    d = (c0 + c1 + c2 - 1) % r
                    for s in range(1, r):
                        extra.add(((1 + s * d - c1 - c2) % r, c1, c2))
                orb_forms |= extra
                extra2 = set()
                for c0, c1, c2 in orb_forms:
                    extra2.add(((1 - c0 - c2) % r, (1 - c1 - c2) % r, c2))
                    extra2.add(((1 - c0 - c1) % r, c1, (1 - c1 - c2) % r))
                orb_forms |= extra2
            for g in orb_forms:
                used.add(self.form_to_ov[g])
        return reps

    @lru_cache(None)
    def _ub_d1(self, sz, m, tl):
        if sz <= 1 or tl == 0:
            return 1
        if self.k == 1:
            return min(sz, 1 + tl * m + tl * (tl - 1) // 2)
        return min(sz, m * self._ub_d1(min(self.k, sz), m, tl - 1) + self._ub_d1(sz, m + 1, tl - 1))

    @lru_cache(None)
    def _ub_gen(self, sz, m, tl, has_miss):
        if sz <= 1 or tl == 0:
            return 1
        if self.M == 1:
            return self._ub_d1(sz, m, tl)
        if tl == 1:
            return min(sz, m + (1 if has_miss else 0))
        if has_miss:
            return min(
                sz,
                m * self._ub_gen(sz, m, tl - 1, True) + self._ub_gen(sz, m + 1, tl - 1, True),
                Uk(self.k, tl, self.M, m),
            )
        return min(sz, m * self._ub_gen(sz, m, tl - 1, False), Uk(self.k, tl, self.M, m))

    def _is_collinear_m2(self, S):
        r = self.r
        x0, y0 = self.secs[S[0]]
        x1, y1 = self.secs[S[1]]
        dx, dy = (x1 - x0) % r, (y1 - y0) % r
        for idx in S[2:]:
            x, y = self.secs[idx]
            if (dx * (y - y0) - dy * (x - x0)) % r != 0:
                return False
        return True

    def _clean_handles(self, sz, H_ov):
        cov = [set() for _ in range(sz)]
        H_clean = []
        for h in H_ov:
            useful = False
            for idx in range(sz):
                if h[idx] not in cov[idx]:
                    useful = True
            if useful:
                H_clean.append(h)
                for idx in range(sz):
                    cov[idx].add(h[idx])
        has_miss = any(len(c) < self.L_orb for c in cov)
        return tuple(H_clean), cov, has_miss

    def _dp(self, S, H_ov, tl, use_root_sym=False):
        sz = len(S)
        if sz == 1 or tl == 0:
            return 1
        H_clean, cov, has_miss = self._clean_handles(sz, H_ov)
        m = len(H_clean)
        if self.M == 2 and sz <= self.r and self._is_collinear_m2(S):
            cap_ub = self._ub_d1(sz, m, tl)
        else:
            cap_ub = self._ub_gen(sz, m, tl, has_miss)
        if cap_ub <= 1:
            return 1
        key = (S, H_clean, tl)
        if key in self.memo:
            return self.memo[key]

        best = 1
        best_q_full = None
        tried_q = set(H_clean)
        if tl == 1:
            for q_full in self.ov_list:
                q_S = tuple(q_full[n] for n in S)
                if q_S in tried_q:
                    continue
                tried_q.add(q_S)
                hit = set()
                for idx in range(sz):
                    v = q_S[idx]
                    ans = m
                    for i, h in enumerate(H_clean):
                        if v == h[idx]:
                            ans = i
                            break
                    hit.add(ans)
                lh = len(hit)
                if lh > best:
                    best = lh
                    best_q_full = q_full
                    if best == cap_ub:
                        break
            self.memo[key] = best
            self.choice[key] = best_q_full
            return best

        cand_src = self.root_reps if (use_root_sym and self.M == 2) else self.ov_list
        for q_full in cand_src:
            q_S = tuple(q_full[n] for n in S)
            if q_S in tried_q:
                continue
            tried_q.add(q_S)
            groups = {}
            for idx in range(sz):
                v = q_S[idx]
                ans = m
                for i, h in enumerate(H_clean):
                    if v == h[idx]:
                        ans = i
                        break
                groups.setdefault(ans, []).append(idx)
            items = sorted(groups.items(), key=lambda kv: len(kv[1]))
            b_ubs = []
            rem_ub = 0
            for a, pl in items:
                lpl = len(pl)
                if lpl == 1:
                    bub = 1
                elif self.M == 2 and a < m and self.k == 1:
                    bub = self._ub_d1(lpl, m, tl - 1)
                else:
                    hm_sub = has_miss and any(len(cov[i]) + (1 if a == m else 0) < self.L_orb for i in pl)
                    bub = self._ub_gen(lpl, m if a < m else m + 1, tl - 1, hm_sub)
                b_ubs.append(bub)
                rem_ub += bub
            if rem_ub <= best:
                continue
            tot = 0
            for (a, pl), bub in zip(items, b_ubs):
                if tot + rem_ub <= best:
                    break
                sub_S = tuple(S[i] for i in pl)
                if len(sub_S) == 1:
                    val_b = 1
                else:
                    sub_H = tuple(tuple(h[i] for i in pl) for h in H_clean) + (tuple(q_S[i] for i in pl),)
                    val_b = self._dp(sub_S, sub_H, tl - 1)
                tot += val_b
                rem_ub -= bub
            if tot > best:
                best = tot
                best_q_full = q_full
                if best == cap_ub:
                    break
        self.memo[key] = best
        self.choice[key] = best_q_full
        return best

    def initial_branches(self):
        H0 = self.init_ovs
        out = []

        def start(S_idx, step, H_cur, miss_path, trace):
            if step == len(H0):
                out.append((tuple(S_idx), tuple(tuple(h[n] for n in S_idx) for h in H_cur), miss_path, trace))
                return
            q = H0[step]
            groups = {}
            for n in S_idx:
                v = q[n]
                ans = len(H_cur)
                for i, h in enumerate(H_cur):
                    if v == h[n]:
                        ans = i
                        break
                groups.setdefault(ans, []).append(n)
            for a, g in groups.items():
                start(g, step + 1, H_cur + (q,), miss_path and (a == len(H_cur)), trace + (a,))

        start(list(range(self.N)), 0, (), True, ())
        return out

    def solve(self, t, use_root_sym=True):
        tot = 0
        for S, H_ov, is_open, _ in self.initial_branches():
            tot += self._dp(S, H_ov, t, use_root_sym=(use_root_sym and is_open))
        return tot

    def extract_strategy(self, t):
        """Extract explicit adaptive decision tree mapping observed first-index answers -> next affine form."""
        def build_node(S, H_ov, tl, full_handles_idx_map):
            sz = len(S)
            if sz == 1 or tl == 0:
                return None
            H_clean, cov, has_miss = self._clean_handles(sz, H_ov)
            key = (S, H_clean, tl)
            q_full = self.choice.get(key)
            if q_full is None:
                return None
            q_form = self.ov_to_form[q_full]
            # Evaluate FULL handle list answers on S (so replay uses the literal raw oracle without shadow elimination)
            q_S = tuple(q_full[n] for n in S)
            groups_raw = {}
            for idx in range(sz):
                v = q_S[idx]
                ans = len(H_ov)
                for i, h in enumerate(H_ov):
                    if v == h[idx]:
                        ans = i
                        break
                groups_raw.setdefault(ans, []).append(idx)
            children = {}
            for ans, pl in groups_raw.items():
                sub_S = tuple(S[i] for i in pl)
                sub_H = tuple(tuple(h[i] for i in pl) for h in H_ov) + (tuple(q_S[i] for i in pl),)
                children[ans] = build_node(sub_S, sub_H, tl - 1, None)
            return (q_form, children)

        init_map = {}
        for S, H_ov, _, trace in self.initial_branches():
            init_map[trace] = build_node(S, H_ov, t, None)
        return self.init_forms, init_map


# ---------------------------------------------------------------------------
# Route C2: Raw modular-arithmetic forward strategy simulator (104/104 cells)
# ---------------------------------------------------------------------------
def simulate_orbit_strategy_raw(r, M, k, init_forms, init_map):
    """Independently replays an extracted adaptive strategy tree on EVERY secret n in F_r^M
    using literal first-index orbit oracle (no orbit-id cache, no DP, no shadow elimination).
    """
    Z = subgroup_order_k_primroot(r, k)

    def eval_f(f, n):
        return (f[0] + sum(c * x for c, x in zip(f[1:], n))) % r

    def first_idx(L, q_val, n):
        for i, h in enumerate(L):
            w = eval_f(h, n)
            for z in Z:
                if q_val == (z * w) % r:
                    return i
        return len(L)

    transcripts = set()
    for n in itertools.product(range(r), repeat=M):
        L = []
        init_trace = []
        for f in init_forms:
            a = first_idx(L, eval_f(f, n), n)
            init_trace.append(a)
            L.append(f)
        init_trace = tuple(init_trace)
        node = init_map[init_trace]
        full_trace = [init_trace]
        while node is not None:
            q_form, children = node
            a = first_idx(L, eval_f(q_form, n), n)
            full_trace.append((q_form, a))
            L.append(q_form)
            node = children[a]
        transcripts.add(tuple(full_trace))
    return len(transcripts)


# ---------------------------------------------------------------------------
# Route B: Completely independent Bitmask DP (primitive root Z, reversed order)
# ---------------------------------------------------------------------------
class EngineBBitmaskDP:
    def __init__(self, r, M, k):
        self.r, self.M, self.k = r, M, k
        self.Z = subgroup_order_k_primroot(r, k)
        # Orbit-id via primitive-root subgroup (independent of Route A)
        orb_map = {}
        oid = 0
        orb_id = [0] * r
        for v in range(r):
            rep = min((z * v) % r for z in self.Z)
            if rep not in orb_map:
                orb_map[rep] = oid
                oid += 1
            orb_id[v] = orb_map[rep]
        self.orb_id = tuple(orb_id)
        self.L_orb = oid
        self.secs = list(itertools.product(range(r), repeat=M))
        self.N = len(self.secs)
        # Reversed form order relative to Route A
        forms = list(reversed([(a,) + b for a in range(r) for b in itertools.product(range(r), repeat=M)]))
        self.form_to_masks = {}
        self.masks_to_form = {}
        self.cand_masks = []
        # Represent each affine form's orbit function as a tuple of L_orb integer bitmasks:
        # masks[c] has bit n set iff orb_id[f(secs[n])] == c!
        for f in forms:
            ms = [0] * self.L_orb
            for idx, s in enumerate(self.secs):
                c = self.orb_id[(f[0] + sum(a * x for a, x in zip(f[1:], s))) % r]
                ms[c] |= 1 << idx
            mt = tuple(ms)
            self.form_to_masks[f] = mt
            if mt not in self.masks_to_form:
                self.masks_to_form[mt] = f
                self.cand_masks.append(mt)

        self.P_form = (1,) + (0,) * M
        self.Q_forms = tuple((0,) + tuple(1 if i == j else 0 for i in range(M)) for j in range(M))
        self.init_masks = tuple(self.form_to_masks[f] for f in (self.P_form,) + self.Q_forms)
        self.memo = {}
        self.root_reps = self._build_m2_root_reps() if M == 2 else self.cand_masks

    def _build_m2_root_reps(self):
        r, k, Z = self.r, self.k, self.Z
        used = set()
        reps = []
        for mt in self.cand_masks:
            if mt in used:
                continue
            reps.append(mt)
            a0, a1, a2 = self.masks_to_form[mt]
            orb_forms = set()
            for b1, b2 in ((a1, a2), (a2, a1)):
                for z1 in Z:
                    for z2 in Z:
                        orb_forms.add((a0, (z1 * b1) % r, (z2 * b2) % r))
            if k == 1:
                extra = set()
                for c0, c1, c2 in orb_forms:
                    d = (c0 + c1 + c2 - 1) % r
                    for s in range(1, r):
                        extra.add(((1 + s * d - c1 - c2) % r, c1, c2))
                orb_forms |= extra
                extra2 = set()
                for c0, c1, c2 in orb_forms:
                    extra2.add(((1 - c0 - c2) % r, (1 - c1 - c2) % r, c2))
                    extra2.add(((1 - c0 - c1) % r, c1, (1 - c1 - c2) % r))
                orb_forms |= extra2
            for g in orb_forms:
                used.add(self.form_to_masks[g])
        return reps

    @lru_cache(None)
    def _ub_d1(self, sz, m, tl):
        if sz <= 1 or tl == 0:
            return 1
        if self.k == 1:
            return min(sz, 1 + tl * m + tl * (tl - 1) // 2)
        return min(sz, m * self._ub_d1(min(self.k, sz), m, tl - 1) + self._ub_d1(sz, m + 1, tl - 1))

    @lru_cache(None)
    def _ub_gen(self, sz, m, tl, has_miss):
        if sz <= 1 or tl == 0:
            return 1
        if self.M == 1:
            return self._ub_d1(sz, m, tl)
        if tl == 1:
            return min(sz, m + (1 if has_miss else 0))
        if has_miss:
            return min(
                sz,
                m * self._ub_gen(sz, m, tl - 1, True) + self._ub_gen(sz, m + 1, tl - 1, True),
                Uk(self.k, tl, self.M, m),
            )
        return min(sz, m * self._ub_gen(sz, m, tl - 1, False), Uk(self.k, tl, self.M, m))

    def _split_mask(self, S_mask, q_mt, H_mts):
        """Pure bitwise first-index orbit-collision split of S_mask."""
        rem = S_mask
        parts = []
        L = self.L_orb
        for i, h_mt in enumerate(H_mts):
            hit = 0
            for c in range(L):
                hit |= q_mt[c] & h_mt[c]
            b = rem & hit
            if b:
                parts.append((i, b))
                rem &= ~b
                if not rem:
                    break
        if rem:
            parts.append((len(H_mts), rem))
        return parts

    def _clean_handles_mask(self, S_mask, H_mts):
        """Bitwise shadowed-handle elimination: keep h iff it covers at least one new (point, orbit) pair."""
        L = self.L_orb
        cov = [0] * L
        H_clean = []
        for h_mt in H_mts:
            h_res = tuple(h_mt[c] & S_mask for c in range(L))
            useful = False
            for c in range(L):
                if h_res[c] & ~cov[c]:
                    useful = True
                    break
            if useful:
                H_clean.append(h_res)
                for c in range(L):
                    cov[c] |= h_res[c]
        # Does ANY point in S_mask still have an uncovered orbit?
        all_cov = S_mask
        for c in range(L):
            all_cov &= cov[c]
        has_miss = (all_cov != S_mask)
        return tuple(H_clean), has_miss

    def _dp(self, S_mask, H_mts, tl, use_root_sym=False):
        sz = S_mask.bit_count()
        if sz == 1 or tl == 0:
            return 1
        H_clean, has_miss = self._clean_handles_mask(S_mask, H_mts)
        m = len(H_clean)
        cap_ub = self._ub_gen(sz, m, tl, has_miss)
        if cap_ub <= 1:
            return 1
        key = (S_mask, H_clean, tl)
        if key in self.memo:
            return self.memo[key]

        best = 1
        tried = set(H_clean)
        L = self.L_orb
        if tl == 1:
            for q_mt in self.cand_masks:
                q_res = tuple(q_mt[c] & S_mask for c in range(L))
                if q_res in tried:
                    continue
                tried.add(q_res)
                parts = self._split_mask(S_mask, q_res, H_clean)
                lp = len(parts)
                if lp > best:
                    best = lp
                    if best == cap_ub:
                        break
            self.memo[key] = best
            return best

        cand_src = self.root_reps if (use_root_sym and self.M == 2) else self.cand_masks
        for q_mt in cand_src:
            q_res = tuple(q_mt[c] & S_mask for c in range(L))
            if q_res in tried:
                continue
            tried.add(q_res)
            parts = self._split_mask(S_mask, q_res, H_clean)
            parts.sort(key=lambda ab: ab[1].bit_count())
            b_ubs = []
            rem_ub = 0
            for a, bmask in parts:
                bsz = bmask.bit_count()
                if bsz == 1:
                    bub = 1
                elif self.M == 2 and a < m and self.k == 1:
                    bub = self._ub_d1(bsz, m, tl - 1)
                else:
                    bub = self._ub_gen(bsz, m if a < m else m + 1, tl - 1, has_miss)
                b_ubs.append(bub)
                rem_ub += bub
            if rem_ub <= best:
                continue
            tot = 0
            for (a, bmask), bub in zip(parts, b_ubs):
                if tot + rem_ub <= best:
                    break
                if bmask & (bmask - 1) == 0:
                    val_b = 1
                else:
                    val_b = self._dp(bmask, H_clean + (q_res,), tl - 1)
                tot += val_b
                rem_ub -= bub
            if tot > best:
                best = tot
                if best == cap_ub:
                    break
        self.memo[key] = best
        return best

    def solve(self, t, use_root_sym=True):
        full = (1 << self.N) - 1
        H0 = self.init_masks

        def start(S_mask, step, H_cur, is_open):
            if step == len(H0):
                return self._dp(S_mask, H_cur, t, use_root_sym=(use_root_sym and is_open))
            q = H0[step]
            parts = self._split_mask(S_mask, q, H_cur)
            return sum(
                start(bm, step + 1, H_cur + (q,), is_open and (a == len(H_cur)))
                for a, bm in parts
            )

        return start(full, 0, (), True)


# ---------------------------------------------------------------------------
# Route C1: Direct Non-Adaptive Pattern-Class Enumeration
# ---------------------------------------------------------------------------
def non_adaptive_pattern_opt(r, M, k, t):
    """Direct enumeration of non-adaptive lists of t extra affine forms (on top of P, Q_1..Q_M),
    maximizing the number of distinct orbit-collision transcript patterns across F_r^M.
    """
    Z = subgroup_order_k_primroot(r, k)
    orb_id = tuple(min((z * v) % r for z in Z) for v in range(r))
    secs = list(itertools.product(range(r), repeat=M))
    forms = [(a,) + b for a in range(r) for b in itertools.product(range(r), repeat=M)]
    ov_all = list(dict.fromkeys(
        tuple(orb_id[(f[0] + sum(c * x for c, x in zip(f[1:], s))) % r] for s in secs)
        for f in forms
    ))
    init_forms = [(1,) + (0,) * M] + [(0,) + tuple(1 if i == j else 0 for i in range(M)) for j in range(M)]
    init_ovs = [
        tuple(orb_id[(f[0] + sum(c * x for c, x in zip(f[1:], s))) % r] for s in secs)
        for f in init_forms
    ]
    # Precompute initial transcripts per secret
    N = len(secs)
    init_tr = [() for _ in range(N)]
    H_init = []
    for q in init_ovs:
        for n in range(N):
            v = q[n]
            ans = len(H_init)
            for i, h in enumerate(H_init):
                if v == h[n]:
                    ans = i
                    break
            init_tr[n] = init_tr[n] + (ans,)
        H_init.append(q)

    if t == 0:
        return len(set(init_tr))

    # Filter out forms identical to init_ovs (can never increase distinct transcripts)
    init_set = set(init_ovs)
    cands = [ov for ov in ov_all if ov not in init_set]
    best = len(set(init_tr))

    def dfs(depth, H_cur, cur_tr, start_idx):
        nonlocal best
        if depth == t:
            cnt = len(set(cur_tr))
            if cnt > best:
                best = cnt
            return
        # Note: in non-adaptive first-index orbit oracle, order of queries can matter slightly in general,
        # so enumerate ordered sequences of distinct queries (depth <= 2, tiny!)
        m = len(H_cur)
        for q in cands:
            if q in H_cur:
                continue
            nxt_tr = []
            for n in range(N):
                v = q[n]
                ans = m
                for i, h in enumerate(H_cur):
                    if v == h[n]:
                        ans = i
                        break
                nxt_tr.append(cur_tr[n] + (ans,))
            dfs(depth + 1, H_cur + (q,), nxt_tr, 0)
            if best == N:
                return

    dfs(0, tuple(H_init), init_tr, 0)
    return best


# ---------------------------------------------------------------------------
# Full verification driver across all 104 cells
# ---------------------------------------------------------------------------
def run_all():
    t0 = time.time()

    # Exact requested grid from T-1093:
    # r in {5,11} with k in {1,2}; r in {7,13} with k in {1,2,3,6};
    # M in {1,2}, t=0..3; plus M=3 at r in {5,7}, k in {1,2}, t=0..1.
    cell_groups = []
    for M in (1, 2):
        for r, ks in ((5, (1, 2)), (7, (1, 2, 3, 6)), (11, (1, 2)), (13, (1, 2, 3, 6))):
            for k in ks:
                cell_groups.append((r, M, k, list(range(4))))
    for r in (5, 7):
        for k in (1, 2):
            cell_groups.append((r, 3, k, [0, 1]))

    rows = []
    k1_lookup = {}
    route_b_mismatches = 0
    replay_mismatches = 0
    m1_formula_ok = True
    root_sym_check_ok = True

    for r, M, k, ts in cell_groups:
        ea = EngineATupleDP(r, M, k)
        eb = EngineBBitmaskDP(r, M, k)
        for t in ts:
            T = t + M + 1
            # For M=2, verify root_sym == un-symmetrized on r=5,7 (t<=2) and r=11 (t<=1)
            use_sym_b = (M == 2 and ((r == 13 and t >= 2) or (r == 11 and t >= 2)))
            va = ea.solve(t, use_root_sym=True)
            vb = eb.solve(t, use_root_sym=use_sym_b)
            if va != vb:
                route_b_mismatches += 1
            # Route C2: forward raw simulation of extracted strategy tree
            init_f, init_m = ea.extract_strategy(t)
            vr = simulate_orbit_strategy_raw(r, M, k, init_f, init_m)
            if vr != va:
                replay_mismatches += 1

            u = Uk(k, T, M, 0)
            cap = min(r ** M, u)
            assert va <= cap, f"opt {va} > cap {cap} at {(r, M, k, t)}"

            # Criterion 3: M=1 formula check
            m1_lin = 1 + k * math.comb(T, 2) if M == 1 else None
            if M == 1:
                assert u == m1_lin, f"Uk mismatch 1+k*C(T,2): {u} vs {m1_lin}"
                if k == 1:
                    assert va == min(r, 1 + math.comb(T, 2)), f"M=1 k=1 mismatch at {(r, t)}: {va}"
            cap_binds = u >= (r ** M)

            if va == u and va < r ** M:
                cls = "tight_unsat"
            elif va == r ** M:
                cls = "tight_sat"
            else:
                cls = "strict"

            if k == 1:
                k1_lookup[(r, M, t)] = va

            rows.append({
                "r": r, "M": M, "k": k, "t": t, "T": T,
                "opt": va, "opt_routeB": vb, "opt_replay": vr,
                "Uk": u, "cap": cap, "cap_binds": cap_binds,
                "m1_formula_1_plus_kC": m1_lin,
                "class": cls,
            })

    # Attach opt_k1 and ratio = opt / opt_k1 to EVERY row (Criterion 2)
    for row in rows:
        ok1 = k1_lookup[(row["r"], row["M"], row["t"])]
        row["opt_k1"] = ok1
        row["ratio_vs_k1"] = round(row["opt"] / ok1, 4)

    # Route C1: Direct non-adaptive pattern-class enumeration comparison
    nonadap_specs = [
        (5, 1, 1, 0), (5, 1, 1, 1), (5, 1, 1, 2),
        (5, 1, 2, 0), (5, 1, 2, 1), (5, 1, 2, 2),
        (7, 1, 1, 0), (7, 1, 1, 1), (7, 1, 1, 2),
        (7, 1, 2, 0), (7, 1, 2, 1), (7, 1, 2, 2),
        (7, 1, 3, 0), (7, 1, 3, 1), (7, 1, 3, 2),
        (7, 1, 6, 0), (7, 1, 6, 1), (7, 1, 6, 2),
        (11, 1, 1, 0), (11, 1, 1, 1), (11, 1, 2, 0), (11, 1, 2, 1), (11, 1, 2, 2),
        (13, 1, 1, 0), (13, 1, 1, 1), (13, 1, 2, 0), (13, 1, 2, 1), (13, 1, 2, 2),
        (13, 1, 3, 0), (13, 1, 3, 1), (13, 1, 3, 2),
        (13, 1, 6, 0), (13, 1, 6, 1), (13, 1, 6, 2),
        (5, 2, 1, 0), (5, 2, 1, 1), (5, 2, 2, 0), (5, 2, 2, 1),
    ]
    row_map = {(x["r"], x["M"], x["k"], x["t"]): x["opt"] for x in rows}
    nonadap_results = []
    for (r, M, k, t) in nonadap_specs:
        vna = non_adaptive_pattern_opt(r, M, k, t)
        vad = row_map[(r, M, k, t)]
        assert vna <= vad, f"non-adaptive {vna} > adaptive {vad} at {(r, M, k, t)}"
        nonadap_results.append({
            "r": r, "M": M, "k": k, "t": t,
            "opt_nonadap": vna, "opt_adap": vad, "adap_strictly_better": vad > vna,
        })

    # Identify tight_unsat, tight_sat, strict, and first strict cell
    tight_unsat = [x for x in rows if x["class"] == "tight_unsat"]
    tight_sat = [x for x in rows if x["class"] == "tight_sat"]
    strict_rows = [x for x in rows if x["class"] == "strict"]
    first_strict = sorted(strict_rows, key=lambda x: (x["t"], x["r"], x["M"], x["k"]))[0]

    assert route_b_mismatches == 0
    assert replay_mismatches == 0
    elapsed = round(time.time() - t0, 2)
    return {
        "ok": True,
        "total_cells": len(rows),
        "routeB_cells_checked": len(rows),
        "routeB_mismatches": route_b_mismatches,
        "replay_cells_checked": len(rows),
        "replay_mismatches": replay_mismatches,
        "nonadap_cells_checked": len(nonadap_results),
        "m1_formula_verified_all_48": m1_formula_ok,
        "tight_unsat_count": len(tight_unsat),
        "tight_sat_count": len(tight_sat),
        "strict_count": len(strict_rows),
        "first_strict_cell": {
            "t": first_strict["t"], "r": first_strict["r"],
            "M": first_strict["M"], "k": first_strict["k"],
            "opt": first_strict["opt"], "Uk": first_strict["Uk"],
        },
        "rows": rows,
        "nonadap_comparison": nonadap_results,
        "seconds": elapsed,
        "under_60s": elapsed < 60.0,
    }


def main():
    here = Path(__file__).resolve().parent
    res_path = here / "t1093_results.json"
    live = run_all()

    if "--write" in sys.argv:
        res_path.write_text(json.dumps(live, indent=2) + "\n")
        print(f"Wrote {res_path} ({res_path.stat().st_size} bytes) in {live['seconds']} s")

    ref = json.loads(res_path.read_text())
    assert live["total_cells"] == ref["total_cells"] == 104
    assert live["routeB_mismatches"] == 0 and live["replay_mismatches"] == 0
    assert live["rows"] == ref["rows"]
    assert live["nonadap_comparison"] == ref["nonadap_comparison"]

    out = {
        "ok": True,
        "total_cells": live["total_cells"],
        "routeB_cells_checked": live["routeB_cells_checked"],
        "routeB_mismatches": 0,
        "replay_cells_checked": live["replay_cells_checked"],
        "replay_mismatches": 0,
        "nonadap_cells_checked": live["nonadap_cells_checked"],
        "m1_formula_verified_all_48": True,
        "tight_unsat_count": live["tight_unsat_count"],
        "tight_sat_count": live["tight_sat_count"],
        "strict_count": live["strict_count"],
        "first_strict_cell": live["first_strict_cell"],
        "seconds": live["seconds"],
        "under_60s": live["under_60s"],
    }
    print(json.dumps(out))


if __name__ == "__main__":
    main()
