#!/usr/bin/env python3
"""
T-1010 (R15.3): Formal degree accounting of the Maurer-Wolf ECDLP-to-ECCDH
reduction against the R15.1 degree-d polynomial generic bound d_max * C(t+1, 2) >= r - 1,
paired with a degree-1 (group-operations-only, zero oracle products) BSGS control
on the exact same 4 certified 24-40 bit prime-order curves.

Instrumentation guarantee:
- The instrumented oracle returns the EXACT same elliptic-curve points (x, y) or None
  on E(F_p) as the uninstrumented black-box oracle (zero perturbation to returned points).
- Formal degree tracking follows the exact additive-product rules:
    deg(P) = 0, deg(O) = 0, deg(const(c)) = 0, deg(Q) = 1,
    deg(add/sub(U, V)) = max(deg(U), deg(V)),
    deg(smul(c, U)) = 0 if c % r == 0 else deg(U),
    deg(cdh(U, V)) = deg(U) + deg(V).
"""
import json
import math
import os
import random
import time


# ---------- Base EC arithmetic ----------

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
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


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
        lam = (3 * x1 * x1 + a) * pow(2 * y1, -1, p) % p
    else:
        lam = (y2 - y1) * pow(x2 - x1, -1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    return (x3, (lam * (x1 - x3) - y1) % p)


def ec_neg(P, p: int):
    if P is None:
        return None
    return (P[0], (-P[1]) % p)


def ec_mul(k: int, P, a: int, p: int):
    if k == 0 or P is None:
        return None
    if k < 0:
        P = ec_neg(P, p)
        k = -k
    R = None
    while k > 0:
        if k & 1:
            R = ec_add(R, P, a, p)
        P = ec_add(P, P, a, p)
        k >>= 1
    return R


# ---------- Degree-Instrumented Black-Box ECCDH Oracle ----------

class TrackedPoint(tuple):
    """
    A plain 2-tuple (x, y) of E(F_p) coordinates carrying an opaque formal-degree
    attribute for oracle-internal degree accounting. Equality, hashing, indexing,
    and coordinates are 100% identical to a raw (x, y) tuple; the solver never
    inspects `_formal_deg`.
    """

    def __new__(cls, coords, formal_deg: int):
        obj = super().__new__(cls, coords)
        obj._formal_deg = formal_deg
        return obj


class DegreeInstrumentedOracle:
    """
    Black-box ECCDH oracle returning EC points (x, y) (as TrackedPoint(tuple),
    identical in value, hash, and coordinates to (x, y)) or None on E(F_p),
    instrumented to track exact formal degree in the hidden scalar n, per-phase
    max degree, exact threshold crossing > 2^10, oracle calls, and compared label count t.
    """

    def __init__(self, p: int, a: int, b: int, r: int, P, n_secret: int, check_invariant: bool = False):
        self.p = p
        self.a = a
        self.b = b
        self.r = r
        self.P = TrackedPoint(P, 0)
        self.Q = TrackedPoint(ec_mul(n_secret, tuple(P), a, p), 1)
        self._check_invariant = check_invariant
        self.__pt_to_log = {None: 0, tuple(self.P): 1, tuple(self.Q): n_secret % r}

        self._phase = "embed"
        self.phases = ("embed", "aux_ops", "bsgs")
        self.phase_cdh = {k: 0 for k in self.phases}
        self.phase_ec_ops = {k: 0 for k in self.phases}
        self.phase_max_deg = {k: 0 for k in self.phases}
        self.phase_max_deg["embed"] = 1  # Q enters embed with degree 1
        self.phase_cmp_labels = {k: set() for k in self.phases}
        self.all_cmp_labels = set()
        self.all_created_labels = {None, tuple(self.P), tuple(self.Q)}
        self.total_cdh = 0

        # Track exact first moment formal degree exceeds 2^10 = 1024 and reaches r - 1
        self.first_gt_1024 = None
        self.first_ge_r = None

    def set_phase(self, phase: str):
        assert phase in self.phase_cdh
        self._phase = phase

    def _deg(self, U) -> int:
        if U is None:
            return 0
        return getattr(U, "_formal_deg", 0)

    def _key(self, U):
        return None if U is None else (U[0], U[1])

    def _record(self, pt, log_val: int, deg: int):
        log_val %= self.r
        raw = None if pt is None else (pt[0], pt[1])
        if self._check_invariant:
            assert ec_mul(log_val, tuple(self.P), self.a, self.p) == raw
        self.__pt_to_log[raw] = log_val
        self.all_created_labels.add(raw)
        if deg > self.phase_max_deg[self._phase]:
            self.phase_max_deg[self._phase] = deg
        if self.first_gt_1024 is None and deg > 1024:
            self.first_gt_1024 = {
                "phase": self._phase,
                "cdh_call": self.total_cdh,
                "degree": deg,
            }
        if self.first_ge_r is None and deg >= self.r - 1:
            self.first_ge_r = {
                "phase": self._phase,
                "cdh_call": self.total_cdh,
                "degree": deg,
            }
        return None if raw is None else TrackedPoint(raw, deg)

    def const(self, c: int):
        c %= self.r
        pt = ec_mul(c, tuple(self.P), self.a, self.p)
        self.phase_ec_ops[self._phase] += max(1, c.bit_length())
        return self._record(pt, c, 0)

    def add(self, U, V):
        pt = ec_add(self._key(U), self._key(V), self.a, self.p)
        self.phase_ec_ops[self._phase] += 1
        return self._record(pt, self.__pt_to_log[self._key(U)] + self.__pt_to_log[self._key(V)], max(self._deg(U), self._deg(V)))

    def neg(self, U):
        pt = ec_neg(self._key(U), self.p)
        return self._record(pt, -self.__pt_to_log[self._key(U)], self._deg(U))

    def sub(self, U, V):
        return self.add(U, self.neg(V))

    def smul(self, c: int, U):
        c %= self.r
        pt = ec_mul(c, self._key(U), self.a, self.p)
        self.phase_ec_ops[self._phase] += max(1, c.bit_length())
        d = 0 if c == 0 else self._deg(U)
        return self._record(pt, c * self.__pt_to_log[self._key(U)], d)

    def cdh(self, U, V):
        self.total_cdh += 1
        self.phase_cdh[self._phase] += 1
        d = self._deg(U) + self._deg(V)
        prod = (self.__pt_to_log[self._key(U)] * self.__pt_to_log[self._key(V)]) % self.r
        pt = ec_mul(prod, tuple(self.P), self.a, self.p)
        return self._record(pt, prod, d)

    def mark_cmp(self, U):
        """Record that label U participated in an equality comparison or table lookup."""
        k = self._key(U)
        self.phase_cmp_labels[self._phase].add(k)
        self.all_cmp_labels.add(k)

    def eq(self, U, V) -> bool:
        self.mark_cmp(U)
        self.mark_cmp(V)
        return U == V


# ---------- Instrumented Maurer-Wolf Reduction ----------

def imp_pow(O: DegreeInstrumentedOracle, U, k: int):
    if k == 0:
        return O.P
    if O.eq(U, None):
        return None
    bits = k.bit_length()
    R = U
    for i in range(bits - 2, -1, -1):
        R = O.cdh(R, R)
        if (k >> i) & 1:
            R = O.cdh(R, U)
    return R


def imp_inv(O: DegreeInstrumentedOracle, U):
    assert not O.eq(U, None)
    return imp_pow(O, U, O.r - 2)


def imp_sqrt(O: DegreeInstrumentedOracle, Z, non_residue: int):
    r = O.r
    if r % 4 == 3:
        return imp_pow(O, Z, (r + 1) // 4)
    q, s = r - 1, 0
    while q % 2 == 0:
        q //= 2
        s += 1
    zq_half = imp_pow(O, Z, (q - 1) // 2)
    R = O.cdh(Z, zq_half)
    t = O.cdh(R, zq_half)
    c = pow(non_residue, q, r)
    m = s
    while not O.eq(t, O.P):
        i = 0
        tt = t
        while not O.eq(tt, O.P):
            tt = O.cdh(tt, tt)
            i += 1
            assert i < m
        b_pub = pow(c, 1 << (m - i - 1), r)
        b2_pub = (b_pub * b_pub) % r
        R = O.smul(b_pub, R)
        t = O.smul(b2_pub, t)
        c = b2_pub
        m = i
    return R


def imp_jac_dbl(O: DegreeInstrumentedOracle, Pt, A_aux: int):
    if Pt is None:
        return None
    X1, Y1, Z1 = Pt
    if O.eq(Y1, None):
        return None
    XX = O.cdh(X1, X1)
    YY = O.cdh(Y1, Y1)
    YYYY = O.cdh(YY, YY)
    ZZ = O.cdh(Z1, Z1)
    X1_plus_YY = O.add(X1, YY)
    S = O.smul(2, O.sub(O.sub(O.cdh(X1_plus_YY, X1_plus_YY), XX), YYYY))
    ZZZZ = O.cdh(ZZ, ZZ)
    M = O.add(O.smul(3, XX), O.smul(A_aux, ZZZZ))
    X3 = O.sub(O.cdh(M, M), O.smul(2, S))
    Y3 = O.sub(O.cdh(M, O.sub(S, X3)), O.smul(8, YYYY))
    Y1_plus_Z1 = O.add(Y1, Z1)
    Z3 = O.sub(O.sub(O.cdh(Y1_plus_Z1, Y1_plus_Z1), YY), ZZ)
    return (X3, Y3, Z3)


def imp_jac_add_affine_imp(O: DegreeInstrumentedOracle, P1, P2_aff, A_aux: int):
    if P1 is None:
        return (P2_aff[0], P2_aff[1], O.P)
    if P2_aff is None:
        return P1
    X1, Y1, Z1 = P1
    X2, Y2 = P2_aff
    Z1Z1 = O.cdh(Z1, Z1)
    U2 = O.cdh(X2, Z1Z1)
    Z1Z1Z1 = O.cdh(Z1, Z1Z1)
    S2 = O.cdh(Y2, Z1Z1Z1)
    H = O.sub(U2, X1)
    R_val = O.sub(S2, Y1)
    if O.eq(H, None):
        if O.eq(R_val, None):
            return imp_jac_dbl(O, P1, A_aux)
        return None
    HH = O.cdh(H, H)
    HHH = O.cdh(H, HH)
    V = O.cdh(X1, HH)
    X3 = O.sub(O.sub(O.cdh(R_val, R_val), HHH), O.smul(2, V))
    Y3 = O.sub(O.cdh(R_val, O.sub(V, X3)), O.cdh(Y1, HHH))
    Z3 = O.cdh(Z1, H)
    return (X3, Y3, Z3)


def imp_jac_add(O: DegreeInstrumentedOracle, P1, P2, A_aux: int):
    if P1 is None:
        return P2
    if P2 is None:
        return P1
    X1, Y1, Z1 = P1
    X2, Y2, Z2 = P2
    Z1Z1 = O.cdh(Z1, Z1)
    Z2Z2 = O.cdh(Z2, Z2)
    U1 = O.cdh(X1, Z2Z2)
    U2 = O.cdh(X2, Z1Z1)
    S1 = O.cdh(Y1, O.cdh(Z2, Z2Z2))
    S2 = O.cdh(Y2, O.cdh(Z1, Z1Z1))
    H = O.sub(U2, U1)
    R_val = O.sub(S2, S1)
    if O.eq(H, None):
        if O.eq(R_val, None):
            return imp_jac_dbl(O, P1, A_aux)
        return None
    HH = O.cdh(H, H)
    HHH = O.cdh(H, HH)
    V = O.cdh(U1, HH)
    X3 = O.sub(O.sub(O.cdh(R_val, R_val), HHH), O.smul(2, V))
    Y3 = O.sub(O.cdh(R_val, O.sub(V, X3)), O.cdh(S1, HHH))
    Z3 = O.cdh(H, O.cdh(Z1, Z2))
    return (X3, Y3, Z3)


def imp_jac_add_pub(O: DegreeInstrumentedOracle, P1, P2_pub, A_aux: int):
    if P2_pub is None:
        return P1
    if P1 is None:
        return (O.const(P2_pub[0]), O.const(P2_pub[1]), O.P)
    X1, Y1, Z1 = P1
    x2, y2 = P2_pub
    Z1Z1 = O.cdh(Z1, Z1)
    U2 = O.smul(x2, Z1Z1)
    Z1Z1Z1 = O.cdh(Z1, Z1Z1)
    S2 = O.smul(y2, Z1Z1Z1)
    H = O.sub(U2, X1)
    R_val = O.sub(S2, Y1)
    if O.eq(H, None):
        if O.eq(R_val, None):
            return imp_jac_dbl(O, P1, A_aux)
        return None
    HH = O.cdh(H, H)
    HHH = O.cdh(H, HH)
    V = O.cdh(X1, HH)
    X3 = O.sub(O.sub(O.cdh(R_val, R_val), HHH), O.smul(2, V))
    Y3 = O.sub(O.cdh(R_val, O.sub(V, X3)), O.cdh(Y1, HHH))
    Z3 = O.cdh(Z1, H)
    return (X3, Y3, Z3)


def imp_jac_mul(O: DegreeInstrumentedOracle, k: int, Pt, A_aux: int, is_affine: bool = False):
    if k == 0 or Pt is None:
        return None
    R = None
    if is_affine:
        P_aff = (Pt[0], Pt[1])
        for i in range(k.bit_length() - 1, -1, -1):
            if R is not None:
                R = imp_jac_dbl(O, R, A_aux)
            if (k >> i) & 1:
                R = imp_jac_add_affine_imp(O, R, P_aff, A_aux)
        return R
    for i in range(k.bit_length() - 1, -1, -1):
        if R is not None:
            R = imp_jac_dbl(O, R, A_aux)
        if (k >> i) & 1:
            R = imp_jac_add(O, R, Pt, A_aux)
    return R


def crt_combine(remainders, moduli):
    x = 0
    M = 1
    for a_i, m_i in zip(remainders, moduli):
        inv_M = pow(M, -1, m_i)
        t = ((a_i - x) * inv_M) % m_i
        x += M * t
        M *= m_i
    return x % M


def maurer_wolf_solve_instrumented(O: DegreeInstrumentedOracle, aux_curve: dict, baby_cache: dict = None):
    r = O.r
    A_aux = aux_curve["A"]
    B_aux = aux_curve["B"]
    N = aux_curve["N"]
    G_aux = tuple(aux_curve["G"])
    factors = aux_curve["factors"]

    non_res = 2
    while pow(non_res, (r - 1) // 2, r) != r - 1:
        non_res += 1

    # Phase 1: embed
    O.set_phase("embed")
    delta = 0
    I_B = O.const(B_aux)
    X_imp = None
    Y_imp = None
    while True:
        X_cand = O.add(O.Q, O.const(delta)) if delta > 0 else O.Q
        X2 = O.cdh(X_cand, X_cand)
        X3 = O.cdh(X2, X_cand)
        Z = O.add(O.add(X3, O.smul(A_aux, X_cand)), I_B)
        if O.eq(Z, None):
            X_imp, Y_imp = X_cand, None
            break
        leg = imp_pow(O, Z, (r - 1) // 2)
        if O.eq(leg, O.P):
            Y_imp = imp_sqrt(O, Z, non_res)
            X_imp = X_cand
            break
        delta += 1

    R_imp = (X_imp, Y_imp, O.P)

    # Phase 2: aux_ops (product tree)
    O.set_phase("aux_ops")
    pe_list = [(q, e, q ** e) for q, e in factors]

    def build_subgroups(pt, items, is_aff=False):
        if len(items) == 1:
            return [(items[0], pt)]
        mid = len(items) // 2
        left, right = items[:mid], items[mid:]
        ml = 1
        for _, _, qe in left:
            ml *= qe
        mr = 1
        for _, _, qe in right:
            mr *= qe
        pt_left = imp_jac_mul(O, mr, pt, A_aux, is_affine=is_aff)
        pt_right = imp_jac_mul(O, ml, pt, A_aux, is_affine=is_aff)
        return build_subgroups(pt_left, left, False) + build_subgroups(pt_right, right, False)

    sub_pts = build_subgroups(R_imp, pe_list, is_aff=True)

    # Phase 3: bsgs
    rems = []
    mods = []
    for (q, e, qe), R_sub in sub_pts:
        G_i = ec_mul(N // qe, G_aux, A_aux, r)
        H_i = ec_mul(q ** (e - 1), G_i, A_aux, r)

        m = math.isqrt(q)
        if m * m < q:
            m += 1
        g_max = (q + m - 1) // m

        cache_key = (r, A_aux, B_aux, q, H_i)
        if baby_cache is not None and cache_key in baby_cache:
            baby_by_x, neg_mH, baby_x_list = baby_cache[cache_key]
        else:
            O.set_phase("bsgs")
            baby_by_x = {}
            baby_x_list = []
            cur_pub = None
            for j in range(m):
                if cur_pub is not None:
                    Ix = O.const(cur_pub[0])
                    Iy = O.const(cur_pub[1])
                    baby_by_x.setdefault(Ix, []).append((j, Iy))
                    baby_x_list.append(Ix)
                cur_pub = ec_add(cur_pub, H_i, A_aux, r)
            neg_mH = ec_neg(ec_mul(m, H_i, A_aux, r), r)
            if baby_cache is not None:
                baby_cache[cache_key] = (baby_by_x, neg_mH, baby_x_list)

        # Register all baby-step x-labels as compared labels in BSGS phase
        O.set_phase("bsgs")
        for Ix in baby_x_list:
            O.mark_cmp(Ix)

        k_mod_qe = 0
        R_cur = R_sub
        q_pow = 1
        for digit_idx in range(e):
            O.set_phase("aux_ops")
            exp_push = q ** (e - 1 - digit_idx)
            T = R_cur if exp_push == 1 else imp_jac_mul(O, exp_push, R_cur, A_aux)

            O.set_phase("bsgs")
            if T is None:
                d_j = 0
            elif q == 2:
                d_j = 1
            else:
                d_j = None
                g_pts = []
                cur_T = T
                for g in range(g_max):
                    if cur_T is None:
                        d_j = (g * m) % q
                        break
                    g_pts.append((g, cur_T))
                    if g + 1 < g_max:
                        cur_T = imp_jac_add_pub(O, cur_T, neg_mH, A_aux)

                if d_j is None:
                    L = len(g_pts)
                    Zs = [pt[2] for _, pt in g_pts]
                    pre = [Zs[0]]
                    for idx in range(1, L):
                        pre.append(O.cdh(pre[-1], Zs[idx]))
                    inv_acc = imp_inv(O, pre[-1])
                    inv_Zs = [None] * L
                    for idx in range(L - 1, 0, -1):
                        inv_Zs[idx] = O.cdh(inv_acc, pre[idx - 1])
                        inv_acc = O.cdh(inv_acc, Zs[idx])
                    inv_Zs[0] = inv_acc

                    for idx, (g, (Xg, Yg, _)) in enumerate(g_pts):
                        iz = inv_Zs[idx]
                        iz2 = O.cdh(iz, iz)
                        x_aff = O.cdh(Xg, iz2)
                        O.mark_cmp(x_aff)
                        cands = baby_by_x.get(x_aff)
                        if cands:
                            iz3 = O.cdh(iz2, iz)
                            y_aff = O.cdh(Yg, iz3)
                            for j, Iy in cands:
                                if O.eq(y_aff, Iy):
                                    d_j = (g * m + j) % q
                                    break
                        if d_j is not None:
                            break
                assert d_j is not None

            k_mod_qe += d_j * q_pow
            if digit_idx + 1 < e and d_j != 0:
                O.set_phase("aux_ops")
                sub_pub = ec_neg(ec_mul(d_j * q_pow, G_i, A_aux, r), r)
                R_cur = imp_jac_add_pub(O, R_cur, sub_pub, A_aux)
            q_pow *= q

        rems.append(k_mod_qe)
        mods.append(qe)

    k_rec = crt_combine(rems, mods)
    R_pub = ec_mul(k_rec, G_aux, A_aux, r)
    assert R_pub is not None
    n_rec = (R_pub[0] - delta) % r
    assert ec_mul(n_rec, O.P, O.a, O.p) == O.Q

    d_embed = O.phase_max_deg["embed"]
    d_aux = O.phase_max_deg["aux_ops"]
    d_bsgs = O.phase_max_deg["bsgs"]
    d_max = max(d_embed, d_aux, d_bsgs)
    d_eff = min(d_max, r - 1)
    t_cmp = len(O.all_cmp_labels)
    ct2 = t_cmp * (t_cmp + 1) // 2

    # Check R15.1 inequality for BOTH unreduced formal d_max AND field-reduced d_eff = min(d_max, r-1)
    assert d_max * ct2 >= r - 1
    assert d_eff * ct2 >= r - 1

    return n_rec, {
        "delta": delta,
        "total_cdh": O.total_cdh,
        "cdh_embed": O.phase_cdh["embed"],
        "cdh_aux_ops": O.phase_cdh["aux_ops"],
        "cdh_bsgs": O.phase_cdh["bsgs"],
        "t_cmp": t_cmp,
        "t_cmp_embed": len(O.phase_cmp_labels["embed"]),
        "t_cmp_aux_ops": len(O.phase_cmp_labels["aux_ops"]),
        "t_cmp_bsgs": len(O.phase_cmp_labels["bsgs"]),
        "t_created": len(O.all_created_labels),
        "d_embed": d_embed,
        "d_embed_over_r": round(d_embed / r, 4),
        "d_aux_bits": d_aux.bit_length(),
        "d_bsgs_bits": d_bsgs.bit_length(),
        "d_max_bits": d_max.bit_length(),
        "d_eff": d_eff,
        "r15_formal_holds": True,
        "r15_eff_holds": True,
        "r15_eff_slack": round((d_eff * ct2) / (r - 1), 2),
        "r15_formal_log10_slack": round(math.log10(d_max) + math.log10(ct2) - math.log10(r - 1), 2),
        "first_gt_1024": O.first_gt_1024,
        "first_ge_r": O.first_ge_r,
    }


# ---------- Degree-1 Control (Group Operations Only, Batch-Inverted BSGS) ----------

def batch_ec_add_same_step(pts, step, a: int, p: int):
    """Add public affine point `step = (sx, sy)` to a batch of affine points using 1 modular inversion."""
    sx, sy = step
    n = len(pts)
    dens = []
    pre = []
    acc = 1
    for pt in pts:
        if pt is None:
            d = 1
        elif pt[0] == sx:
            d = (2 * pt[1]) % p if (pt[1] + sy) % p != 0 else 1
        else:
            d = (sx - pt[0]) % p
        dens.append(d)
        acc = (acc * d) % p
        pre.append(acc)
    inv_acc = pow(acc, -1, p)
    out = [None] * n
    for i in range(n - 1, -1, -1):
        inv_d = (inv_acc * pre[i - 1]) % p if i > 0 else inv_acc
        inv_acc = (inv_acc * dens[i]) % p
        pt = pts[i]
        if pt is None:
            out[i] = step
        else:
            x1, y1 = pt
            if x1 == sx:
                if (y1 + sy) % p == 0:
                    out[i] = None
                else:
                    lam = (3 * x1 * x1 + a) * inv_d % p
                    x3 = (lam * lam - 2 * x1) % p
                    out[i] = (x3, (lam * (x1 - x3) - y1) % p)
            else:
                lam = (sy - y1) * inv_d % p
                x3 = (lam * lam - x1 - sx) % p
                out[i] = (x3, (lam * (x1 - x3) - y1) % p)
    return out


def build_bsgs_baby_table(P, a: int, p: int, r: int, batch_size: int = 512):
    """
    Build degree-0 baby-step table {[j]P : 0 <= j < m} with negation symmetry
    (stores m_half = ceil(m/2) + 1 entries keyed by x -> j, checking y sign on hit).
    Actually stores full m = isqrt(r)+1 x-keys using stride-batching so every entry is
    generated strictly by degree-0 group additions (0 oracle products).
    """
    m = math.isqrt(r) + 1
    # Use B parallel lanes separated by stride s_lane = ceil(m / B)
    B = min(batch_size, m)
    stride = (m + B - 1) // B
    lanes = []
    lane_j = []
    for b in range(B):
        j0 = b * stride
        if j0 < m:
            lanes.append(ec_mul(j0, P, a, p))
            lane_j.append(j0)
    B = len(lanes)
    # Key by x -> (j, y_parity) to keep memory compact (< 80 MB even at 40 bits)
    table = {}
    ops = 0
    for step_idx in range(stride):
        for i in range(B):
            j = lane_j[i] + step_idx
            if j < m:
                pt = lanes[i]
                if pt is not None:
                    table[pt[0]] = (j, pt[1] & 1)
        if step_idx + 1 < stride:
            lanes = batch_ec_add_same_step(lanes, P, a, p)
            ops += B
    return table, m, ops


def bsgs_degree1_solve(Q, P, a: int, p: int, r: int, table: dict, m: int, baby_ops: int, batch_size: int = 64):
    """
    Degree-1 control: solve Q = [n]P using ONLY group additions (d_max = 1, 0 CDH calls).
    Returns (n_found, stats_dict).
    """
    if Q is None:
        return 0, {"d_max": 1, "cdh_calls": 0, "baby_ops": baby_ops, "giant_ops": 0, "total_ops": baby_ops, "t_cmp": m + 1}

    g_max = (r + m - 1) // m
    neg_mP = ec_neg(ec_mul(m, P, a, p), p)
    B = min(batch_size, g_max)
    # Start B consecutive giant steps: Q, Q - mP, ..., Q - (B-1)mP
    cur = Q
    lanes = []
    for k in range(B):
        lanes.append(cur)
        if k + 1 < B:
            cur = ec_add(cur, neg_mP, a, p)
    step_B = ec_mul(B, neg_mP, a, p)

    giant_ops = B - 1
    base_g = 0
    found = None
    while base_g < g_max:
        for i, pt in enumerate(lanes):
            g = base_g + i
            if g >= g_max:
                break
            if pt is None:
                found = (g * m) % r
                break
            hit = table.get(pt[0])
            if hit is not None:
                j, y_par = hit
                if (pt[1] & 1) == y_par:
                    cand = (g * m + j) % r
                    if ec_mul(cand, P, a, p) == Q:
                        found = cand
                        break
        if found is not None:
            break
        lanes = batch_ec_add_same_step(lanes, step_B, a, p)
        giant_ops += B
        base_g += B

    assert found is not None and ec_mul(found, P, a, p) == Q
    # Count labels participating in comparisons: m baby labels + giant steps tested (per-run) and worst-case (m + g_max)
    g_tested = min(g_max, base_g + B)
    t_cmp = m + g_tested
    t_worst = m + g_max
    total_ops = baby_ops + giant_ops
    ct2_worst = t_worst * (t_worst + 1) // 2
    assert 1 * ct2_worst >= r - 1
    return found, {
        "d_max": 1,
        "cdh_calls": 0,
        "baby_ops": baby_ops,
        "giant_ops": giant_ops,
        "total_ops": total_ops,
        "t_cmp": t_cmp,
        "t_worst": t_worst,
        "ops_over_sqrt_r": round(total_ops / math.sqrt(r), 4),
        "r15_slack": round(ct2_worst / (r - 1), 4),
    }


def run_all(curves_path: str, n_solves: int = 25, n_ctrl: int = 20, seed: int = 20261217):
    with open(curves_path) as f:
        curves = json.load(f)

    rng = random.Random(seed)
    mw_records = []
    mw_summary = []
    ctrl_records = []
    ctrl_summary = []

    for ci, c in enumerate(curves):
        p, a, b, r, P = c["p"], c["a"], c["b"], c["r"], tuple(c["P"])
        aux = c["aux"]

        # 1. Instrumented Maurer-Wolf solves
        t0 = time.time()
        c_mw = []
        baby_cache = {}
        for sv in range(n_solves):
            n_secret = rng.randrange(1, r)
            O = DegreeInstrumentedOracle(p, a, b, r, P, n_secret, check_invariant=(sv < 2))
            n_rec, diag = maurer_wolf_solve_instrumented(O, aux, baby_cache=baby_cache)
            assert n_rec == n_secret and ec_mul(n_rec, P, a, p) == O.Q
            rec = {"ci": ci, "bits": c["bits"], "sv": sv, "n": n_secret, "n_rec": n_rec, "Qx": O.Q[0], "Qy": O.Q[1], **diag}
            c_mw.append(rec)
            mw_records.append(rec)
        dt_mw = time.time() - t0

        mean = lambda arr, k: sum(x[k] for x in arr) / len(arr)
        mw_row = {
            "ci": ci,
            "bits": c["bits"],
            "r": r,
            "sqrt_r": round(math.sqrt(r), 2),
            "B_max": aux["B_max"],
            "solves": len(c_mw),
            "mean_cdh_total": round(mean(c_mw, "total_cdh"), 1),
            "mean_cdh_embed": round(mean(c_mw, "cdh_embed"), 1),
            "mean_cdh_aux_ops": round(mean(c_mw, "cdh_aux_ops"), 1),
            "mean_cdh_bsgs": round(mean(c_mw, "cdh_bsgs"), 1),
            "mean_t_cmp": round(mean(c_mw, "t_cmp"), 1),
            "mean_t_cmp_embed": round(mean(c_mw, "t_cmp_embed"), 1),
            "mean_t_cmp_aux_ops": round(mean(c_mw, "t_cmp_aux_ops"), 1),
            "mean_t_cmp_bsgs": round(mean(c_mw, "t_cmp_bsgs"), 1),
            "max_d_embed": max(x["d_embed"] for x in c_mw),
            "min_d_embed": min(x["d_embed"] for x in c_mw),
            "max_d_aux_bits": max(x["d_aux_bits"] for x in c_mw),
            "max_d_bsgs_bits": max(x["d_bsgs_bits"] for x in c_mw),
            "max_d_max_bits": max(x["d_max_bits"] for x in c_mw),
            "min_r15_eff_slack": min(x["r15_eff_slack"] for x in c_mw),
            "min_r15_formal_log10_slack": min(x["r15_formal_log10_slack"] for x in c_mw),
            "first_gt_1024_phases": sorted({x["first_gt_1024"]["phase"] for x in c_mw}),
            "first_gt_1024_cdh_range": [min(x["first_gt_1024"]["cdh_call"] for x in c_mw), max(x["first_gt_1024"]["cdh_call"] for x in c_mw)],
            "first_ge_r_phases": sorted({x["first_ge_r"]["phase"] for x in c_mw}),
            "wall_s": round(dt_mw, 2),
        }
        mw_summary.append(mw_row)
        print(
            f"[MW] Curve {ci} ({c['bits']}b): {len(c_mw)}/{len(c_mw)} ok in {dt_mw:.2f}s | "
            f"CDH={mw_row['mean_cdh_total']} t_cmp={mw_row['mean_t_cmp']} | "
            f"d_embed={mw_row['min_d_embed']}..{mw_row['max_d_embed']} (~{mw_row['max_d_embed']/r:.2f}r) "
            f"d_aux_bits={mw_row['max_d_aux_bits']} d_bsgs_bits={mw_row['max_d_bsgs_bits']} | "
            f">2^10 in {mw_row['first_gt_1024_phases']} @ cdh {mw_row['first_gt_1024_cdh_range']} | "
            f"min_eff_slack={mw_row['min_r15_eff_slack']:.1f}x, min_formal_slack=10^{mw_row['min_r15_formal_log10_slack']}"
        )

        # 2. Degree-1 BSGS Control on the EXACT SAME curve
        t1 = time.time()
        table, m, baby_ops = build_bsgs_baby_table(P, a, p, r)
        c_ctrl = []
        n_c = n_ctrl
        for sv in range(n_c):
            n_secret = rng.randrange(1, r)
            Q = ec_mul(n_secret, P, a, p)
            n_rec, cdiag = bsgs_degree1_solve(Q, P, a, p, r, table, m, baby_ops)
            assert n_rec == n_secret and ec_mul(n_rec, P, a, p) == Q
            crec = {"ci": ci, "bits": c["bits"], "sv": sv, "n": n_secret, "n_rec": n_rec, "Qx": Q[0], "Qy": Q[1], **cdiag}
            c_ctrl.append(crec)
            ctrl_records.append(crec)
        dt_ctrl = time.time() - t1
        c_row = {
            "ci": ci,
            "bits": c["bits"],
            "r": r,
            "sqrt_r": round(math.sqrt(r), 2),
            "solves": len(c_ctrl),
            "d_max": 1,
            "cdh_calls": 0,
            "baby_ops": baby_ops,
            "mean_giant_ops": round(mean(c_ctrl, "giant_ops"), 1),
            "mean_total_ops": round(mean(c_ctrl, "total_ops"), 1),
            "mean_ops_over_sqrt_r": round(mean(c_ctrl, "ops_over_sqrt_r"), 4),
            "mean_t_cmp": round(mean(c_ctrl, "t_cmp"), 1),
            "min_r15_slack": min(x["r15_slack"] for x in c_ctrl),
            "wall_s": round(dt_ctrl, 2),
        }
        ctrl_summary.append(c_row)
        print(
            f"[DEG-1 CTRL] Curve {ci} ({c['bits']}b): {len(c_ctrl)}/{len(c_ctrl)} ok in {dt_ctrl:.2f}s | "
            f"d_max=1 cdh=0 | mean_ops={c_row['mean_total_ops']} ({c_row['mean_ops_over_sqrt_r']}*sqrt(r)) | "
            f"t_cmp={c_row['mean_t_cmp']} min_slack={c_row['min_r15_slack']:.3f}x"
        )
        del table

    return {
        "mw_summary": mw_summary,
        "ctrl_summary": ctrl_summary,
        "mw_records": mw_records,
        "ctrl_records": ctrl_records,
    }


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    out = run_all(os.path.join(here, "curves.json"), n_solves=25, n_ctrl=20)
    with open(os.path.join(here, "results.json"), "w") as f:
        json.dump(out, f, indent=1)
    print("ALL DONE! MW solves:", len(out["mw_records"]), "Ctrl solves:", len(out["ctrl_records"]))
