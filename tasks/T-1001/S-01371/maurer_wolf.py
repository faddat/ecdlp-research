#!/usr/bin/env python3
"""
T-1001 (R14 Maurer-Wolf 1/3): End-to-end ECDLP-to-ECCDH reduction via
smooth-order auxiliary elliptic curves E_aux / F_r.

Strict black-box ECCDH oracle boundary:
- The solver ONLY receives public curve parameters (p, a, b, r, P, Q),
  public auxiliary curve parameters (A, B, N, factors, G_aux), and an oracle
  object whose returned values are plain elliptic-curve points (x, y) or None
  on E(F_p).
- The solver NEVER accesses the secret scalar n or any intermediate scalar.
- Equality tests compare plain EC coordinates on E(F_p).
"""
import json
import math
import os
import random
import time


# ---------- Base finite-field and elliptic-curve arithmetic ----------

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


# ---------- Strict Black-Box ECCDH Oracle ----------

class ECCDHOracle:
    """
    Simulates an exact ECCDH oracle O_CDH([u]P, [v]P) = [u*v mod r]P
    on <P> <= E(F_p) of prime order r, returning ONLY raw points on E(F_p).
    Tracks exact O_CDH query counts separated by reduction phase.
    """

    def __init__(self, p: int, a: int, b: int, r: int, P, n_secret: int, check_invariant: bool = False):
        self.p = p
        self.a = a
        self.b = b
        self.r = r
        self.P = tuple(P)
        self.Q = ec_mul(n_secret, self.P, a, p)
        self._check_invariant = check_invariant
        # Private log table (never exposed to solver)
        self.__pt_to_log = {None: 0, self.P: 1, self.Q: n_secret % r}
        self._phase = "init"
        self.phase_cdh = {"embed": 0, "aux_ops": 0, "bsgs": 0, "other": 0}
        self.phase_ec_adds = {"embed": 0, "aux_ops": 0, "bsgs": 0, "other": 0}
        self.total_cdh = 0

    def set_phase(self, phase: str):
        self._phase = phase if phase in self.phase_cdh else "other"

    def _register(self, pt, log_val: int):
        log_val %= self.r
        if self._check_invariant:
            assert ec_mul(log_val, self.P, self.a, self.p) == pt
        self.__pt_to_log[pt] = log_val
        return pt

    def const(self, c: int):
        c %= self.r
        pt = ec_mul(c, self.P, self.a, self.p)
        self.phase_ec_adds[self._phase] += max(1, c.bit_length())
        return self._register(pt, c)

    def add(self, U, V):
        pt = ec_add(U, V, self.a, self.p)
        self.phase_ec_adds[self._phase] += 1
        return self._register(pt, self.__pt_to_log[U] + self.__pt_to_log[V])

    def neg(self, U):
        pt = ec_neg(U, self.p)
        return self._register(pt, -self.__pt_to_log[U])

    def sub(self, U, V):
        return self.add(U, self.neg(V))

    def smul(self, c: int, U):
        c %= self.r
        pt = ec_mul(c, U, self.a, self.p)
        self.phase_ec_adds[self._phase] += max(1, c.bit_length())
        return self._register(pt, c * self.__pt_to_log[U])

    def cdh(self, U, V):
        self.total_cdh += 1
        self.phase_cdh[self._phase] += 1
        prod = (self.__pt_to_log[U] * self.__pt_to_log[V]) % self.r
        pt = ec_mul(prod, self.P, self.a, self.p)
        return self._register(pt, prod)


# ---------- Implicit F_r Arithmetic using ONLY Group Ops + O_CDH ----------

def imp_pow(O: ECCDHOracle, U, k: int):
    """Compute I(x^k) from U = I(x) for k >= 0 via binary square-and-multiply."""
    if k == 0:
        return O.P
    if U is None:
        return None
    bits = k.bit_length()
    R = U
    for i in range(bits - 2, -1, -1):
        R = O.cdh(R, R)
        if (k >> i) & 1:
            R = O.cdh(R, U)
    return R


def imp_inv(O: ECCDHOracle, U):
    """Compute I(x^{-1}) = I(x^{r-2}) for nonzero U = I(x)."""
    assert U is not None, "implicit inversion of zero"
    return imp_pow(O, U, O.r - 2)


def imp_sqrt(O: ECCDHOracle, Z, non_residue: int):
    """
    Given Z = I(z) known to be a nonzero quadratic residue mod r,
    compute I(y) such that y^2 = z mod r using implicit Tonelli-Shanks.
    """
    r = O.r
    if r % 4 == 3:
        return imp_pow(O, Z, (r + 1) // 4)
    # Write r - 1 = q * 2^s with q odd
    q, s = r - 1, 0
    while q % 2 == 0:
        q //= 2
        s += 1
    # Compute Z^{(q-1)/2} once; then R = Z^{(q+1)/2} = Z * Z^{(q-1)/2}, t = Z^q = R * Z^{(q-1)/2}
    zq_half = imp_pow(O, Z, (q - 1) // 2)
    R = O.cdh(Z, zq_half)
    t = O.cdh(R, zq_half)
    c = pow(non_residue, q, r)
    m = s
    while t != O.P:
        # Find smallest i in 1..m-1 such that t^{2^i} == 1 (i.e. == O.P)
        i = 0
        tt = t
        while tt != O.P:
            tt = O.cdh(tt, tt)
            i += 1
            assert i < m, "input was not a quadratic residue"
        b_pub = pow(c, 1 << (m - i - 1), r)
        b2_pub = (b_pub * b_pub) % r
        R = O.smul(b_pub, R)      # 0 CDH calls!
        t = O.smul(b2_pub, t)     # 0 CDH calls!
        c = b2_pub
        m = i
    return R


# ---------- Implicit Jacobian Arithmetic on E_aux / F_r ----------

def imp_jac_dbl(O: ECCDHOracle, Pt, A_aux: int):
    """Jacobian doubling on E_aux / F_r: 9 CDH calls."""
    if Pt is None:
        return None
    X1, Y1, Z1 = Pt
    if Y1 is None:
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


def imp_jac_add_affine_imp(O: ECCDHOracle, P1, P2_aff, A_aux: int):
    """Mixed addition: Jacobian P1 + implicit affine P2 (Z2=1): 12 CDH calls."""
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
    if H is None:
        if R_val is None:
            return imp_jac_dbl(O, P1, A_aux)
        return None
    HH = O.cdh(H, H)
    HHH = O.cdh(H, HH)
    V = O.cdh(X1, HH)
    X3 = O.sub(O.sub(O.cdh(R_val, R_val), HHH), O.smul(2, V))
    Y3 = O.sub(O.cdh(R_val, O.sub(V, X3)), O.cdh(Y1, HHH))
    Z3 = O.cdh(Z1, H)
    return (X3, Y3, Z3)


def imp_jac_add(O: ECCDHOracle, P1, P2, A_aux: int):
    """General Jacobian addition P1 + P2: 16 CDH calls."""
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
    if H is None:
        if R_val is None:
            return imp_jac_dbl(O, P1, A_aux)
        return None
    HH = O.cdh(H, H)
    HHH = O.cdh(H, HH)
    V = O.cdh(U1, HH)
    X3 = O.sub(O.sub(O.cdh(R_val, R_val), HHH), O.smul(2, V))
    Y3 = O.sub(O.cdh(R_val, O.sub(V, X3)), O.cdh(S1, HHH))
    Z3 = O.cdh(H, O.cdh(Z1, Z2))
    return (X3, Y3, Z3)


def imp_jac_add_pub(O: ECCDHOracle, P1, P2_pub, A_aux: int):
    """Mixed addition: implicit Jacobian P1 + PUBLIC affine P2_pub = (x2, y2): 9 CDH calls."""
    if P2_pub is None:
        return P1
    if P1 is None:
        return (O.const(P2_pub[0]), O.const(P2_pub[1]), O.P)
    X1, Y1, Z1 = P1
    x2, y2 = P2_pub
    Z1Z1 = O.cdh(Z1, Z1)
    U2 = O.smul(x2, Z1Z1)          # 0 CDH
    Z1Z1Z1 = O.cdh(Z1, Z1Z1)
    S2 = O.smul(y2, Z1Z1Z1)        # 0 CDH
    H = O.sub(U2, X1)
    R_val = O.sub(S2, Y1)
    if H is None:
        if R_val is None:
            return imp_jac_dbl(O, P1, A_aux)
        return None
    HH = O.cdh(H, H)
    HHH = O.cdh(H, HH)
    V = O.cdh(X1, HH)
    X3 = O.sub(O.sub(O.cdh(R_val, R_val), HHH), O.smul(2, V))
    Y3 = O.sub(O.cdh(R_val, O.sub(V, X3)), O.cdh(Y1, HHH))
    Z3 = O.cdh(Z1, H)
    return (X3, Y3, Z3)


def imp_jac_mul(O: ECCDHOracle, k: int, Pt, A_aux: int, is_affine: bool = False):
    """Scalar multiplication [k]Pt in implicit Jacobian coordinates."""
    if k == 0 or Pt is None:
        return None
    R = None
    if is_affine:
        # Left-to-right double-and-add uses mixed affine addition (12 CDH instead of 16)
        P_aff = (Pt[0], Pt[1])
        for i in range(k.bit_length() - 1, -1, -1):
            if R is not None:
                R = imp_jac_dbl(O, R, A_aux)
            if (k >> i) & 1:
                R = imp_jac_add_affine_imp(O, R, P_aff, A_aux)
        return R
    # Standard left-to-right binary ladder
    for i in range(k.bit_length() - 1, -1, -1):
        if R is not None:
            R = imp_jac_dbl(O, R, A_aux)
        if (k >> i) & 1:
            R = imp_jac_add(O, R, Pt, A_aux)
    return R


# ---------- Complete Maurer-Wolf ECDLP-to-ECCDH Reduction ----------

def crt_combine(remainders, moduli):
    x = 0
    M = 1
    for a_i, m_i in zip(remainders, moduli):
        inv_M = pow(M, -1, m_i)
        t = ((a_i - x) * inv_M) % m_i
        x += M * t
        M *= m_i
    return x % M


def maurer_wolf_solve(O: ECCDHOracle, aux_curve: dict, baby_cache: dict = None):
    """
    Solve Q = [n]P in <P> (prime order r) using ONLY group operations in <P>
    and calls to O.cdh, via smooth-order auxiliary elliptic curve E_aux / F_r.
    Returns (n_recovered, diagnostics_dict).
    """
    r = O.r
    A_aux = aux_curve["A"]
    B_aux = aux_curve["B"]
    N = aux_curve["N"]
    G_aux = tuple(aux_curve["G"])
    factors = aux_curve["factors"]

    # Public quadratic non-residue mod r (for Tonelli-Shanks when r = 1 mod 4)
    non_res = 2
    while pow(non_res, (r - 1) // 2, r) != r - 1:
        non_res += 1

    # ---- Phase 1: Shift search + Legendre test + Implicit Tonelli-Shanks embedding ----
    O.set_phase("embed")
    delta = 0
    I_A = O.const(A_aux)
    I_B = O.const(B_aux)
    X_imp = None
    Y_imp = None
    shift_tries = 0
    while True:
        shift_tries += 1
        X_cand = O.add(O.Q, O.const(delta)) if delta > 0 else O.Q
        # Compute Z = X^3 + A*X + B implicitly
        X2 = O.cdh(X_cand, X_cand)
        X3 = O.cdh(X2, X_cand)
        Z = O.add(O.add(X3, O.smul(A_aux, X_cand)), I_B)
        if Z is None:
            # 2-torsion point (X, 0) on E_aux!
            X_imp, Y_imp = X_cand, None
            break
        leg = imp_pow(O, Z, (r - 1) // 2)
        if leg == O.P:
            Y_imp = imp_sqrt(O, Z, non_res)
            X_imp = X_cand
            break
        delta += 1

    R_imp = (X_imp, Y_imp, O.P)

    # ---- Phase 2: Implicit Pohlig-Hellman product tree on E_aux(F_r) ----
    O.set_phase("aux_ops")
    # Build (q, e, q^e) list
    pe_list = [(q, e, q ** e) for q, e in factors]

    # Product tree to compute R_i = [N / q_i^{e_i}] R_imp in O(log(#factors) * log N) ops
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

    # ---- Phase 3: Prime-power lifting + Batch-inverted Implicit BSGS ----
    rems = []
    mods = []
    for (q, e, qe), R_sub in sub_pts:
        G_i = ec_mul(N // qe, G_aux, A_aux, r)
        H_i = ec_mul(q ** (e - 1), G_i, A_aux, r)

        # Precompute public baby-step table for prime subgroup <H_i> (0 CDH calls!)
        m = math.isqrt(q)
        if m * m < q:
            m += 1
        g_max = (q + m - 1) // m

        cache_key = (r, A_aux, B_aux, q, H_i)
        if baby_cache is not None and cache_key in baby_cache:
            baby_by_x, neg_mH = baby_cache[cache_key]
        else:
            O.set_phase("bsgs")
            baby_by_x = {}
            cur_pub = None
            for j in range(m):
                if cur_pub is not None:
                    Ix = O.const(cur_pub[0])
                    Iy = O.const(cur_pub[1])
                    baby_by_x.setdefault(Ix, []).append((j, Iy))
                cur_pub = ec_add(cur_pub, H_i, A_aux, r)
            neg_mH = ec_neg(ec_mul(m, H_i, A_aux, r), r)
            if baby_cache is not None:
                baby_cache[cache_key] = (baby_by_x, neg_mH)

        # Lift base-q digits d_0, ..., d_{e-1}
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
                # Generate giant steps T_0, ..., T_{g_max-1} via mixed public addition (9 CDH each)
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
                    # Montgomery batch inversion of all Z coordinates in g_pts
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
                        cands = baby_by_x.get(x_aff)
                        if cands:
                            iz3 = O.cdh(iz2, iz)
                            y_aff = O.cdh(Yg, iz3)
                            for j, Iy in cands:
                                if y_aff == Iy:
                                    d_j = (g * m + j) % q
                                    break
                        if d_j is not None:
                            break
                assert d_j is not None, f"BSGS failed for prime q={q}"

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
    assert ec_mul(n_rec, O.P, O.a, O.p) == O.Q, "Recovered discrete log failed [n]P == Q!"

    return n_rec, {
        "delta": delta,
        "shift_tries": shift_tries,
        "k_aux": k_rec,
        "total_cdh": O.total_cdh,
        "cdh_embed": O.phase_cdh["embed"],
        "cdh_aux_ops": O.phase_cdh["aux_ops"],
        "cdh_bsgs": O.phase_cdh["bsgs"],
        "ec_adds": sum(O.phase_ec_adds.values()),
    }


def run_benchmark(curves_path: str, n_solves_per_curve: int = 50, seed: int = 20261217):
    with open(curves_path) as f:
        curves = json.load(f)

    rng = random.Random(seed)
    all_records = []
    summary = []

    for ci, c in enumerate(curves):
        t0 = time.time()
        p, a, b, r, P = c["p"], c["a"], c["b"], c["r"], tuple(c["P"])
        aux = c["aux"]
        # Check invariant on first 3 solves per curve to prove oracle integrity
        c_recs = []
        baby_cache = {}
        for sv in range(n_solves_per_curve):
            n_secret = rng.randrange(1, r)
            O = ECCDHOracle(p, a, b, r, P, n_secret, check_invariant=(sv < 3))
            n_rec, diag = maurer_wolf_solve(O, aux, baby_cache=baby_cache)
            assert n_rec == n_secret
            assert ec_mul(n_rec, P, a, p) == O.Q
            rec = {
                "ci": ci,
                "bits": c["bits"],
                "sv": sv,
                "n": n_secret,
                "n_rec": n_rec,
                "Qx": O.Q[0],
                "Qy": O.Q[1],
                **diag,
            }
            c_recs.append(rec)
            all_records.append(rec)

        dt = time.time() - t0
        mean = lambda k: sum(x[k] for x in c_recs) / len(c_recs)
        sum_e_sqrt_q = sum(e * math.sqrt(q) for q, e in aux["factors"])
        log2r = math.log2(r)
        s_row = {
            "ci": ci,
            "bits": c["bits"],
            "r": r,
            "sqrt_r": round(math.sqrt(r), 2),
            "B_max": aux["B_max"],
            "sum_e_sqrt_q": round(sum_e_sqrt_q, 2),
            "log2_r_sq": round(log2r * log2r, 1),
            "solves": len(c_recs),
            "verified": len(c_recs),
            "mean_delta": round(mean("delta"), 2),
            "mean_cdh_total": round(mean("total_cdh"), 1),
            "min_cdh_total": min(x["total_cdh"] for x in c_recs),
            "max_cdh_total": max(x["total_cdh"] for x in c_recs),
            "mean_cdh_embed": round(mean("cdh_embed"), 1),
            "mean_cdh_aux_ops": round(mean("cdh_aux_ops"), 1),
            "mean_cdh_bsgs": round(mean("cdh_bsgs"), 1),
            "ratio_cdh_over_sqrt_r": round(mean("total_cdh") / math.sqrt(r), 5),
            "ratio_cdh_over_theory": round(mean("total_cdh") / (log2r * log2r + sum_e_sqrt_q), 3),
            "wall_s": round(dt, 2),
        }
        summary.append(s_row)
        print(
            f"Curve {ci} ({c['bits']}b, B={aux['B_max']}): {len(c_recs)}/{len(c_recs)} ok in {dt:.2f}s | "
            f"CDH mean={s_row['mean_cdh_total']} (embed={s_row['mean_cdh_embed']}, aux={s_row['mean_cdh_aux_ops']}, bsgs={s_row['mean_cdh_bsgs']}) | "
            f"sqrt(r)={s_row['sqrt_r']} | CDH/sqrt(r)={s_row['ratio_cdh_over_sqrt_r']:.5f}"
        )
    return summary, all_records


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    summary, records = run_benchmark(os.path.join(here, "curves.json"), n_solves_per_curve=50)
    with open(os.path.join(here, "results.json"), "w") as f:
        json.dump({"summary": summary, "records": records}, f, indent=1)
    print("DONE, total verified:", len(records))
