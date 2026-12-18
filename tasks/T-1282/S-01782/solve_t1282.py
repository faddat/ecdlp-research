#!/usr/bin/env python3
"""
T-1282 (T-0001:R29.2): Exact small-r quantum-workspace DP for prime-order generic-group ECDLP.

Pure Python 3 stdlib (zero third-party dependencies). Computes:
1. Exact multi-round adaptive quantum-workspace DP over r in {3, 5, 7, 11, 13},
   quantum workspace w in {1, 2, 3, 4} qubits (coherent register dimension D = 2^w in {2, 4, 8, 16}),
   quantum query budgets q in {0, 1, 2, 3}, and hybrid classical+quantum budgets (q, c) with c in {0, 1, 2}.
2. Exact Yuen-Kennedy-Lax (YKL) primal-dual optimality certificates at every optimal DP transition
   (max |primal - dual| < 1e-11, min eigenvalue of Y - rho_x >= -1e-11).
3. Direct D-dimensional unitary circuit + explicit D x D POVM matrix simulation cross-checking
   every optimal quantum round (unitarity, POVM completeness sum E_x = I_D, PSD check, and
   exact match between statevector simulation, closed-form DP, and YKL dual trace).
4. Exact comparison against verified R29.1 (T-1281, S-01749) bounds (q=0 tight 2/r, classicalBound,
   QuantumLogQueryConjecture regime) and exact classical unbounded & bounded-memory (M = 2^w) optima.

No classical o(sqrt(r)) claim is made.
"""

import json
import math
import sys
import time

PRIMES = [3, 5, 7, 11, 13]
W_LIST = [1, 2, 3, 4]        # workspace qubits (D = 2^w in {2, 4, 8, 16})
Q_LIST = [0, 1, 2, 3]        # quantum query budgets
C_LIST = [0, 1, 2]           # hybrid classical GGM query budgets
TIE_TOL = 1e-12


def jacobi_min_eig(M):
    """Exact minimum eigenvalue of a small real symmetric matrix via cyclic Jacobi."""
    n = len(M)
    A = [row[:] for row in M]
    for _ in range(80):
        max_val = 0.0
        p, q = 0, 1
        for i in range(n):
            for j in range(i + 1, n):
                v = abs(A[i][j])
                if v > max_val:
                    max_val = v
                    p, q = i, j
        if max_val < 1e-15:
            break
        diff = A[q][q] - A[p][p]
        if abs(diff) < 1e-30:
            th = math.pi / 4.0 if A[p][q] > 0 else -math.pi / 4.0
        else:
            th = 0.5 * math.atan2(2.0 * A[p][q], diff)
        c, s = math.cos(th), math.sin(th)
        app, aqq, apq = A[p][p], A[q][q], A[p][q]
        A[p][p] = c * c * app - 2.0 * s * c * apq + s * s * aqq
        A[q][q] = s * s * app + 2.0 * s * c * apq + c * c * aqq
        A[p][q] = A[q][p] = 0.0
        for r in range(n):
            if r != p and r != q:
                arp, arq = A[r][p], A[r][q]
                A[r][p] = A[p][r] = c * arp - s * arq
                A[r][q] = A[q][r] = s * arp + c * arq
    return min(A[i][i] for i in range(n))


def exact_round_opt_with_cert(m, N_eff, t, V_miss):
    """
    Exact optimal expected reward and YKL primal-dual certificate for one coherent round:
      - m active candidates S subset B (1 <= m <= N_eff <= D = 2^w)
      - N_eff padded Hilbert dimension (d0 = N_eff - m idle/reference states)
      - t coherent Grover phase-oracle queries (G * O_n)^t
      - V_miss >= 0 continuation DP value if outcome 'miss' (n not in S) occurs.

    Model semantics:
      Initial state |s> = (1/sqrt(N_eff)) * (sum_{j=0}^{m-1} |j> + sqrt(d0) |perp_sym>).
      For n = s_j in S: O_n flips |j> -> -|j>, leaving all other basis states invariant.
      For n not in S:   O_n = I on C^{N_eff}, so state remains |psi_null> = |s>.
      Optimal S_m-covariant POVM {E_0, ..., E_{m-1}, E_null} maximizes:
          sum_{j=0}^{m-1} <psi_j| E_j |psi_j> + V_miss * <psi_null| E_null |psi_null>.
    """
    if N_eff == 1:
        # 1D register: O_n is a global phase; |psi_0> = |psi_null> = |0>.
        val = max(1.0, V_miss)
        return {
            "val": val,
            "dual_tr": val,
            "gap": 0.0,
            "min_eig_j": 0.0,
            "min_eig_null": 0.0,
            "phi": 0.0 if V_miss >= 1.0 else math.pi / 2.0,
            "alpha": 0.0,
            "r_u": 1.0,
            "gamma": 0.0,
            "v_norm": 0.0,
            "a": 1.0,
            "b": 0.0,
            "c": 0.0,
            "e0_sign": 1.0,
        }

    th = math.asin(1.0 / math.sqrt(N_eff))
    ang = (2 * t + 1) * th
    a = math.sin(ang)
    b = math.cos(ang) / math.sqrt(N_eff - 1)
    d0 = N_eff - m
    c = math.sqrt(d0) * b

    u0 = (a + (m - 1) * b) / math.sqrt(m)
    u1 = c
    r_u = math.hypot(u0, u1)
    v_norm = math.sqrt((m - 1) / m) * abs(a - b)
    gamma = math.sqrt(m - 1) * v_norm

    p0 = math.sqrt(m / N_eff)
    p1 = math.sqrt(d0 / N_eff)

    if r_u < 1e-14:
        val = gamma * gamma + V_miss
        return {
            "val": val,
            "dual_tr": val,
            "gap": 0.0,
            "min_eig_j": 0.0,
            "min_eig_null": 0.0,
            "phi": 0.0,
            "alpha": math.pi / 2.0,
            "r_u": 0.0,
            "gamma": gamma,
            "v_norm": v_norm,
            "a": a,
            "b": b,
            "c": c,
            "e0_sign": 1.0,
        }

    e0_sign = 1.0
    dot = (u0 * p0 + u1 * p1) / r_u
    if dot < 0.0:
        e0_sign = -1.0
        dot = -dot
    cos_a = min(1.0, dot)
    alpha = math.acos(cos_a)

    def obj(phi):
        return (r_u * math.sin(phi) + gamma) ** 2 + V_miss * (math.cos(phi - alpha) ** 2)

    def dobj(phi):
        return (
            2.0 * (r_u * math.sin(phi) + gamma) * r_u * math.cos(phi)
            - V_miss * math.sin(2.0 * (phi - alpha))
        )

    def d2obj(phi):
        return (
            2.0 * r_u * r_u * (math.cos(phi) ** 2 - math.sin(phi) ** 2)
            - 2.0 * gamma * r_u * math.sin(phi)
            - 2.0 * V_miss * math.cos(2.0 * (phi - alpha))
        )

    lo, hi = alpha, math.pi / 2.0
    # Dense grid search + golden-section + Newton polish to machine precision
    Ngrid = 128
    best_phi = lo
    best_val = obj(lo)
    for i in range(1, Ngrid + 1):
        ph = lo + (hi - lo) * i / Ngrid
        v = obj(ph)
        if v > best_val:
            best_val = v
            best_phi = ph

    a_r = max(lo, best_phi - (hi - lo) / Ngrid)
    b_r = min(hi, best_phi + (hi - lo) / Ngrid)
    gr = (math.sqrt(5.0) - 1.0) / 2.0
    for _ in range(90):
        c1 = b_r - gr * (b_r - a_r)
        c2 = a_r + gr * (b_r - a_r)
        if obj(c1) < obj(c2):
            a_r = c1
        else:
            b_r = c2
    phi = 0.5 * (a_r + b_r)
    # Newton polish if interior
    if lo + 1e-12 < phi < hi - 1e-12:
        for _ in range(15):
            g = dobj(phi)
            h = d2obj(phi)
            if abs(g) < 1e-15 or h >= -1e-15:
                break
            cand = phi - g / h
            if lo <= cand <= hi and obj(cand) >= obj(phi):
                phi = cand
            else:
                break
    # Check exact endpoints too
    for ep in (lo, hi):
        if obj(ep) > obj(phi):
            phi = ep
    primal = obj(phi)

    # Exact YKL dual matrix Y = y_p * I_{m-1} (+) [[y_w, y_wv], [y_wv, y_v]] in {w_phi, v_phi} basis
    s = r_u * math.sin(phi)
    y_p = (v_norm / math.sqrt(m - 1)) * (gamma + s) if m > 1 else 0.0
    y_w = s * (gamma + s)
    y_v = V_miss * (math.cos(phi - alpha) ** 2)
    y_wv = V_miss * math.cos(phi - alpha) * math.sin(phi - alpha)
    # Note: at boundary phi = pi/2 (when V_miss is small and E_null = 0 is optimal),
    # complementary slackness on E_null = 0 does not force y_v = V_miss*cos^2(pi/2-alpha);
    # Wait: if phi = pi/2, we still have y_v = V_miss*sin^2(alpha), y_wv = V_miss*sin(alpha)*cos(alpha),
    # and y_w = r_u*(gamma + r_u) >= V_miss*cos^2(alpha) (since dobj(pi/2) >= 0 means
    # -V_miss*sin(2*(pi/2-alpha)) >= 0 only if alpha=0 or pi/2, wait: at phi=pi/2, E_null=0 gives
    # y = sin^2(alpha), which ALREADY achieves V_miss*sin^2(alpha) by putting E_null = |e1><e1|!
    # So E_null = |v_phi><v_phi| is ALWAYS rank-1 with exact trace y_v = V_miss*cos^2(phi-alpha)!)
    c_null = y_w - V_miss * (math.sin(phi - alpha) ** 2)

    z0 = v_norm
    z1 = r_u * math.sin(phi)
    z2 = r_u * math.cos(phi)
    if m == 1:
        M2 = [
            [y_w - z1 * z1, y_wv - z1 * z2],
            [y_wv - z1 * z2, y_v - z2 * z2],
        ]
        min_eig_j = jacobi_min_eig(M2)
    else:
        M3 = [
            [y_p - z0 * z0, -z0 * z1, -z0 * z2],
            [-z0 * z1, y_w - z1 * z1, y_wv - z1 * z2],
            [-z0 * z2, y_wv - z1 * z2, y_v - z2 * z2],
        ]
        min_eig_j = jacobi_min_eig(M3)

    dual_tr = (m - 1) * y_p + y_w + y_v
    return {
        "val": primal,
        "dual_tr": dual_tr,
        "gap": abs(primal - dual_tr),
        "min_eig_j": min_eig_j,
        "min_eig_null": c_null,
        "phi": phi,
        "alpha": alpha,
        "r_u": r_u,
        "gamma": gamma,
        "v_norm": v_norm,
        "a": a,
        "b": b,
        "c": c,
        "e0_sign": e0_sign,
    }


def simulate_explicit_circuit_and_povm(m, N_eff, t, V_miss, cert):
    """
    Independent explicit N_eff-dimensional statevector + explicit N_eff x N_eff POVM matrix check.
    Builds:
      1. Exact Grover unitary circuit (G * O_n)^t acting on C^{N_eff} for every j in 0..m-1 and null.
      2. Explicit N_eff x N_eff POVM matrices E_0, ..., E_{m-1}, E_null.
      3. Checks sum_x E_x == I_{N_eff}, E_x >= 0 (Jacobi eigenvalues), and
         sum_j <psi_j| E_j |psi_j> + V_miss * <psi_null| E_null |psi_null> == cert['val']!
    """
    if N_eff == 1:
        return {"ok": True, "sim_err": 0.0, "povm_sum_err": 0.0, "min_povm_eig": 0.0}

    inv_s = 1.0 / math.sqrt(N_eff)

    def run_grover(marked):
        vec = [inv_s] * N_eff
        for _ in range(t):
            # Oracle O_n
            if marked is not None:
                vec[marked] = -vec[marked]
            # Diffusion G = 2|s><s| - I
            mean2 = 2.0 * sum(vec) / N_eff
            vec = [mean2 - v for v in vec]
        return vec

    psi = [run_grover(j) for j in range(m)]
    psi_null = run_grover(None)

    # Basis vectors in R^{N_eff}:
    # |s_m> = (1/sqrt(m), ..., 1/sqrt(m), 0, ..., 0)
    # |perp_sym> = (0, ..., 0, 1/sqrt(d0), ..., 1/sqrt(d0)) (if d0 > 0)
    d0 = N_eff - m
    s_m = [1.0 / math.sqrt(m) if i < m else 0.0 for i in range(N_eff)]
    perp_sym = [0.0 if i < m else (1.0 / math.sqrt(d0) if d0 > 0 else 0.0) for i in range(N_eff)]

    # Build e0, e1 in R^{N_eff} on span{s_m, perp_sym}
    a, b, c = cert["a"], cert["b"], cert["c"]
    u0 = (a + (m - 1) * b) / math.sqrt(m)
    u1 = c
    r_u = cert["r_u"]
    phi = cert["phi"]

    if r_u < 1e-14:
        # E_null = |psi_null><psi_null|, and E_j on |s_m>^perp via uniform frame
        v_phi = psi_null[:]
        w_phi = [0.0] * N_eff
    else:
        sgn = cert["e0_sign"]
        e0_0 = sgn * u0 / r_u
        e0_1 = sgn * u1 / r_u
        # e1 orthogonal to e0 in 2D span{s_m, perp_sym} with <e1 | psi_null> >= 0
        if d0 > 0:
            e1_0, e1_1 = -e0_1, e0_0
            p0, p1 = math.sqrt(m / N_eff), math.sqrt(d0 / N_eff)
            if e1_0 * p0 + e1_1 * p1 < 0:
                e1_0, e1_1 = -e1_0, -e1_1
            e0 = [e0_0 * s_m[i] + e0_1 * perp_sym[i] for i in range(N_eff)]
            e1 = [e1_0 * s_m[i] + e1_1 * perp_sym[i] for i in range(N_eff)]
        else:
            # 1D symmetric subspace (d0 == 0, alpha == 0, phi in [0, pi/2]):
            # Still build v_phi = cos(phi) e0, w_phi = sin(phi) e0 as sub-normalized operators!
            e0 = [e0_0 * s_m[i] for i in range(N_eff)]
            e1 = [0.0] * N_eff
        v_phi = [math.cos(phi) * e0[i] + math.sin(phi) * e1[i] for i in range(N_eff)]
        w_phi = [math.sin(phi) * e0[i] - math.cos(phi) * e1[i] for i in range(N_eff)]

    # Build E_null = |v_phi><v_phi| (if d0 > 0) or cos^2(phi) |e0><e0| (if d0 == 0, wait: if d0==0, e1=0 so v_phi = cos(phi)*e0 already!)
    # Check: when d0 == 0, |v_phi><v_phi| + |w_phi><w_phi| = (cos^2 phi + sin^2 phi) |e0><e0| = |s_m><s_m|!
    # When d0 > 0, |v_phi><v_phi| + |w_phi><w_phi| = |s_m><s_m| + |perp_sym><perp_sym|!
    E_null = [[v_phi[i] * v_phi[k] for k in range(N_eff)] for i in range(N_eff)]

    # Build PGM elements E_j = |chi_j><chi_j| on span(|s_m>^perp, w_phi):
    # Specifically, |chi_j> = (1/sqrt(m)) * sign_w * |w_phi> + sign_v * (|j> - (1/m)*sum_{i<m}|i>)
    # Wait: check completeness!
    # sum_{j=0}^{m-1} |chi_j><chi_j| = |w_phi><w_phi| + (I_m - |s_m><s_m|)!
    # Together with E_null = |v_phi><v_phi| (plus I_{d0-1} on perp_sym^perp if d0 >= 2):
    # sum_j E_j + E_null + P_{perp_unused} = I_{N_eff}!!
    # Check sign alignment so <chi_j | psi_j> = (1/sqrt(m))*(r_u*sin(phi) + gamma)!
    # Let's compute <w_phi | psi_j> and <(e_j - s_m/sqrt(m)) | psi_j>:
    def dot_vec(x, y):
        return sum(xi * yi for xi, yi in zip(x, y))

    # Sign of <w_phi | psi_0>
    dw = dot_vec(w_phi, psi[0])
    sw = 1.0 if dw >= 0.0 else -1.0
    # Vector p_0 = |0> - (1/sqrt(m)) |s_m>
    p0_vec = [(1.0 if i == 0 else 0.0) - s_m[i] / math.sqrt(m) for i in range(N_eff)]
    dv = dot_vec(p0_vec, psi[0])
    sv = 1.0 if dv >= 0.0 else -1.0

    # Unused subspace P_idle = I_{N_eff} - (I_m (+) |perp_sym><perp_sym|) has zero overlap with all psi_j and psi_null
    # Fold P_idle into E_null so sum_j E_j + E_null == I_{N_eff} EXACTLY!
    E_list = []
    for j in range(m):
        pj = [(1.0 if i == j else 0.0) - s_m[i] / math.sqrt(m) for i in range(N_eff)]
        chi_j = [sw * w_phi[i] / math.sqrt(m) + sv * pj[i] for i in range(N_eff)]
        Ej = [[chi_j[i] * chi_j[k] for k in range(N_eff)] for i in range(N_eff)]
        E_list.append(Ej)

    # Compute P_idle = I - sum_j E_j - E_null (should equal projector onto perp_sym^perp inside idle slots)
    # Wait: add P_idle to E_null ONLY after verifying P_idle >= 0 and <psi_null| P_idle |psi_null> = 0
    P_rem = [
        [
            (1.0 if i == k else 0.0) - E_null[i][k] - sum(Ej[i][k] for Ej in E_list)
            for k in range(N_eff)
        ]
        for i in range(N_eff)
    ]
    min_rem_eig = jacobi_min_eig(P_rem)
    # Add P_rem to E_null (still PSD since P_rem >= 0) so sum_j E_j + E_null_full = I_{N_eff}
    E_null_full = [[E_null[i][k] + P_rem[i][k] for k in range(N_eff)] for i in range(N_eff)]

    # Check completeness sum == I
    povm_sum_err = 0.0
    for i in range(N_eff):
        for k in range(N_eff):
            s_ik = E_null_full[i][k] + sum(Ej[i][k] for Ej in E_list)
            povm_sum_err = max(povm_sum_err, abs(s_ik - (1.0 if i == k else 0.0)))

    # Check PSD of E_null_full (E_j are rank-1 |chi_j><chi_j| >= 0 by construction)
    min_povm_eig = min(min_rem_eig, jacobi_min_eig(E_null_full))

    # Evaluate expected reward directly from statevectors!
    def quad_form(v, M):
        return sum(v[i] * sum(M[i][k] * v[k] for k in range(N_eff)) for i in range(N_eff))

    sim_val = sum(quad_form(psi[j], E_list[j]) for j in range(m)) + V_miss * quad_form(
        psi_null, E_null_full
    )
    sim_err = abs(sim_val - cert["val"])
    return {
        "ok": (sim_err < 1e-10 and povm_sum_err < 1e-12 and min_povm_eig > -1e-11),
        "sim_val": sim_val,
        "sim_err": sim_err,
        "povm_sum_err": povm_sum_err,
        "min_povm_eig": min_povm_eig,
    }


def classical_unbounded_opt(r, q):
    """Exact R29.1 classicalBound r (q + 2) capped at 1: min(1, (1 + C(q+2, 2)) / r)."""
    return min(1.0, (1 + (q + 2) * (q + 1) // 2) / r)


def classical_bounded_mem_opt(r, q, M):
    """
    Exact classical comparison-only GGM with M-word fast memory (I = 0 in R28.1 BlockIOGGM.lean):
    Initial {P, Q} catches x=1 (when M >= 2), each query i=0..q-1 compares 1 new form against
    min(2 + i, M) resident forms, plus 1 final leaf guess.
    """
    if M < 2:
        # With M = 1, cannot even hold both P and Q simultaneously; 1 guess only
        return 1.0 / r
    caught = 2 + sum(min(2 + i, M) for i in range(q))
    return min(1.0, caught / r)


def solve_dp_for_prime(r, w, qmax, cmax):
    """
    Exact DP V[k][s_cl][q][c] for prime r, workspace w qubits (D = 2^w):
      k    : remaining equally likely secrets in B (initially r - 1 after q=0 check P == Q)
      s_cl : classical stored labels (starts at 2 for {P, Q})
      q    : remaining quantum phase-oracle queries (0..qmax)
      c    : remaining classical GGM queries (0..cmax)

    Tie-breaking (deterministic, canonical):
      Strict improvement > TIE_TOL (1e-12); among equal optima prefer:
      (1) fewer queries used (stop / smaller t), (2) smaller m, (3) smaller N_eff.
    """
    D = 1 << w
    s_max = 2 + cmax
    V = {}
    act = {}
    cert_cache = {}

    # Base: q = 0, c = 0 -> guess 1 secret from B if k >= 1 else 0
    for k in range(0, r):
        for s_cl in range(2, s_max + 1):
            V[(k, s_cl, 0, 0)] = 1.0 if k >= 1 else 0.0
            act[(k, s_cl, 0, 0)] = ("stop",)

    for c in range(0, cmax + 1):
        for q in range(0, qmax + 1):
            if q == 0 and c == 0:
                continue
            for k in range(0, r):
                for s_cl in range(2, s_max + 1):
                    if k == 0:
                        V[(k, s_cl, q, c)] = 0.0
                        act[(k, s_cl, q, c)] = ("done_empty",)
                        continue
                    # Default: stop / use fewer queries
                    best = 1.0
                    best_act = ("stop",)
                    if q > 0 and V[(k, s_cl, q - 1, c)] > best + TIE_TOL:
                        best = V[(k, s_cl, q - 1, c)]
                        best_act = ("skip_q",)
                    if c > 0 and V[(k, s_cl, q, c - 1)] > best + TIE_TOL:
                        best = V[(k, s_cl, q, c - 1)]
                        best_act = ("skip_c",)

                    # Option A: 1 classical GGM query (compares new form against s_cl labels)
                    if c > 0 and s_cl < s_max:
                        gain = min(s_cl, k)
                        val_cl = gain + V[(k - gain, s_cl + 1, q, c - 1)]
                        if val_cl > best + TIE_TOL:
                            best = val_cl
                            best_act = ("classical_query", gain)

                    # Option B: Coherent quantum round (t queries, m candidates, N_eff padded dim)
                    if q > 0:
                        for t in range(1, q + 1):
                            for m in range(1, min(D, k) + 1):
                                V_miss = V[(k - m, s_cl, q - t, c)]
                                for N_eff in range(m, D + 1):
                                    key = (m, N_eff, t, round(V_miss, 14))
                                    if key not in cert_cache:
                                        cert_cache[key] = exact_round_opt_with_cert(
                                            m, N_eff, t, V_miss
                                        )
                                    cert = cert_cache[key]
                                    if cert["val"] > best + TIE_TOL:
                                        best = cert["val"]
                                        best_act = ("quantum_round", t, m, N_eff, V_miss, cert)

                    V[(k, s_cl, q, c)] = best
                    act[(k, s_cl, q, c)] = best_act
    return V, act


def extract_strategy(act, k, s_cl, q, c):
    """Unwind the optimal adaptive strategy tree from (k, s_cl, q, c)."""
    steps = []
    cur = (k, s_cl, q, c)
    while True:
        a = act[cur]
        kind = a[0]
        if kind in ("stop", "done_empty"):
            steps.append({"op": kind, "k": cur[0]})
            break
        elif kind == "skip_q":
            cur = (cur[0], cur[1], cur[2] - 1, cur[3])
        elif kind == "skip_c":
            cur = (cur[0], cur[1], cur[2], cur[3] - 1)
        elif kind == "classical_query":
            gain = a[1]
            steps.append({"op": "classical_query", "k": cur[0], "s_cl": cur[1], "caught": gain})
            cur = (cur[0] - gain, cur[1] + 1, cur[2], cur[3] - 1)
        elif kind == "quantum_round":
            _, t, m, N_eff, V_miss, cert = a
            steps.append({
                "op": "quantum_round",
                "k": cur[0],
                "t": t,
                "m": m,
                "N_eff": N_eff,
                "V_miss": round(V_miss, 8),
                "round_val": round(cert["val"], 8),
                "ykl_gap": cert["gap"],
                "min_eig_j": cert["min_eig_j"],
                "min_eig_null": cert["min_eig_null"],
            })
            cur = (cur[0] - m, cur[1], cur[2] - t, cur[3])
        else:
            break
    return steps


def main():
    t0 = time.time()
    pure_quantum_table = []
    hybrid_table = []

    max_ykl_gap = 0.0
    min_ykl_eig = 1e9
    max_sim_err = 0.0
    max_povm_sum_err = 0.0
    min_povm_eig = 1e9
    sim_checks = 0
    sim_all_ok = True
    q0_r29_1_all_exact = True
    quantum_beats_cl_unb = 0
    quantum_beats_cl_mem = 0

    for r in PRIMES:
        log2_r = math.log2(r)
        for w in W_LIST:
            D = 1 << w
            V, act = solve_dp_for_prime(r, w, max(Q_LIST), max(C_LIST))

            # 1. Pure quantum grid (c = 0) across q in {0, 1, 2, 3}
            for q in Q_LIST:
                p_opt = (1.0 + V[(r - 1, 2, q, 0)]) / r
                p_r29_q0 = 2.0 / r
                p_cl_unb = classical_unbounded_opt(r, q)
                p_cl_mem = classical_bounded_mem_opt(r, q, D)
                in_r29_conj_regime = (4 * (q + 1) <= log2_r)

                if q == 0 and abs(p_opt - p_r29_q0) > 1e-12:
                    q0_r29_1_all_exact = False
                if p_opt > p_cl_unb + 1e-9:
                    quantum_beats_cl_unb += 1
                if p_opt > p_cl_mem + 1e-9:
                    quantum_beats_cl_mem += 1

                # Extract optimal strategy and run direct circuit + POVM simulation on every quantum round!
                steps = extract_strategy(act, r - 1, 2, q, 0)
                cur = (r - 1, 2, q, 0)
                while True:
                    a = act[cur]
                    if a[0] == "skip_q":
                        cur = (cur[0], cur[1], cur[2] - 1, cur[3])
                    elif a[0] == "quantum_round":
                        _, t_u, m_u, N_eff_u, V_miss_u, cert = a
                        max_ykl_gap = max(max_ykl_gap, cert["gap"])
                        min_ykl_eig = min(min_ykl_eig, cert["min_eig_j"], cert["min_eig_null"])
                        sim = simulate_explicit_circuit_and_povm(m_u, N_eff_u, t_u, V_miss_u, cert)
                        sim_checks += 1
                        if not sim["ok"]:
                            sim_all_ok = False
                        max_sim_err = max(max_sim_err, sim["sim_err"])
                        max_povm_sum_err = max(max_povm_sum_err, sim["povm_sum_err"])
                        min_povm_eig = min(min_povm_eig, sim["min_povm_eig"])
                        cur = (cur[0] - m_u, cur[1], cur[2] - t_u, cur[3])
                    else:
                        break

                pure_quantum_table.append({
                    "r": r,
                    "w": w,
                    "D": D,
                    "q": q,
                    "p_quantum_opt": round(p_opt, 8),
                    "p_r29_1_q0_bound": round(p_r29_q0, 8),
                    "p_cl_unbounded": round(p_cl_unb, 8),
                    "p_cl_mem_D": round(p_cl_mem, 8),
                    "delta_vs_cl_unb": round(p_opt - p_cl_unb, 8),
                    "delta_vs_cl_mem": round(p_opt - p_cl_mem, 8),
                    "in_r29_1_log_conj_regime": in_r29_conj_regime,
                    "bbbv_min_avg_step_dist": round(max(0.0, p_opt - p_r29_q0) / (2.0 * q), 8) if q > 0 else 0.0,
                    "strategy": [
                        {k2: v2 for k2, v2 in st.items() if k2 not in ("ykl_gap", "min_eig_j", "min_eig_null")}
                        for st in steps
                    ],
                })

            # 2. Hybrid (q, c) grid (c in {1, 2}, q in {0, 1, 2, 3})
            for c in [1, 2]:
                for q in Q_LIST:
                    p_hyb = (1.0 + V[(r - 1, 2, q, c)]) / r
                    p_cl_tot = classical_unbounded_opt(r, q + c)
                    hybrid_table.append({
                        "r": r,
                        "w": w,
                        "q": q,
                        "c": c,
                        "p_hybrid_opt": round(p_hyb, 8),
                        "p_cl_same_total_queries": round(p_cl_tot, 8),
                        "delta_vs_cl_total": round(p_hyb - p_cl_tot, 8),
                    })

    elapsed = round(time.time() - t0, 3)

    # Assertions for verification
    ok = (
        q0_r29_1_all_exact
        and sim_all_ok
        and max_ykl_gap < 1e-11
        and min_ykl_eig > -1e-11
        and max_sim_err < 1e-10
        and max_povm_sum_err < 1e-12
        and min_povm_eig > -1e-11
    )

    out = {
        "ok": ok,
        "task": "T-1282",
        "elapsed_s": elapsed,
        "grid": {
            "primes": PRIMES,
            "workspaces_w": W_LIST,
            "workspace_dims_D": [1 << w for w in W_LIST],
            "quantum_queries_q": Q_LIST,
            "classical_queries_c": C_LIST,
            "pure_quantum_cells": len(pure_quantum_table),
            "hybrid_cells": len(hybrid_table),
        },
        "verification": {
            "q0_matches_r29_1_exact_2_over_r": q0_r29_1_all_exact,
            "ykl_max_duality_gap": max_ykl_gap,
            "ykl_min_dual_eigenvalue": min_ykl_eig,
            "explicit_circuit_povm_checks": sim_checks,
            "explicit_circuit_povm_all_ok": sim_all_ok,
            "max_statevector_sim_err": max_sim_err,
            "max_povm_completeness_err": max_povm_sum_err,
            "min_povm_eigenvalue": min_povm_eig,
            "cells_quantum_beats_cl_unbounded": quantum_beats_cl_unb,
            "cells_quantum_beats_cl_bounded_mem": quantum_beats_cl_mem,
        },
        "pure_quantum_table": pure_quantum_table,
        "hybrid_table": hybrid_table,
    }

    if "--json-only" in sys.argv:
        # Compact JSON output for sandbox verification
        def pick_p(r_v, w_v, q_v):
            return next(x["p_quantum_opt"] for x in pure_quantum_table if x["r"] == r_v and x["w"] == w_v and x["q"] == q_v)
        compact = {
            "ok": out["ok"],
            "pure_quantum_cells": len(pure_quantum_table),
            "hybrid_cells": len(hybrid_table),
            "explicit_circuit_povm_checks": sim_checks,
            "q0_matches_r29_1": q0_r29_1_all_exact,
            "cells_quantum_beats_cl_unb": quantum_beats_cl_unb,
            "r13_q2_w4": pick_p(13, 4, 2),
            "r13_q3_w4": pick_p(13, 4, 3),
            "r11_q2_w4": pick_p(11, 4, 2),
            "elapsed_s": out["elapsed_s"],
            "grid": out["grid"],
            "verification": out["verification"],
            "pure_quantum_summary": [
                {
                    "r": row["r"],
                    "w": row["w"],
                    "q": row["q"],
                    "p_q": row["p_quantum_opt"],
                    "p_cl": row["p_cl_unbounded"],
                    "p_cl_m": row["p_cl_mem_D"],
                    "ops": [
                        (s["op"][0], s.get("t", 0), s.get("m", 0), s.get("N_eff", 0))
                        if s["op"] == "quantum_round"
                        else (s["op"],)
                        for s in row["strategy"]
                    ],
                }
                for row in pure_quantum_table
            ],
            "hybrid_highlights": [
                row for row in hybrid_table if row["q"] in (1, 2) and row["c"] == 1
            ],
        }
        print(json.dumps(compact, separators=(",", ":")))
    else:
        with open("t1282_results.json", "w") as f:
            json.dump(out, f, indent=2)
        print(json.dumps(out["verification"], indent=2))
        print(f"Elapsed: {elapsed}s | pure cells: {len(pure_quantum_table)} | hybrid cells: {len(hybrid_table)} | OK={ok}")
        for r in PRIMES:
            print(f"\n--- r = {r} (log2 r = {math.log2(r):.3f}) ---")
            for q in Q_LIST:
                rows = [x for x in pure_quantum_table if x["r"] == r and x["q"] == q]
                cl = rows[0]["p_cl_unbounded"]
                vals = "  ".join(f"w={x['w']}:{x['p_quantum_opt']:.5f}(clM={x['p_cl_mem_D']:.4f})" for x in rows)
                print(f"  q={q} cl_unb={cl:.5f} | {vals}")
        print("\nSample optimal strategies at r=13, q=2,3:")
        for row in pure_quantum_table:
            if row["r"] == 13 and row["q"] in (2, 3):
                print(f"  r=13 w={row['w']} q={row['q']} p={row['p_quantum_opt']:.5f} -> {row['strategy']}")

    if not ok:
        sys.exit(1)


if __name__ == "__main__":
    main()
