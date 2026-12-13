#!/usr/bin/env python3
"""
T-0672: Abelian Commutativity and Polya A_{s-1} Root-Lattice Green's Function Law
for Finite-s r-Adding Pollard Rho (pure stdlib Python).

Four pillars:
1. Exact Polya A_{s-1} root-lattice Green's function G(p) via rescaled binomial
   convolution + asymptotic tail, verifying Watson's exact FCC formula at s=4,
   the delta_Polya(s) = 1/(2s^2) + 7/(4s^3) + O(s^-4) expansion, and the matched-CS
   discriminator skew5=[0.4, 0.15^4] vs uniform s=4 (both sum p_i^2 = 0.25).
2. Causal commutativity-breaking ablation at N=65537 comparing abelian translations
   (x + M_i), non-commuting affine maps (a_i*x + b_i), and independent random
   bijections (pi_i) across s in {3, 4, 6, 8} + skew5.
3. Recurrence phase transition at s=3 (2D A_2 recurrent, c_emp^2 ~ (3*sqrt(3)/(8*pi))*ln(N))
   vs s=4 (3D A_3 transient, flat sqrt(G(4)) = 1.33899) and non-commuting affine s=3
   across 12, 14, 16, 18, 20-bit primes.
4. Real prime-order elliptic curve E(F_p) verification (16-bit and 18-bit ordinary
   D=11 curves, Montgomery batch inversion) for uniform s in {3, 4, 6, 8, 16} plus
   skew4 and matched-CS skew5.
"""

import json
import math
import random
import time


# ---------------------------------------------------------------------------
# Pillar 1: Exact Polya A_{s-1} Root-Lattice Green's Function G(p)
# ---------------------------------------------------------------------------

def polya_green(probs, K=250):
    """Compute exact P(W_k = 0) for k=0..K via rescaled binomial convolution
    and add exact local-CLT tail for s >= 4."""
    s = len(probs)
    lg = [math.lgamma(k + 1) for k in range(K + 1)]
    R = [1.0] * (K + 1)
    q = probs[0]
    for m in range(1, s):
        pm = probs[m]
        qn = q + pm
        lam = q / qn
        oml = pm / qn
        l_lam = math.log(lam)
        l_oml = math.log(oml)
        R_new = [0.0] * (K + 1)
        R_new[0] = 1.0
        for k in range(1, K + 1):
            lgk = lg[k]
            acc = 0.0
            for j in range(k + 1):
                lp = lgk - lg[j] - lg[k - j] + j * l_lam + (k - j) * l_oml
                if lp > -35.0:
                    acc += math.exp(2.0 * lp) * R[j]
            R_new[k] = acc
        R = R_new
        q = qn

    prod_p = 1.0
    for p in probs:
        prod_p *= p
    C_asymp = 1.0 / ((4.0 * math.pi) ** ((s - 1) / 2.0) * math.sqrt(prod_p))
    if s >= 4:
        tail = C_asymp / (((s - 3) / 2.0) * ((K + 0.5) ** ((s - 3) / 2.0)))
        G = sum(R) + tail
        return G, C_asymp, R
    return None, C_asymp, R


# ---------------------------------------------------------------------------
# Pillar 2 & 3: Abstract Group / Non-Commuting Walk Simulators
# ---------------------------------------------------------------------------

def run_abstract_walk(N, probs, mode, trials, seed):
    """Run independent trials of first-collision step count for:
    - mode == 'abel':   x -> (x + M[b]) % N
    - mode == 'affine': x -> (A[b] * x + B[b]) % N
    - mode == 'biject': x -> pi_b(x) (lazy random bijections)
    Returns (c_emp, se_c, mean_steps).
    """
    rng = random.Random(seed)
    s = len(probs)
    # Build integer CDF out of 1000 for fast exact sampling
    cdf = []
    acc = 0
    for p in probs:
        acc += int(round(p * 1000))
        cdf.append(acc)
    cdf[-1] = 1000
    is_unif = all(abs(p - 1.0 / s) < 1e-9 for p in probs)

    norm = math.sqrt(math.pi * N / 2.0)
    sum_c = 0.0
    sum_c2 = 0.0

    for _ in range(trials):
        if mode == 'abel':
            M = [rng.randrange(1, N) for _ in range(s)]
        elif mode == 'affine':
            A = [rng.randrange(2, N) for _ in range(s)]
            B = [rng.randrange(1, N) for _ in range(s)]
        elif mode == 'biject':
            maps = [{} for _ in range(s)]
            used = [set() for _ in range(s)]

        x = rng.randrange(N)
        seen = {x}
        steps = 0
        while True:
            # Since x is guaranteed fresh (not previously exited), h(x) is fresh i.i.d.
            if is_unif:
                b = rng.randrange(s)
            else:
                u = rng.randrange(1000)
                b = 0
                while u >= cdf[b]:
                    b += 1

            if mode == 'abel':
                nx = (x + M[b]) % N
            elif mode == 'affine':
                nx = (A[b] * x + B[b]) % N
            elif mode == 'biject':
                m = maps[b]
                u_set = used[b]
                while True:
                    cand = rng.randrange(N)
                    if cand not in u_set:
                        u_set.add(cand)
                        m[x] = cand
                        nx = cand
                        break
            steps += 1
            if nx in seen:
                c = steps / norm
                sum_c += c
                sum_c2 += c * c
                break
            seen.add(nx)
            x = nx

    mean_c = sum_c / trials
    var_c = max(0.0, sum_c2 / trials - mean_c * mean_c)
    se_c = math.sqrt(var_c / trials)
    return mean_c, se_c, mean_c * norm


# ---------------------------------------------------------------------------
# Pillar 4: Real Prime-Order Elliptic Curves (D=11, Montgomery Batch Inv)
# ---------------------------------------------------------------------------

def is_prime(n: int) -> bool:
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n == p:
            return True
        if n % p == 0:
            return False
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if a >= n:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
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
        lam = ((3 * x1 * x1 + a) * pow(2 * y1, -1, p)) % p
    else:
        lam = ((y2 - y1) * pow(x2 - x1, -1, p)) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def ec_mul(k: int, P, a: int, p: int):
    R = None
    A = P
    while k > 0:
        if k & 1:
            R = ec_add(R, A, a, p)
        A = ec_add(A, A, a, p)
        k >>= 1
    return R


def generate_prime_order_curve_d11(bits: int):
    """Verified ordinary prime-order curve (D=11, j=-32768 not in {0,1728}, h=1)."""
    j_inv = -32768
    target = 1 << (bits - 1)
    y0 = int(math.isqrt(4 * target // 11))
    if y0 % 2 == 0:
        y0 += 1
    for y in range(y0, y0 + 4000, 2):
        for t in range(1, 200, 2):
            num = t * t + 11 * y * y
            if num % 4 != 0:
                continue
            p = num // 4
            if p.bit_length() != bits or not is_prime(p):
                continue
            for sign in (-1, 1):
                r = p + 1 + sign * t
                if r == p or not is_prime(r):
                    continue
                k_j = (j_inv * pow(1728 - j_inv, -1, p)) % p
                for c in range(1, 20):
                    a = (3 * k_j * c * c) % p
                    b = (2 * k_j * c * c * c) % p
                    if (4 * pow(a, 3, p) + 27 * pow(b, 2, p)) % p == 0:
                        continue
                    for x in range(1, 50):
                        rhs = (pow(x, 3, p) + a * x + b) % p
                        if pow(rhs, (p - 1) // 2, p) == 1:
                            if p % 4 == 3:
                                yG = pow(rhs, (p + 1) // 4, p)
                            else:
                                q_ts = p - 1
                                s_ts = 0
                                while q_ts % 2 == 0:
                                    q_ts //= 2
                                    s_ts += 1
                                z = 2
                                while pow(z, (p - 1) // 2, p) != p - 1:
                                    z += 1
                                m_ts = s_ts
                                c_ts = pow(z, q_ts, p)
                                t_ts = pow(rhs, q_ts, p)
                                r_ts = pow(rhs, (q_ts + 1) // 2, p)
                                while t_ts != 1:
                                    ii = 1
                                    tmp = (t_ts * t_ts) % p
                                    while tmp != 1:
                                        tmp = (tmp * tmp) % p
                                        ii += 1
                                    b_ts = pow(c_ts, 1 << (m_ts - ii - 1), p)
                                    m_ts = ii
                                    c_ts = (b_ts * b_ts) % p
                                    t_ts = (t_ts * c_ts) % p
                                    r_ts = (r_ts * b_ts) % p
                                yG = r_ts
                            G = (x, yG)
                            if ec_mul(r, G, a, p) is None and ec_mul(2, G, a, p) is not None:
                                return p, a, b, r, G
    raise RuntimeError(f"No D=11 curve found for {bits} bits")


def run_ec_rho_batched(p, a, r, G, probs, trials, seed, W=50):
    """Run independent real affine EC r-adding Pollard rho trials using
    Montgomery batch inversion (W parallel independent instances per batch)."""
    rng = random.Random(seed)
    s = len(probs)
    # Build lookup table of size 200 for fast exact partition hash
    table = []
    for idx, pr in enumerate(probs):
        cnt = int(round(pr * 200))
        table.extend([idx] * cnt)
    while len(table) < 200:
        table.append(s - 1)
    table = table[:200]
    tlen = len(table)

    norm = math.sqrt(math.pi * r / 2.0)
    sum_c = 0.0
    sum_c2 = 0.0
    done = 0

    while done < trials:
        cur_w = min(W, trials - done)
        pts = []
        steps_list = []
        seen_list = []
        Ms = []
        salts = []
        for _ in range(cur_w):
            k0 = rng.randrange(1, r)
            P0 = ec_mul(k0, G, a, p)
            M_pts = [ec_mul(rng.randrange(1, r), G, a, p) for _ in range(s)]
            pts.append(P0)
            steps_list.append(0)
            seen_list.append({P0})
            Ms.append(M_pts)
            salts.append((rng.randrange(1, 1 << 30) | 1, rng.randrange(1 << 30)))

        active = list(range(cur_w))
        while active:
            # Batch compute slopes for all active walks
            dx_list = []
            dy_list = []
            m_pts_step = []
            special = []
            normal_idx = []

            for idx in active:
                P = pts[idx]
                s_mul, s_add = salts[idx]
                # Hash both x and y cleanly into 0..199
                hval = ((P[0] * s_mul + P[1] * 3 + s_add) >> 7) % tlen
                b = table[hval]
                Q = Ms[idx][b]
                if P[0] == Q[0]:
                    special.append((idx, P, Q))
                else:
                    normal_idx.append(idx)
                    dx_list.append((Q[0] - P[0]) % p)
                    dy_list.append((Q[1] - P[1]) % p)
                    m_pts_step.append(Q)

            # Montgomery batch inversion for normal_idx
            n_norm = len(normal_idx)
            if n_norm > 0:
                prods = [0] * n_norm
                prods[0] = dx_list[0]
                for i in range(1, n_norm):
                    prods[i] = (prods[i - 1] * dx_list[i]) % p
                inv_all = pow(prods[-1], -1, p)
                invs = [0] * n_norm
                for i in range(n_norm - 1, 0, -1):
                    invs[i] = (inv_all * prods[i - 1]) % p
                    inv_all = (inv_all * dx_list[i]) % p
                invs[0] = inv_all

                for i in range(n_norm):
                    idx = normal_idx[i]
                    x1, y1 = pts[idx]
                    x2 = m_pts_step[i][0]
                    lam = (dy_list[i] * invs[i]) % p
                    x3 = (lam * lam - x1 - x2) % p
                    y3 = (lam * (x1 - x3) - y1) % p
                    pts[idx] = (x3, y3)

            for idx, P, Q in special:
                nxt = ec_add(P, Q, a, p)
                if nxt is None:
                    # Rare hit on O; restart step to G
                    nxt = G
                pts[idx] = nxt

            new_active = []
            for idx in active:
                steps_list[idx] += 1
                P = pts[idx]
                if P in seen_list[idx]:
                    c = steps_list[idx] / norm
                    sum_c += c
                    sum_c2 += c * c
                else:
                    seen_list[idx].add(P)
                    new_active.append(idx)
            active = new_active

        done += cur_w

    mean_c = sum_c / trials
    var_c = max(0.0, sum_c2 / trials - mean_c * mean_c)
    se_c = math.sqrt(var_c / trials)
    return mean_c, se_c


def ols_fit(xs, ys):
    n = len(xs)
    mx = sum(xs) / n
    my = sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    slope = sxy / sxx
    intercept = my - slope * mx
    ss_res = sum((y - (intercept + slope * x)) ** 2 for x, y in zip(xs, ys))
    ss_tot = sum((y - my) ** 2 for y in ys)
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else 1.0
    return slope, intercept, r2


def main():
    t0 = time.time()

    # =========================================================================
    # PILLAR 1: Exact Polya Green's Function G(p) & Watson FCC Formula
    # =========================================================================
    print("=== PILLAR 1: EXACT POLYA A_{s-1} ROOT-LATTICE GREEN'S FUNCTION ===")
    G_fcc_watson = 9.0 * (math.gamma(1.0 / 3.0) ** 6) / ((2.0 ** (14.0 / 3.0)) * (math.pi ** 4))
    G4_watson = (4.0 / 3.0) * G_fcc_watson
    c4_watson = math.sqrt(G4_watson)
    a2_slope_theory = (3.0 * math.sqrt(3.0)) / (8.0 * math.pi)  # d(c^2)/d(ln N)

    unif_theory = {}
    for s in [3, 4, 6, 8, 12, 16]:
        probs = [1.0 / s] * s
        G, C_th, R = polya_green(probs, K=250)
        c_cs = math.sqrt(s / (s - 1.0))
        if G is not None:
            cp = math.sqrt(G)
            dp = cp - c_cs
            asymp_23 = 1.0 / (2.0 * s * s) + 7.0 / (4.0 * s * s * s)
            unif_theory[s] = {
                "G": round(G, 6),
                "c_polya": round(cp, 6),
                "c_cs": round(c_cs, 6),
                "delta_polya": round(dp, 6),
                "asymp_order3": round(asymp_23, 6),
            }
            print(f"  s={s:2d}: G={G:.6f}, sqrt(G)={cp:.6f}, c_cs={c_cs:.6f}, "
                  f"delta_P={dp:+.6f}, 1/(2s^2)+7/(4s^3)={asymp_23:+.6f}")
        else:
            unif_theory[s] = {
                "recurrent": True,
                "C_A2": round(C_th, 6),
                "slope_lnN": round(a2_slope_theory, 6),
                "c_cs": round(c_cs, 6),
            }
            print(f"  s= 3: RECURRENT (A_2), C_A2={C_th:.6f}, d(c^2)/d(ln N)={a2_slope_theory:.6f}")

    G4_conv = unif_theory[4]["G"]
    watson_err = abs(G4_conv - G4_watson)
    print(f"  Watson FCC check: (4/3)*G_FCC={G4_watson:.8f}, conv={G4_conv:.8f}, err={watson_err:.2e}")

    skew_defs = {
        "skew4": [0.4, 0.2, 0.2, 0.2],
        "skew5_matched_cs": [0.4, 0.15, 0.15, 0.15, 0.15],
    }
    skew_theory = {}
    for name, probs in skew_defs.items():
        G, _, _ = polya_green(probs, K=250)
        sum_p2 = sum(p * p for p in probs)
        c_cs = 1.0 / math.sqrt(1.0 - sum_p2)
        cp = math.sqrt(G)
        skew_theory[name] = {
            "probs": probs,
            "sum_p2": round(sum_p2, 6),
            "G": round(G, 6),
            "c_polya": round(cp, 6),
            "c_cs": round(c_cs, 6),
            "delta_polya": round(cp - c_cs, 6),
        }
        print(f"  {name:16s}: sum_p2={sum_p2:.4f}, c_cs={c_cs:.6f}, sqrt(G)={cp:.6f}, delta_P={cp - c_cs:+.6f}")

    # =========================================================================
    # PILLAR 2: Causal Commutativity-Breaking Ablation (N = 65537)
    # =========================================================================
    print("\n=== PILLAR 2: CAUSAL COMMUTATIVITY-BREAKING ABLATION (N=65537, 7000 trials/cell) ===")
    N_abl = 65537
    trials_abl = 7000
    ablation = {}
    max_biject_err = 0.0
    for s in [3, 4, 6, 8]:
        probs = [1.0 / s] * s
        c_cs = math.sqrt(s / (s - 1.0))
        row = {}
        for mode in ["biject", "affine", "abel"]:
            cm, se, _ = run_abstract_walk(N_abl, probs, mode, trials_abl, seed=2000 + s * 100 + len(mode))
            row[mode] = {"c": round(cm, 5), "se": round(se, 5), "delta": round(cm - c_cs, 5)}
            if mode == "biject":
                max_biject_err = max(max_biject_err, abs(cm - c_cs))
        ablation[f"s={s}"] = row
        print(f"  s={s}: biject={row['biject']['c']:.4f} (d={row['biject']['delta']:+.4f}), "
              f"affine={row['affine']['c']:.4f} (d={row['affine']['delta']:+.4f}), "
              f"abel={row['abel']['c']:.4f} (d={row['abel']['delta']:+.4f}) | c_cs={c_cs:.4f}")

    # Matched-CS skew5 vs unif s=4 in abel & biject
    skew5_abl = {}
    for mode in ["biject", "abel"]:
        cm, se, _ = run_abstract_walk(N_abl, skew_defs["skew5_matched_cs"], mode, trials_abl, seed=5555 + len(mode))
        skew5_abl[mode] = {"c": round(cm, 5), "se": round(se, 5)}
    ablation["skew5_matched_cs"] = skew5_abl
    print(f"  skew5_matched_cs (c_cs=1.1547): biject={skew5_abl['biject']['c']:.4f}, "
          f"abel={skew5_abl['abel']['c']:.4f} (Polya={skew_theory['skew5_matched_cs']['c_polya']:.4f})")

    # =========================================================================
    # PILLAR 3: s=3 Recurrence Phase Transition vs s=4 Transience (12b..20b)
    # =========================================================================
    print("\n=== PILLAR 3: s=3 RECURRENCE PHASE TRANSITION vs s=4 TRANSIENCE (12b..20b) ===")
    primes_phase = [(12, 4099), (14, 16411), (16, 65537), (18, 262147), (20, 1048583)]
    phase_s3_abel = []
    phase_s4_abel = []
    phase_s3_affine = []
    for bits, Np in primes_phase:
        tr_ab = 2500 if bits <= 18 else 1500
        tr_af = 2000 if bits <= 18 else 1000
        c3, se3, _ = run_abstract_walk(Np, [1/3, 1/3, 1/3], "abel", tr_ab, seed=3000 + bits)
        c4, se4, _ = run_abstract_walk(Np, [1/4]*4, "abel", tr_ab, seed=4000 + bits)
        c3a, se3a, _ = run_abstract_walk(Np, [1/3, 1/3, 1/3], "affine", tr_af, seed=5000 + bits)
        lnN = math.log(Np)
        phase_s3_abel.append((bits, Np, lnN, c3, se3, c3 * c3))
        phase_s4_abel.append((bits, Np, lnN, c4, se4, c4 * c4))
        phase_s3_affine.append((bits, Np, lnN, c3a, se3a, c3a * c3a))
        print(f"  {bits}b (N={Np:7d}): abel_s3={c3:.4f} (c^2={c3*c3:.4f}), "
              f"abel_s4={c4:.4f}, affine_s3={c3a:.4f}")

    s3_slope, s3_int, s3_r2 = ols_fit([x[2] for x in phase_s3_abel], [x[5] for x in phase_s3_abel])
    s4_slope, s4_int, s4_r2 = ols_fit([x[2] for x in phase_s4_abel], [x[3] for x in phase_s4_abel])
    s3a_slope, _, _ = ols_fit([x[2] for x in phase_s3_affine], [x[5] for x in phase_s3_affine])
    s4_mean = sum(x[3] for x in phase_s4_abel) / len(phase_s4_abel)
    print(f"  s=3 abel c^2 vs ln(N): slope={s3_slope:.5f} (theory={a2_slope_theory:.5f}), R^2={s3_r2:.5f}")
    print(f"  s=4 abel c   vs ln(N): mean={s4_mean:.5f} (Watson={c4_watson:.5f}), slope={s4_slope:+.5f}")
    print(f"  s=3 affine c^2 vs ln(N): slope={s3a_slope:+.5f} (flat control)")

    # =========================================================================
    # PILLAR 4: Real Prime-Order Elliptic Curves E(F_p) Verification
    # =========================================================================
    print("\n=== PILLAR 4: REAL PRIME-ORDER ELLIPTIC CURVES E(F_p) (16b & 18b D=11) ===")
    ec_results = {}
    for bits, specs in [
        (16, [
            ("s=3", [1/3]*3, 2000),
            ("s=4", [1/4]*4, 2500),
            ("s=6", [1/6]*6, 2500),
            ("s=8", [1/8]*8, 2500),
            ("s=16", [1/16]*16, 2500),
            ("skew4", skew_defs["skew4"], 2500),
            ("skew5_matched_cs", skew_defs["skew5_matched_cs"], 2500),
        ]),
        (18, [
            ("s=3", [1/3]*3, 1200),
            ("s=4", [1/4]*4, 1500),
            ("s=8", [1/8]*8, 1500),
            ("skew5_matched_cs", skew_defs["skew5_matched_cs"], 1500),
        ]),
    ]:
        p_c, a_c, b_c, r_c, G_c = generate_prime_order_curve_d11(bits)
        print(f"  Curve {bits}b: p={p_c}, r={r_c}, a={a_c}, b={b_c}")
        curve_rows = {}
        for label, probs, ntr in specs:
            cm, se = run_ec_rho_batched(p_c, a_c, r_c, G_c, probs, ntr, seed=8000 + bits * 100 + len(label) * 7 + len(probs))
            sum_p2 = sum(pr * pr for pr in probs)
            c_cs = 1.0 / math.sqrt(1.0 - sum_p2)
            if label.startswith("s="):
                sv = int(label[2:])
                c_polya = unif_theory[sv].get("c_polya")
            else:
                c_polya = skew_theory[label]["c_polya"]
            curve_rows[label] = {
                "c_emp": round(cm, 5),
                "se": round(se, 5),
                "c_cs": round(c_cs, 5),
                "c_polya": round(c_polya, 5) if c_polya is not None else None,
            }
            cp_str = f"{c_polya:.4f}" if c_polya is not None else "DIV(A2)"
            print(f"    {label:16s}: c_emp={cm:.4f} +/- {se:.4f} | c_Polya={cp_str} | c_CS={c_cs:.4f}")
        ec_results[f"{bits}b"] = {"p": p_c, "r": r_c, "rows": curve_rows}

    elapsed = round(time.time() - t0, 2)

    # Matched-CS gap on 16b EC: c_emp(s=4) - c_emp(skew5_matched_cs)
    ec16_s4 = ec_results["16b"]["rows"]["s=4"]["c_emp"]
    ec16_sk5 = ec_results["16b"]["rows"]["skew5_matched_cs"]["c_emp"]
    ec16_gap = round(ec16_s4 - ec16_sk5, 5)
    polya_gap = round(unif_theory[4]["c_polya"] - skew_theory["skew5_matched_cs"]["c_polya"], 5)

    # Max absolute error between EC 16b (s in {4,6,8,16}, skew4, skew5) and Polya sqrt(G(p))
    ec16_polya_errs = [
        abs(ec_results["16b"]["rows"][k]["c_emp"] - ec_results["16b"]["rows"][k]["c_polya"])
        for k in ["s=4", "s=6", "s=8", "s=16", "skew4", "skew5_matched_cs"]
    ]
    max_ec16_polya_err = round(max(ec16_polya_errs), 5)

    summary = {
        "G4_watson": round(G4_watson, 6),
        "G4_conv": round(G4_conv, 6),
        "watson_abs_err": round(watson_err, 6),
        "c4_watson": round(c4_watson, 6),
        "max_biject_cs_err": round(max_biject_err, 5),
        "abl_s4_biject": ablation["s=4"]["biject"]["c"],
        "abl_s4_affine": ablation["s=4"]["affine"]["c"],
        "abl_s4_abel": ablation["s=4"]["abel"]["c"],
        "abl_s3_biject": ablation["s=3"]["biject"]["c"],
        "abl_s3_abel": ablation["s=3"]["abel"]["c"],
        "s3_abel_slope_lnN": round(s3_slope, 5),
        "s3_theory_slope_lnN": round(a2_slope_theory, 5),
        "s3_abel_r2": round(s3_r2, 5),
        "s3_affine_slope_lnN": round(s3a_slope, 5),
        "s4_abel_mean_12_20b": round(s4_mean, 5),
        "ec16_s4_c_emp": ec16_s4,
        "ec16_skew5_c_emp": ec16_sk5,
        "ec16_matched_cs_gap": ec16_gap,
        "polya_matched_cs_gap": polya_gap,
        "max_ec16_polya_err": max_ec16_polya_err,
        "elapsed_s": elapsed,
    }
    print("\n" + json.dumps(summary, sort_keys=True))


if __name__ == "__main__":
    main()
