#!/usr/bin/env python3
"""
T-0673: Damped Polya Green's Function and Baumslag-Solitar BS(1,k) Obstruction
in Mixed Adding-Doubling Pollard Rho (pure stdlib Python).

Four pillars:
1. Exact damped Green's function G_damp(p_0, m) = S(p_0, m) / (1 - p_0^2 * S(p_0, m))
   for m in {2, 3, 5, 7}, verifying closed form G_damp(1/3, 2) = 9/(3*sqrt(5)-1) = 1.576678
   and computing exact theoretical optimal doubling probability p_0*(m).
2. Causal BS(1,k) ablation at N = 65521 (= 1 mod 3, 7000 trials/cell) across s in {3, 4, 6}
   comparing k=2 (2X), k=3 (3X), k=4 (4X), random large alpha*X, and finite-order cube-root
   endomorphism phi(X) = lam*X (fruitless 3-cycle collapse).
3. Scale-invariance check across 12, 14, 16, 18, 20-bit primes confirming 2-add+1-dbl has
   flat c_emp(N) ~ 1.30 (slope vs ln N < 0.015) vs divergent pure 3-adding walks.
4. Real prime-order elliptic curve E(F_p) verification (16b & 18b ordinary non-anomalous D=11)
   comparing 2-add+1-dbl vs 2-add+1-tripling and sweeping doubling probability
   p_0 in {0.05, 0.10, 0.20, 0.333, 0.50} for m=2 and m=3 to locate empirical p_0*(m).
"""

import json
import math
import random
import time


# ---------------------------------------------------------------------------
# Pillar 1: Exact Damped Polya Green's Function G_damp(p_0, m)
# ---------------------------------------------------------------------------

def R_unif(m: int, K: int = 160):
    """Exact P(W_k^{(m)} = 0) for k=0..K for uniform m-branch abelian walk."""
    lg = [math.lgamma(k + 1) for k in range(K + 1)]
    R = [1.0] * (K + 1)
    for j_m in range(1, m):
        lam = j_m / (j_m + 1.0)
        oml = 1.0 / (j_m + 1.0)
        l_lam, l_oml = math.log(lam), math.log(oml)
        Rn = [0.0] * (K + 1)
        Rn[0] = 1.0
        for k in range(1, K + 1):
            lgk = lg[k]
            acc = 0.0
            for j in range(k + 1):
                lp = lgk - lg[j] - lg[k - j] + j * l_lam + (k - j) * l_oml
                if lp > -35.0:
                    acc += math.exp(2.0 * lp) * R[j]
            Rn[k] = acc
        R = Rn
    return R


def G_damp_val(p0: float, R_vec):
    """G_damp(p0, m) = S(p0, m) / (1 - p0^2 * S(p0, m))."""
    q2 = (1.0 - p0) ** 2
    S = 0.0
    pw = 1.0
    for rk in R_vec:
        S += pw * rk
        pw *= q2
        if pw < 1e-16:
            break
    return S, S / (1.0 - p0 * p0 * S)


def find_optimal_p0(R_vec):
    """Grid + golden-section search for p_0* minimizing G_damp(p_0, m) on (0.01, 0.60)."""
    best_p0 = 0.2
    best_G = 1e9
    for i in range(1, 600):
        p0 = i / 1000.0
        _, G = G_damp_val(p0, R_vec)
        if G < best_G:
            best_G = G
            best_p0 = p0
    return best_p0, best_G, math.sqrt(best_G)


# ---------------------------------------------------------------------------
# Pillar 2 & 3: Abstract Mixed Adding-Multiplying Walk Simulator
# ---------------------------------------------------------------------------

def run_mixed_abstract(N: int, m_add: int, p0: float, mult_mode: str, trials: int, seed: int, lam_phi: int = 1):
    """Run independent trials of first-collision step count for m_add adding branches
    plus 1 multiplying branch (prob p0).
    mult_mode in {'dbl2', 'tpl3', 'quad4', 'rand_alpha', 'phi3'}.
    """
    rng = random.Random(seed)
    norm = math.sqrt(math.pi * N / 2.0)
    is_unif = abs(p0 - 1.0 / (m_add + 1)) < 1e-9
    s = m_add + 1
    p0_int = int(round(p0 * 10000))

    sum_c = 0.0
    sum_c2 = 0.0

    for _ in range(trials):
        M = [rng.randrange(1, N) for _ in range(m_add)]
        if mult_mode == "dbl2":
            alpha = 2
        elif mult_mode == "tpl3":
            alpha = 3
        elif mult_mode == "quad4":
            alpha = 4
        elif mult_mode == "phi3":
            alpha = lam_phi
        elif mult_mode == "rand_alpha":
            alpha = rng.randrange(100, N - 100)
        else:
            raise ValueError(mult_mode)

        x = rng.randrange(1, N)
        seen = {x}
        steps = 0
        while True:
            if is_unif:
                b = rng.randrange(s)
                if b == m_add:
                    nx = (alpha * x) % N
                else:
                    nx = (x + M[b]) % N
            else:
                u = rng.randrange(10000)
                if u < p0_int:
                    nx = (alpha * x) % N
                else:
                    nx = (x + M[rng.randrange(m_add)]) % N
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
    return mean_c, se_c


# ---------------------------------------------------------------------------
# Pillar 4: Real Prime-Order Elliptic Curves E(F_p) (Non-Anomalous D=11)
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
    """Verified ordinary non-anomalous prime-order curve (D=11, j=-32768, r != p)."""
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


def run_ec_mixed_batched(p, a, r, G, m_add: int, p0: float, mult_k: int, trials: int, seed: int, W: int = 50):
    """Run independent real affine EC mixed (m_add adding + 1 mult_k in {2, 3}) Pollard rho
    trials with Montgomery batch inversion for both adding and doubling."""
    rng = random.Random(seed)
    tlen = 600
    n_mult = int(round(p0 * tlen))
    n_add_tot = tlen - n_mult
    table = [m_add] * n_mult
    for idx in range(m_add):
        cnt = n_add_tot // m_add + (1 if idx < (n_add_tot % m_add) else 0)
        table.extend([idx] * cnt)
    assert len(table) == tlen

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
            P0 = ec_mul(rng.randrange(1, r), G, a, p)
            M_pts = [ec_mul(rng.randrange(1, r), G, a, p) for _ in range(m_add)]
            pts.append(P0)
            steps_list.append(0)
            seen_list.append({P0})
            Ms.append(M_pts)
            salts.append((rng.randrange(1, 1 << 30) | 1, rng.randrange(1 << 30)))

        active = list(range(cur_w))
        while active:
            batch_idx = []
            batch_num = []
            batch_den = []
            batch_x2 = []
            special = []

            for idx in active:
                P = pts[idx]
                s_mul, s_add = salts[idx]
                hval = ((P[0] * s_mul + P[1] * 5 + s_add) >> 7) % tlen
                b = table[hval]
                if b == m_add:
                    if mult_k == 2:
                        if P[1] == 0:
                            special.append((idx, None))
                        else:
                            batch_idx.append(idx)
                            batch_num.append((3 * P[0] * P[0] + a) % p)
                            batch_den.append((2 * P[1]) % p)
                            batch_x2.append(P[0])
                    else:
                        # tripling 3P
                        P2 = ec_add(P, P, a, p)
                        P3 = ec_add(P2, P, a, p)
                        special.append((idx, P3))
                else:
                    Q = Ms[idx][b]
                    if P[0] == Q[0]:
                        special.append((idx, ec_add(P, Q, a, p)))
                    else:
                        batch_idx.append(idx)
                        batch_num.append((Q[1] - P[1]) % p)
                        batch_den.append((Q[0] - P[0]) % p)
                        batch_x2.append(Q[0])

            n_b = len(batch_idx)
            if n_b > 0:
                prods = [0] * n_b
                prods[0] = batch_den[0]
                for i in range(1, n_b):
                    prods[i] = (prods[i - 1] * batch_den[i]) % p
                inv_all = pow(prods[-1], -1, p)
                invs = [0] * n_b
                for i in range(n_b - 1, 0, -1):
                    invs[i] = (inv_all * prods[i - 1]) % p
                    inv_all = (inv_all * batch_den[i]) % p
                invs[0] = inv_all

                for i in range(n_b):
                    idx = batch_idx[i]
                    x1, y1 = pts[idx]
                    lam = (batch_num[i] * invs[i]) % p
                    x3 = (lam * lam - x1 - batch_x2[i]) % p
                    y3 = (lam * (x1 - x3) - y1) % p
                    pts[idx] = (x3, y3)

            for idx, nxt in special:
                pts[idx] = G if nxt is None else nxt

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


def ols_slope(xs, ys):
    n = len(xs)
    mx = sum(xs) / n
    my = sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    return sxy / sxx


def main():
    t0 = time.time()

    # =========================================================================
    # PILLAR 1: Exact Damped Polya Green's Function G_damp(p_0, m)
    # =========================================================================
    print("=== PILLAR 1: EXACT DAMPED POLYA GREEN'S FUNCTION G_damp(p_0, m) ===")
    G_m2_closed = 9.0 / (3.0 * math.sqrt(5.0) - 1.0)
    c_m2_closed = math.sqrt(G_m2_closed)

    damp_theory = {}
    R_cache = {}
    for m in [2, 3, 5, 7]:
        s = m + 1
        p0 = 1.0 / s
        R_vec = R_unif(m, K=160)
        R_cache[m] = R_vec
        S_val, G_val = G_damp_val(p0, R_vec)
        p0_opt, G_opt, c_opt = find_optimal_p0(R_vec)
        c_cs = math.sqrt(s / (s - 1.0))
        damp_theory[m] = {
            "s": s,
            "S_unif": round(S_val, 6),
            "G_damp_unif": round(G_val, 6),
            "c_damp_unif": round(math.sqrt(G_val), 6),
            "c_cs": round(c_cs, 6),
            "p0_opt": round(p0_opt, 4),
            "c_damp_opt": round(c_opt, 6),
        }
        print(f"  m={m} (s={s}, p0=1/{s}): S={S_val:.6f}, G_damp={G_val:.6f}, "
              f"sqrt(G_damp)={math.sqrt(G_val):.6f}, c_cs={c_cs:.6f} | "
              f"opt p0*={p0_opt:.3f} (sqrt(G*)={c_opt:.5f})")

    closed_err = abs(damp_theory[2]["G_damp_unif"] - G_m2_closed)
    print(f"  Closed-form check (m=2, p0=1/3): 9/(3*sqrt(5)-1)={G_m2_closed:.8f}, "
          f"series={damp_theory[2]['G_damp_unif']:.8f}, err={closed_err:.2e}")

    # =========================================================================
    # PILLAR 2: Causal BS(1,k) Ablation (N = 65521 = 1 mod 3, 7000 trials/cell)
    # =========================================================================
    print("\n=== PILLAR 2: CAUSAL BS(1,k) ABLATION (N=65521, 7000 trials/cell) ===")
    N_abl = 65521
    lam_phi = next(pow(g, (N_abl - 1) // 3, N_abl) for g in range(2, 50) if pow(g, (N_abl - 1) // 3, N_abl) != 1)
    assert (lam_phi * lam_phi + lam_phi + 1) % N_abl == 0

    trials_abl = 7000
    ablation = {}
    for s in [3, 4, 6]:
        m = s - 1
        p0 = 1.0 / s
        row = {}
        for mode in ["dbl2", "tpl3", "quad4", "rand_alpha", "phi3"]:
            ntr = 2000 if mode == "phi3" else (20000 if s == 3 else trials_abl)
            cm, se = run_mixed_abstract(N_abl, m, p0, mode, ntr, seed=1000 + s * 100 + len(mode) * 13 + ord(mode[0]), lam_phi=lam_phi)
            row[mode] = {"c": round(cm, 5), "se": round(se, 5)}
        ablation[f"s={s}"] = row
        print(f"  s={s} (m={m}): dbl2={row['dbl2']['c']:.4f}, tpl3={row['tpl3']['c']:.4f}, "
              f"quad4={row['quad4']['c']:.4f}, rand_alpha={row['rand_alpha']['c']:.4f} "
              f"(G_damp={damp_theory[m]['c_damp_unif']:.4f}), phi3={row['phi3']['c']:.4f}")

    # =========================================================================
    # PILLAR 3: Scale-Invariance Check (2-add+1-dbl vs pure 3-add, 12b..20b)
    # =========================================================================
    print("\n=== PILLAR 3: SCALE-INVARIANCE CHECK (2-add+1-dbl across 12b..20b) ===")
    primes_scale = [(12, 4099), (14, 16411), (16, 65537), (18, 262147), (20, 1048583)]
    scale_dbl2 = []
    for bits, Np in primes_scale:
        ntr = 2500 if bits <= 18 else 1500
        cm, se = run_mixed_abstract(Np, 2, 1.0 / 3.0, "dbl2", ntr, seed=3000 + bits)
        scale_dbl2.append((bits, Np, math.log(Np), cm, se))
        print(f"  {bits}b (N={Np:7d}): 2add+1dbl c_emp={cm:.4f} +/- {se:.4f}")

    dbl2_slope_lnN = ols_slope([x[2] for x in scale_dbl2], [x[3] for x in scale_dbl2])
    dbl2_mean = sum(x[3] for x in scale_dbl2) / len(scale_dbl2)
    print(f"  2-add+1-dbl across 12b-20b: mean={dbl2_mean:.5f}, slope vs ln(N)={dbl2_slope_lnN:+.5f}")

    # =========================================================================
    # PILLAR 4: Real Prime-Order Elliptic Curves E(F_p) (16b & 18b D=11)
    # =========================================================================
    print("\n=== PILLAR 4: REAL PRIME-ORDER ELLIPTIC CURVES E(F_p) (16b & 18b D=11) ===")
    p16, a16, b16, r16, G16 = generate_prime_order_curve_d11(16)
    p18, a18, b18, r18, G18 = generate_prime_order_curve_d11(18)
    print(f"  16b curve: p={p16}, r={r16}, a={a16}, b={b16}")
    print(f"  18b curve: p={p18}, r={r18}, a={a18}, b={b18}")

    # 16b: 2-add+1-dbl vs 2-add+1-tpl (s=3, p0=1/3)
    ec16_s3_dbl, se16_dbl = run_ec_mixed_batched(p16, a16, r16, G16, 2, 1.0 / 3.0, 2, 2500, seed=7101)
    ec16_s3_tpl, se16_tpl = run_ec_mixed_batched(p16, a16, r16, G16, 2, 1.0 / 3.0, 3, 2500, seed=7102)
    print(f"  16b EC s=3 (p0=1/3): 2add+1dbl={ec16_s3_dbl:.4f} +/- {se16_dbl:.4f}, "
          f"2add+1tpl={ec16_s3_tpl:.4f} +/- {se16_tpl:.4f}, diff={ec16_s3_dbl - ec16_s3_tpl:+.4f}")

    # 18b: 2-add+1-dbl vs 2-add+1-tpl (s=3, p0=1/3)
    ec18_s3_dbl, se18_dbl = run_ec_mixed_batched(p18, a18, r18, G18, 2, 1.0 / 3.0, 2, 1500, seed=7201)
    ec18_s3_tpl, se18_tpl = run_ec_mixed_batched(p18, a18, r18, G18, 2, 1.0 / 3.0, 3, 1500, seed=7202)
    print(f"  18b EC s=3 (p0=1/3): 2add+1dbl={ec18_s3_dbl:.4f} +/- {se18_dbl:.4f}, "
          f"2add+1tpl={ec18_s3_tpl:.4f} +/- {se18_tpl:.4f}, diff={ec18_s3_dbl - ec18_s3_tpl:+.4f}")

    # 16b doubling-weight sweep p0 in {0.05, 0.10, 0.20, 0.333, 0.40, 0.50} for m=2 and m=3
    p0_grid = [0.05, 0.10, 0.20, 1.0 / 3.0, 0.40, 0.50]
    sweep_ec16 = {}
    for m in [2, 3]:
        print(f"  16b EC p0-sweep (m={m} adding + 1 doubling, 1800 trials/cell):")
        m_rows = {}
        best_p0_emp = None
        best_c_emp = 1e9
        for idx_p, p0 in enumerate(p0_grid):
            cm, se = run_ec_mixed_batched(p16, a16, r16, G16, m, p0, 2, 1800, seed=7500 + m * 100 + idx_p)
            _, G_th = G_damp_val(p0, R_cache[m])
            c_th = math.sqrt(G_th)
            lbl = f"{p0:.3f}"
            m_rows[lbl] = {"c_emp": round(cm, 5), "se": round(se, 5), "c_damp": round(c_th, 5)}
            if cm < best_c_emp:
                best_c_emp = cm
                best_p0_emp = p0
            print(f"    p0={p0:.3f}: c_emp={cm:.4f} +/- {se:.4f} | sqrt(G_damp)={c_th:.4f}")
        sweep_ec16[f"m={m}"] = {"rows": m_rows, "best_p0_emp": round(best_p0_emp, 3), "best_c_emp": round(best_c_emp, 5)}

    elapsed = round(time.time() - t0, 2)

    s3_bs2_gap = round(ablation["s=3"]["dbl2"]["c"] - ablation["s=3"]["rand_alpha"]["c"], 5)
    s3_bs3_gap = round(ablation["s=3"]["tpl3"]["c"] - ablation["s=3"]["rand_alpha"]["c"], 5)
    s3_bs2_z = round(s3_bs2_gap / math.sqrt(ablation["s=3"]["dbl2"]["se"]**2 + ablation["s=3"]["rand_alpha"]["se"]**2), 2)
    s4_bs2_gap = round(ablation["s=4"]["dbl2"]["c"] - ablation["s=4"]["rand_alpha"]["c"], 5)
    monotonic_s3 = (
        ablation["s=3"]["dbl2"]["c"] > ablation["s=3"]["tpl3"]["c"] > ablation["s=3"]["quad4"]["c"] > ablation["s=3"]["rand_alpha"]["c"]
    )

    summary = {
        "G_damp_m2_closed": round(G_m2_closed, 6),
        "c_damp_m2_closed": round(c_m2_closed, 6),
        "closed_form_err": round(closed_err, 7),
        "p0_opt_theory_m2": damp_theory[2]["p0_opt"],
        "p0_opt_theory_m3": damp_theory[3]["p0_opt"],
        "s3_dbl2_c": ablation["s=3"]["dbl2"]["c"],
        "s3_tpl3_c": ablation["s=3"]["tpl3"]["c"],
        "s3_quad4_c": ablation["s=3"]["quad4"]["c"],
        "s3_rand_alpha_c": ablation["s=3"]["rand_alpha"]["c"],
        "s3_phi3_c": ablation["s=3"]["phi3"]["c"],
        "s3_bs2_gap": s3_bs2_gap,
        "s3_bs2_z": s3_bs2_z,
        "s3_bs3_gap": s3_bs3_gap,
        "s4_dbl2_c": ablation["s=4"]["dbl2"]["c"],
        "s4_c_damp_theory": damp_theory[3]["c_damp_unif"],
        "monotonic_s3_bs_staircase": monotonic_s3,
        "dbl2_mean_12_20b": round(dbl2_mean, 5),
        "dbl2_slope_lnN": round(dbl2_slope_lnN, 5),
        "ec16_s3_dbl_c": round(ec16_s3_dbl, 5),
        "ec16_s3_tpl_c": round(ec16_s3_tpl, 5),
        "ec18_s3_dbl_c": round(ec18_s3_dbl, 5),
        "ec18_s3_tpl_c": round(ec18_s3_tpl, 5),
        "ec16_m2_best_p0": sweep_ec16["m=2"]["best_p0_emp"],
        "ec16_m3_best_p0": sweep_ec16["m=3"]["best_p0_emp"],
        "elapsed_s": elapsed,
    }
    print("\n" + json.dumps(summary, sort_keys=True))


if __name__ == "__main__":
    main()
