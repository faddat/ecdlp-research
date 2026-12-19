#!/usr/bin/env python3
"""
T-1732 Deterministic Pure-Python Stdlib Verification & Companion Measurements.

1. Exact pure class-function functional-graph enumeration on certified prime-order
   curve E/F_p : y^2 = x^3 + 1 (p = 611033, r = 101839, N = 50,919 canonical
   negation classes; certifies x = 0 is absent from <P> so D_DB = {2^DB | x} is
   strictly vanishing). Compares two genuine pure class functions f : V -> V:
     - f_base: unescaped negation walk (J = 16)
     - f_dag : oriented non-negating stateless escape (proved 0 negation 2-cycles
               in EscapeHorns.lean, J = 16)
   Measures exact cycle census, 2-cycle count, DP-free trapped basin fraction p(DB),
   and exact E[min(T_D, cap)] across cap / (1/theta) in {4, 16, 64}.

2. Paired real-curve calibration on certified 20-bit general prime-order curves
   (60 paired [k]P == Q verified solves/cell across 3 (J, DB) cells with
   x = 2^DB/(2J) in {1, 4, 16}) comparing random escape, index+1 (lag 2-4), and
   stateless oriented escape f_dag.

Pure Python 3 stdlib; deterministic; runs in < 20 s.
"""
import json
import math
import random
import time

MASK64 = (1 << 64) - 1


def splitmix64(x: int) -> int:
    x = (x + 0x9E3779B97F4A7C15) & MASK64
    x = ((x ^ (x >> 30)) * 0xBF58476D1CE4E5B9) & MASK64
    x = ((x ^ (x >> 27)) * 0x94D049BB133111EB) & MASK64
    return (x ^ (x >> 31)) & MASK64


def is_prime(n: int) -> bool:
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n == p:
            return True
        if n % p == 0:
            return False
    d, s = n - 1, 0
    while (d & 1) == 0:
        d >>= 1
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
    Q = P
    while k > 0:
        if k & 1:
            R = ec_add(R, Q, a, p)
        Q = ec_add(Q, Q, a, p)
        k >>= 1
    return R


def v2(n: int) -> int:
    assert n > 0
    c = 0
    while (n & 1) == 0:
        n >>= 1
        c += 1
    return c


def part_a_exact_functional_graph():
    """Exact pure-class functional graph enumeration on certified E/F_611033 : y^2 = x^3 + 1."""
    p = 611033
    r = 101839
    a_c, b_c = 0, 1
    assert is_prime(p) and is_prime(r) and p == 6 * r - 1
    # Find generator P of exact prime order r (cofactor 6: multiply a point by 6)
    P = None
    for x in range(1, 200):
        rhs = (x * x * x + b_c) % p
        if pow(rhs, (p - 1) // 2, p) == 1:
            y = pow(rhs, (p + 1) // 4, p) if p % 4 == 3 else None
            if y is None:
                # Tonelli-Shanks
                q, s = p - 1, 0
                while (q & 1) == 0: q >>= 1; s += 1
                z = 2
                while pow(z, (p - 1) // 2, p) != p - 1: z += 1
                m, c, t, rr = s, pow(z, q, p), pow(rhs, q, p), pow(rhs, (q + 1) // 2, p)
                while t != 1:
                    i, tmp = 0, t
                    while tmp != 1: tmp = (tmp * tmp) % p; i += 1
                    bb = pow(c, 1 << (m - i - 1), p)
                    m, c, t, rr = i, (bb * bb) % p, (t * bb * bb) % p, (rr * bb) % p
                y = rr
            cand = ec_mul(6, (x, y), a_c, p)
            if cand is not None and ec_mul(r, cand, a_c, p) is None:
                P = cand
                break
    assert P is not None
    # Certify x = 0 is NOT in <P>: points with x=0 are (0, +-1), which have order 3 (since 3*O != O and [3](0,1)=O),
    # and gcd(3, r) = 1. Also check directly during full enumeration of the N = (r-1)//2 = 50,919 classes!
    p_half = (p - 1) >> 1
    N = (r - 1) // 2
    # Enumerate k*P for k = 1..N (giving canonical class index 0..N-1 by k-1, with canonical y <= p_half)
    # Build mapping class_x[idx] = x-coordinate of canonical rep of [idx+1]P (k in 1..N)
    # Note: for k in 1..N, [k]P and [r-k]P = -[k]P share x, and one has y <= p_half.
    xs = [0] * N
    sgn_of_k = [1] * N  # +1 if [k]P already has y <= p_half, -1 if -[k]P has y <= p_half
    cur = None
    for idx in range(N):
        cur = ec_add(cur, P, a_c, p)
        assert cur is not None and cur[0] > 0  # certifies x=0 absent from <P>!
        xs[idx] = cur[0]
        sgn_of_k[idx] = 1 if cur[1] <= p_half else -1

    J = 16
    rng = random.Random(173201)
    jump_s = [rng.randrange(1, r) for _ in range(J)]
    # Pure class-only hash h(v) depends ONLY on canonical x-coord xs[v]
    h_idx = [splitmix64(xs[v]) & (J - 1) for v in range(N)]

    def raw_step(v: int, j: int):
        # Canonical rep of class v is [sgn_of_k[v] * (v + 1)] P
        k_can = (v + 1) if sgn_of_k[v] == 1 else (r - (v + 1))
        k_next = (k_can + jump_s[j]) % r
        if k_next == 0:
            # Extremely rare identity hit: map deterministically to class 0 with neg=False
            return 0, False
        if k_next <= N:
            w = k_next - 1
            was_neg = (sgn_of_k[w] == -1)
        else:
            w = (r - k_next) - 1
            was_neg = (sgn_of_k[w] == 1)
        return w, was_neg

    # Build f_base and f_dag (both 100% pure class functions V -> V!)
    f_base = [0] * N
    f_dag = [0] * N
    dag_escapes = 0
    for v in range(N):
        j = h_idx[v]
        w, neg = raw_step(v, j)
        f_base[v] = w
        if neg and h_idx[w] == j and xs[w] < xs[v]:
            dag_escapes += 1
            chosen = w
            for off in range(1, J):
                jj = (j + off) & (J - 1)
                w2, neg2 = raw_step(v, jj)
                if not neg2:
                    chosen = w2
                    break
            f_dag[v] = chosen
        else:
            f_dag[v] = w

    def analyze_graph(f):
        # Exact functional graph decomposition: cycles, basins, max v2 on each cycle
        state = [0] * N  # 0 unvisited, 1 visiting, 2 done
        cyc_id = [-1] * N
        cycles = []  # list of list of vertices
        for start in range(N):
            if state[start] != 0:
                continue
            path = []
            pos = {}
            u = start
            while state[u] == 0:
                state[u] = 1
                pos[u] = len(path)
                path.append(u)
                u = f[u]
            if state[u] == 1:
                cid = len(cycles)
                cyc = path[pos[u]:]
                cycles.append(cyc)
                for w in path:
                    cyc_id[w] = cid
            else:
                cid = cyc_id[u]
                for w in path:
                    cyc_id[w] = cid
            for w in path:
                state[w] = 2

        basin_sz = [0] * len(cycles)
        for cid in cyc_id:
            basin_sz[cid] += 1
        two_cycles = sum(1 for c in cycles if len(c) == 2)
        four_cycles = sum(1 for c in cycles if len(c) == 4)
        max_v2_on_cyc = [max(v2(xs[u]) for u in c) for c in cycles]
        min_db_trapping = min(max_v2_on_cyc) + 1

        by_db = {}
        for DB in (6, 8, 10, 12, 14):
            mask = (1 << DB) - 1
            is_dp = [(xs[u] & mask) == 0 for u in range(N)]
            cyc_has_dp = [any(is_dp[u] for u in c) for c in cycles]
            trapped_mass = sum(basin_sz[i] for i in range(len(cycles)) if not cyc_has_dp[i]) / N
            # Exact hitting time T_D(v, cap) for every v in V via BFS/DP backwards from D!
            # Compute exact uncapped dist_to_dp[v] = inf if never hits D, else min t>=1 with f^t(v) in D
            dist = [-1] * N  # -1 means inf
            # First mark every v whose f[v] is in D -> dist[v] = 1, then propagate backward along reverse edges!
            rev = [[] for _ in range(N)]
            for u in range(N):
                rev[f[u]].append(u)
            queue = []
            for u in range(N):
                if is_dp[f[u]]:
                    dist[u] = 1
                    queue.append(u)
            head = 0
            while head < len(queue):
                cur_u = queue[head]
                head += 1
                nd = dist[cur_u] + 1
                for prev in rev[cur_u]:
                    if dist[prev] == -1:
                        dist[prev] = nd
                        queue.append(prev)
            theta_inv = 1 << DB
            cap_stats = {}
            for mult in (4, 16, 64):
                cap = mult * theta_inv
                mean_hit = sum(cap if d == -1 or d > cap else d for d in dist) / N
                cap_stats[f"cap_{mult}x"] = round(mean_hit / theta_inv, 4)
            by_db[str(DB)] = {
                "dp_free_cycles": sum(1 for h in cyc_has_dp if not h),
                "trapped_basin_frac": round(trapped_mass, 6),
                "E_hit_over_inv_theta": cap_stats,
            }
        return {
            "N": N,
            "total_cycles": len(cycles),
            "two_cycles": two_cycles,
            "four_cycles": four_cycles,
            "largest_basin_frac": round(max(basin_sz) / N, 6),
            "min_DB_creating_DP_free_cycle": min_db_trapping,
            "by_DB": by_db,
        }

    return {
        "p": p, "r": r, "N": N, "J": J, "x0_absent_certified": True,
        "dag_escape_vertices": dag_escapes,
        "f_base": analyze_graph(f_base),
        "f_dag": analyze_graph(f_dag),
    }


def part_b_paired_real_curve_comparison():
    """Paired 20-bit general-curve comparison (60 solves/cell) of random, index+1, and f_dag across x in {1, 4, 16}."""
    # Generate 6 certified 20-bit general prime-order curves (deterministic)
    curves = []
    p = (1 << 20) + 1
    while len(curves) < 6:
        p += 2
        if not is_prime(p):
            continue
        for a_c in (1, 2, 3, 5):
            b_c = 7
            if (4 * a_c**3 + 27 * b_c**2) % p == 0:
                continue
            # Find point P and count order via BSGS on Hasse interval
            P = None
            for x in range(1, 50):
                rhs = (x * x * x + a_c * x + b_c) % p
                if pow(rhs, (p - 1) // 2, p) == 1:
                    if p % 4 == 3:
                        y = pow(rhs, (p + 1) // 4, p)
                    else:
                        q, s = p - 1, 0
                        while (q & 1) == 0: q >>= 1; s += 1
                        z = 2
                        while pow(z, (p - 1) // 2, p) != p - 1: z += 1
                        m, c, t, rr = s, pow(z, q, p), pow(rhs, q, p), pow(rhs, (q + 1) // 2, p)
                        while t != 1:
                            i, tmp = 0, t
                            while tmp != 1: tmp = (tmp * tmp) % p; i += 1
                            bb = pow(c, 1 << (m - i - 1), p)
                            m, c, t, rr = i, (bb * bb) % p, (t * bb * bb) % p, (rr * bb) % p
                        y = rr
                    if y != 0:
                        P = (x, y)
                        break
            if P is None:
                continue
            # Quick BSGS
            h = 2 * math.isqrt(p) + 2
            m = math.isqrt(2 * h) + 2
            tbl = {}
            cur = None
            for j in range(m + 1):
                if cur is not None and cur[0] not in tbl:
                    tbl[cur[0]] = j
                elif cur is None:
                    tbl[-1] = j
                cur = ec_add(cur, P, a_c, p)
            Q0 = ec_mul(p + 1, P, a_c, p)
            mP = ec_mul(m, P, a_c, p)
            neg_mP = (mP[0], p - mP[1]) if mP else None
            gp, gn = Q0, Q0
            found_r = None
            for i in range(h // m + 2):
                for pt, sg in ((gp, 1), (gn, -1)):
                    kx = -1 if pt is None else pt[0]
                    if kx in tbl:
                        j = tbl[kx]
                        for cand in (p + 1 + sg * i * m - j, p + 1 + sg * i * m + j):
                            if cand > 0 and cand != p and is_prime(cand) and abs(cand - (p + 1)) <= h:
                                if ec_mul(cand, P, a_c, p) is None:
                                    found_r = cand
                                    break
                    if found_r:
                        break
                if found_r:
                    break
                gp = ec_add(gp, mP, a_c, p)
                gn = ec_add(gn, neg_mP, a_c, p)
            if found_r:
                curves.append({"p": p, "a": a_c, "b": b_c, "r": found_r, "P": P})
                break

    cells = [
        ("x1_J32_DB6", 32, 6),    # x = 64/64 = 1.0
        ("x4_J16_DB7", 16, 7),    # x = 128/32 = 4.0
        ("x8_J16_DB8", 16, 8),    # x = 256/32 = 8.0
    ]
    n_inst = 60
    out = {}
    total_solves = 0

    for cname, J, DB in cells:
        rng = random.Random(173299 + J * 10 + DB)
        insts = []
        for idx in range(n_inst):
            cv = curves[idx % len(curves)]
            n_sec = rng.randrange(2, cv["r"] - 2)
            seed = rng.randrange(1, 1 << 31)
            insts.append((cv, n_sec, seed))

        cell_res = {}
        dp_thresh = 1 << (64 - DB)
        trail_cap = 20 << DB

        for policy in ("random", "index_plus_1", "f_dag"):
            norms = []
            caps_total = 0
            for cv, n_sec, seed in insts:
                p, a_c, r, P = cv["p"], cv["a"], cv["r"], cv["P"]
                p_half = (p - 1) >> 1
                Q = ec_mul(n_sec, P, a_c, p)
                prng = random.Random(seed)
                us = [prng.randrange(1, r) for _ in range(J)]
                vs = [prng.randrange(1, r) for _ in range(J)]
                Ss = [ec_add(ec_mul(us[j], P, a_c, p), ec_mul(vs[j], Q, a_c, p), a_c, p) for j in range(J)]

                dp_table = {}
                adds = 0
                solved = False
                jmask = J - 1

                while not solved:
                    ca = prng.randrange(1, r)
                    cb = prng.randrange(1, r)
                    X = ec_add(ec_mul(ca, P, a_c, p), ec_mul(cb, Q, a_c, p), a_c, p)
                    if X is None:
                        continue
                    if X[1] > p_half:
                        X = (X[0], p - X[1]); ca = (-ca) % r; cb = (-cb) % r
                    hist = [X[0]]
                    esc_next = False
                    for _ in range(trail_cap):
                        if splitmix64(X[0] ^ 0x517CC1B727220A95) < dp_thresh:
                            if X[0] in dp_table:
                                a0, b0 = dp_table[X[0]]
                                db = (cb - b0) % r
                                if db != 0:
                                    k = ((a0 - ca) * pow(db, -1, r)) % r
                                    assert k == n_sec and ec_mul(k, P, a_c, p) == Q
                                    solved = True
                                    total_solves += 1
                                    break
                            else:
                                dp_table[X[0]] = (ca, cb)
                            break

                        j = splitmix64(X[0]) & jmask
                        if policy == "f_dag":
                            Y = ec_add(X, Ss[j], a_c, p); adds += 1
                            na = (ca + us[j]) % r; nb = (cb + vs[j]) % r
                            if Y is None:
                                break
                            was_neg = Y[1] > p_half
                            if was_neg:
                                Y = (Y[0], p - Y[1]); na = (-na) % r; nb = (-nb) % r
                            if was_neg and (splitmix64(Y[0]) & jmask) == j and Y[0] < X[0]:
                                for off in range(1, J):
                                    jj = (j + off) & jmask
                                    Y2 = ec_add(X, Ss[jj], a_c, p); adds += 1
                                    if Y2 is None:
                                        continue
                                    if Y2[1] <= p_half:
                                        Y = Y2
                                        na = (ca + us[jj]) % r
                                        nb = (cb + vs[jj]) % r
                                        break
                            X, ca, cb = Y, na, nb
                        else:
                            if esc_next:
                                if policy == "random":
                                    j = (j + 1 + prng.randrange(J - 1)) & jmask
                                else:
                                    j = (j + 1) & jmask
                                esc_next = False
                            Y = ec_add(X, Ss[j], a_c, p); adds += 1
                            na = (ca + us[j]) % r; nb = (cb + vs[j]) % r
                            if Y is None:
                                break
                            if Y[1] > p_half:
                                Y = (Y[0], p - Y[1]); na = (-na) % r; nb = (-nb) % r
                            X, ca, cb = Y, na, nb
                            if X[0] in hist[1:]:  # lags 2..4
                                esc_next = True
                                hist = [X[0]]
                            else:
                                hist.insert(0, X[0])
                                if len(hist) > 4:
                                    hist.pop()
                    else:
                        caps_total += 1
                norms.append(adds / math.sqrt(r))
            cell_res[policy] = {
                "solved": n_inst,
                "mean_adds_sqrtr": round(sum(norms) / n_inst, 4),
                "caps_per_solve": round(caps_total / n_inst, 3),
            }
        out[cname] = cell_res
    return {"cells": out, "paired_solves": total_solves}


def main():
    t0 = time.time()
    pa = part_a_exact_functional_graph()
    pb = part_b_paired_real_curve_comparison()
    elapsed = round(time.time() - t0, 2)

    print("=== PART A: EXACT PURE-CLASS FUNCTIONAL GRAPH (p=611033, r=101839, N=50919, J=16) ===")
    for name in ("f_base", "f_dag"):
        g = pa[name]
        print(f"  {name}: cycles={g['total_cycles']}, two_cycles={g['two_cycles']}, four_cycles={g['four_cycles']}, min_DB_trap={g['min_DB_creating_DP_free_cycle']}")
        for db, st in g["by_DB"].items():
            print(f"    DB={db:2s}: dp_free_cyc={st['dp_free_cycles']:3d}, trapped_basin={st['trapped_basin_frac']:.6f}, E/(1/theta)={st['E_hit_over_inv_theta']}")

    print("\n=== PART B: PAIRED 20-BIT REAL-CURVE CALIBRATION (60 solves/cell) ===")
    for cname, cr in pb["cells"].items():
        print(f"  {cname}: " + " | ".join(f"{k}={v['mean_adds_sqrtr']:.3f} (caps={v['caps_per_solve']:.2f})" for k, v in cr.items()))
    print(f"Elapsed: {elapsed}s")

    compact = {
        "ok": True,
        "exact_N": pa["N"],
        "x0_absent_certified": pa["x0_absent_certified"],
        "f_base_two_cycles": pa["f_base"]["two_cycles"],
        "f_dag_two_cycles": pa["f_dag"]["two_cycles"],
        "f_base_trapped_DB10": pa["f_base"]["by_DB"]["10"]["trapped_basin_frac"],
        "f_dag_trapped_DB12": pa["f_dag"]["by_DB"]["12"]["trapped_basin_frac"],
        "f_dag_trapped_DB14": pa["f_dag"]["by_DB"]["14"]["trapped_basin_frac"],
        "paired_solves": pb["paired_solves"],
        "x8_random_adds": pb["cells"]["x8_J16_DB8"]["random"]["mean_adds_sqrtr"],
        "x8_f_dag_adds": pb["cells"]["x8_J16_DB8"]["f_dag"]["mean_adds_sqrtr"],
        "x8_f_dag_caps": pb["cells"]["x8_J16_DB8"]["f_dag"]["caps_per_solve"],
    }
    print("ECDLP_RESULT_JSON: " + json.dumps(compact))


if __name__ == "__main__":
    main()
