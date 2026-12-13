#!/usr/bin/env python3
"""
T-0671: Curve-Size Scaling of the Finite-s Pollard Rho Residual delta(s, N) =
c_emp - sqrt(s/(s-1)) Across 12-24 Bit Prime-Order Curves (j not in {0, 1728},
pure stdlib Python).

Measures exact real affine EC first-collision step counts using Montgomery batch
inversion (W=50) across 7 verified prime-order curves (12, 14, 16, 18, 20, 22-bit
ordinary D=11 curves + official 24-bit I-001) at s in {4, 6, 8, 16}.
Fits delta(s, N) vs log2(N) and 1/log2(N) to distinguish an asymptotic constant
from a slowly decaying Cayley-mixing transient.
"""

import json
import math
import time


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
                if not is_prime(r):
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
                                    t2 = (t_ts * t_ts) % p
                                    while t2 != 1:
                                        t2 = (t2 * t2) % p
                                        ii += 1
                                    b_ts = pow(c_ts, 1 << (m_ts - ii - 1), p)
                                    m_ts = ii
                                    c_ts = (b_ts * b_ts) % p
                                    t_ts = (t_ts * c_ts) % p
                                    r_ts = (r_ts * b_ts) % p
                                yG = r_ts
                            G = (x, yG)
                            if ec_mul(r, G, a, p) is None:
                                assert a % p != 0 and b % p != 0
                                assert abs(r - (p + 1)) <= 2 * math.isqrt(p) + 1
                                return p, a, b, r, G
                            break
    raise RuntimeError(f"No {bits}-bit curve found")


class SplitMix64:
    def __init__(self, seed: int):
        self.state = seed & ((1 << 64) - 1)

    def next_u64(self) -> int:
        self.state = (self.state + 0x9E3779B97F4A7C15) & ((1 << 64) - 1)
        z = self.state
        z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & ((1 << 64) - 1)
        z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & ((1 << 64) - 1)
        return z ^ (z >> 31)

    def randrange(self, lo: int, hi: int) -> int:
        return lo + (self.next_u64() % (hi - lo))


def run_independent_batch(G, a: int, p: int, r: int, s: int, W: int, rng: SplitMix64):
    """Run W independent real affine EC s-adding rho instances via Montgomery batch inversion."""
    tables_x, tables_y, xs, ys, visited = [], [], [], [], []
    active = list(range(W))
    steps = [0] * W
    taus = [0] * W

    for i in range(W):
        k_sec = rng.randrange(1, r)
        Qi = ec_mul(k_sec, G, a, p)
        sx, sy = [], []
        for _ in range(s):
            while True:
                u = rng.randrange(1, r)
                v = rng.randrange(1, r)
                S = ec_add(ec_mul(u, G, a, p), ec_mul(v, Qi, a, p), a, p)
                if S is not None:
                    sx.append(S[0])
                    sy.append(S[1])
                    break
        tables_x.append(sx)
        tables_y.append(sy)
        u0 = rng.randrange(1, r)
        v0 = rng.randrange(1, r)
        P0 = ec_add(ec_mul(u0, G, a, p), ec_mul(v0, Qi, a, p), a, p)
        while P0 is None:
            u0 = rng.randrange(1, r)
            P0 = ec_add(ec_mul(u0, G, a, p), ec_mul(v0, Qi, a, p), a, p)
        xs.append(P0[0])
        ys.append(P0[1])
        visited.append({(P0[0] << 25) | P0[1]})

    while active:
        m = len(active)
        idxs = [0] * m
        dxs = [0] * m
        pref = [0] * m
        acc = 1
        for pos, i in enumerate(active):
            xi = xs[i]
            if xi < 0:
                idxs[pos] = 0
                dxs[pos] = 0
                pref[pos] = acc
            else:
                j = ((xi * 0x9E3779B1) >> 16) % s
                idxs[pos] = j
                d = (tables_x[i][j] - xi) % p
                dxs[pos] = d
                if d != 0:
                    acc = (acc * d) % p
                pref[pos] = acc

        inv_acc = pow(acc, -1, p)
        next_active = []
        for pos in range(m - 1, -1, -1):
            i = active[pos]
            j = idxs[pos]
            d = dxs[pos]
            if d == 0:
                cur_pt = None if xs[i] < 0 else (xs[i], ys[i])
                res = ec_add(cur_pt, (tables_x[i][j], tables_y[i][j]), a, p)
                if res is None:
                    xs[i], ys[i] = -1, -1
                    key = -1
                else:
                    xs[i], ys[i] = res
                    key = (res[0] << 25) | res[1]
            else:
                if pos > 0:
                    invi = (inv_acc * pref[pos - 1]) % p
                    inv_acc = (inv_acc * d) % p
                else:
                    invi = inv_acc
                lam = ((tables_y[i][j] - ys[i]) * invi) % p
                nx = (lam * lam - xs[i] - tables_x[i][j]) % p
                ny = (lam * (xs[i] - nx) - ys[i]) % p
                xs[i], ys[i] = nx, ny
                key = (nx << 25) | ny

            steps[i] += 1
            vis_i = visited[i]
            if key in vis_i:
                taus[i] = steps[i]
            else:
                vis_i.add(key)
                next_active.append(i)
        active = next_active

    return taus


def ols_fit_1d(xs, ys):
    n = len(xs)
    mx = sum(xs) / n
    my = sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    b = sxy / sxx if sxx > 0 else 0.0
    a = my - b * mx
    ss_res = sum((y - (a + b * x)) ** 2 for x, y in zip(xs, ys))
    ss_tot = sum((y - my) ** 2 for y in ys)
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else 0.0
    return a, b, r2


def main():
    t0 = time.perf_counter()
    rng = SplitMix64(0x70671001)

    curves = []
    for bits in [12, 14, 16, 18, 20, 22]:
        p, a, b, r, G = generate_prime_order_curve_d11(bits)
        curves.append((bits, p, a, b, r, G))
    # Official 24-bit curve I-001
    p24, a24, b24, r24, G24 = 16417519, 10228913, 11336049, 16411033, (652033, 2706993)
    assert is_prime(p24) and is_prime(r24) and ec_mul(r24, G24, a24, p24) is None
    curves.append((24, p24, a24, b24, r24, G24))

    s_values = [4, 6, 8, 16]
    cells = []
    for (bits, p, a, b, r, G) in curves:
        scale = math.sqrt(math.pi * r / 2.0)
        log2N = math.log2(r)
        for s in s_values:
            c_th = math.sqrt(s / (s - 1.0))
            if bits <= 20:
                M = 2500 if s == 4 else 2000
            else:
                M = 1000
            vals = []
            rem = M
            while rem > 0:
                w = min(50, rem)
                taus = run_independent_batch(G, a, p, r, s, w, rng)
                vals.extend(t / scale for t in taus)
                rem -= w
            mean = sum(vals) / M
            var = sum((v - mean) ** 2 for v in vals) / (M - 1)
            se = math.sqrt(var / M)
            delta = mean - c_th
            z = delta / se
            cells.append({
                "bits": bits,
                "r": r,
                "log2N": round(log2N, 3),
                "s": s,
                "M": M,
                "c_th": round(c_th, 5),
                "c_emp": round(mean, 5),
                "SE": round(se, 5),
                "delta": round(delta, 5),
                "z": round(z, 2),
            })

    fits = {}
    for s in s_values:
        sub = [c for c in cells if c["s"] == s]
        l2 = [c["log2N"] for c in sub]
        il2 = [1.0 / c["log2N"] for c in sub]
        ds = [c["delta"] for c in sub]
        a1, b1, r2_1 = ols_fit_1d(l2, ds)
        a2, b2, r2_2 = ols_fit_1d(il2, ds)
        fits[f"s={s}"] = {
            "mean_delta": round(sum(ds) / len(ds), 5),
            "delta_12b": sub[0]["delta"],
            "delta_24b": sub[-1]["delta"],
            "vs_log2N": {"intercept": round(a1, 5), "slope": round(b1, 5), "R2": round(r2_1, 4)},
            "vs_inv_log2N": {"asymp_const": round(a2, 5), "slope": round(b2, 5), "R2": round(r2_2, 4)},
        }

    elapsed = round(time.perf_counter() - t0, 3)

    print("# Curve-Size Scaling Table (12-24 bits, s in {4, 6, 8, 16}):")
    for c in cells:
        print(
            f"#   {c['bits']:2d}b (r={c['r']:8d}) s={c['s']:2d} M={c['M']:4d}: "
            f"c_emp={c['c_emp']:.4f}+-{c['SE']:.4f} (th={c['c_th']:.4f}) delta={c['delta']:+.4f} (z={c['z']:+.2f})"
        )
    print("# Scaling Fits (delta(s, N) vs log2(N) and 1/log2(N)):")
    for k, v in fits.items():
        print(f"#   {k:4s}: {v}")

    max_se_12_20 = max(c["SE"] for c in cells if c["bits"] <= 20)
    max_se_all = max(c["SE"] for c in cells)
    out = {
        "ok": (len(cells) == 28 and max_se_12_20 <= 0.015),
        "total_cells": len(cells),
        "total_independent_instances": sum(c["M"] for c in cells),
        "max_SE_12_to_20b": max_se_12_20,
        "max_SE_all": max_se_all,
        "s4_delta_12b": fits["s=4"]["delta_12b"],
        "s4_delta_24b": fits["s=4"]["delta_24b"],
        "s4_mean_delta": fits["s=4"]["mean_delta"],
        "s4_slope_vs_log2N": fits["s=4"]["vs_log2N"]["slope"],
        "s4_asymp_const_inv_log2N": fits["s=4"]["vs_inv_log2N"]["asymp_const"],
        "s6_mean_delta": fits["s=6"]["mean_delta"],
        "s8_mean_delta": fits["s=8"]["mean_delta"],
        "s16_mean_delta": fits["s=16"]["mean_delta"],
        "elapsed_s": elapsed,
    }
    print(json.dumps(out))


if __name__ == "__main__":
    main()
