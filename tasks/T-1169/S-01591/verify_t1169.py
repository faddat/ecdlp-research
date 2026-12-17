#!/usr/bin/env python3
"""
Pure-Python 3 stdlib verifier for T-1169:
Imaginary-quadratic endomorphism discriminant barrier, unit-group rigidity,
and non-unit endomorphism orbit-order lower bound across all 9 Heegner
class-number-1 discriminants D in {-3, -4, -7, -8, -11, -19, -43, -67, -163}.
"""
import json
import math
import time


def q_mul(s, d, z, w):
    a1, b1 = z
    a2, b2 = w
    return (a1 * a2 - d * b1 * b2, a1 * b2 + b1 * a2 + s * b1 * b2)


def q_conj(s, z):
    a, b = z
    return (a + s * b, -b)


def q_norm(s, d, z):
    a, b = z
    return a * a + s * a * b + d * b * b


def q_trace(s, z):
    a, b = z
    return 2 * a + s * b


def q_pow_phi(s, d, k):
    res = (1, 0)
    base = (0, 1)
    while k > 0:
        if k & 1:
            res = q_mul(s, d, res, base)
        base = q_mul(s, d, base, base)
        k >>= 1
    return res


def is_prime(n):
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = 3
    while d * d <= n:
        if n % d == 0:
            return False
        d += 2
    return True


def prime_factors(n):
    facs = []
    d = 2
    while d * d <= n:
        if n % d == 0:
            e = 0
            while n % d == 0:
                n //= d
                e += 1
            facs.append((d, e))
        d += 1 if d == 2 else 2
    if n > 1:
        facs.append((n, 1))
    return facs


def mult_order(lam, r):
    lam %= r
    if lam == 0:
        return 0
    order = r - 1
    for p, _ in prime_factors(order):
        while order % p == 0 and pow(lam, order // p, r) == 1:
            order //= p
    return order


def sqrt_mod_prime(a, p):
    a %= p
    if a == 0:
        return 0
    if pow(a, (p - 1) // 2, p) != 1:
        return None
    if p % 4 == 3:
        return pow(a, (p + 1) // 4, p)
    # Tonelli-Shanks
    q = p - 1
    s = 0
    while q % 2 == 0:
        q //= 2
        s += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1:
        z += 1
    m = s
    c = pow(z, q, p)
    t = pow(a, q, p)
    r = pow(a, (q + 1) // 2, p)
    while t != 1:
        i = 1
        tmp = (t * t) % p
        while tmp != 1:
            tmp = (tmp * tmp) % p
            i += 1
        b = pow(c, 1 << (m - i - 1), p)
        m = i
        c = (b * b) % p
        t = (t * c) % p
        r = (r * b) % p
    return r


def main():
    t0 = time.perf_counter()

    # All 9 Heegner class-number-1 fundamental discriminants D = s^2 - 4*d < 0
    # Maximal order O_K = Z[phi] where phi^2 - s*phi + d = 0:
    #   D = 0 mod 4 -> s = 0, d = |D|/4
    #   D = 1 mod 4 -> s = 1 (or -1 for D=-3), d = (1 + |D|)/4
    heegner = [
        (-3, -1, 1),
        (-4, 0, 1),
        (-7, 1, 2),
        (-8, 0, 2),
        (-11, 1, 3),
        (-19, 1, 5),
        (-43, 1, 11),
        (-67, 1, 17),
        (-163, 1, 41),
    ]

    disc_records = []
    total_norm_mul_checks = 0
    total_nonscalar_checks = 0
    total_lucas_checks = 0
    total_orbit_checks = 0
    all_bounds_ok = True

    for D, s, d in heegner:
        absD = -D
        assert s * s - 4 * d == D

        # 1. Exhaustive unit count and minimal non-scalar degree in box [-12, 12] x [-12, 12]
        units = []
        min_nonscalar_norm = None
        for a in range(-12, 13):
            for b in range(-12, 13):
                nrm = q_norm(s, d, (a, b))
                tr = q_trace(s, (a, b))
                assert 4 * nrm == tr * tr + absD * b * b
                assert q_mul(s, d, (a, b), q_conj(s, (a, b))) == (nrm, 0)
                if nrm == 1:
                    units.append((a, b))
                if b != 0:
                    total_nonscalar_checks += 1
                    assert 4 * nrm >= absD
                    if min_nonscalar_norm is None or nrm < min_nonscalar_norm:
                        min_nonscalar_norm = nrm

        expected_units = 6 if D == -3 else (4 if D == -4 else 2)
        assert len(units) == expected_units
        expected_min_deg = (absD + 3) // 4
        assert min_nonscalar_norm == expected_min_deg

        # 2. Multiplicativity spot checks
        for z in [(1, 1), (-2, 1), (3, -1), (0, 1)]:
            for w in [(2, -1), (-1, 2), (1, 0), (0, -1)]:
                assert q_norm(s, d, q_mul(s, d, z, w)) == q_norm(s, d, z) * q_norm(s, d, w)
                total_norm_mul_checks += 1

        # 3. Lucas power checks k = 1..20
        for k in range(1, 21):
            pk = q_pow_phi(s, d, k)
            nk = q_norm(s, d, pk)
            vk = q_trace(s, pk)
            assert nk == d ** k
            assert vk * vk <= 4 * (d ** k)
            nm1 = q_norm(s, d, (pk[0] - 1, pk[1]))
            assert nm1 == d ** k - vk + 1
            if d >= 2:
                assert 1 <= nm1 <= 2 * (d ** k) + 2
                assert (nm1 - d ** k - 1) ** 2 <= 4 * (d ** k)
                if k % 2 == 0:
                    m = k // 2
                    assert nm1 <= (d ** m + 1) ** 2
            total_lucas_checks += 1

        # 4. Prime-modulus orbit divisibility & lower-bound checks for d >= 2
        orbit_samples = []
        if d >= 2:
            # Find first 10 primes r > 50 where D is a quadratic residue mod r
            r = 53
            while len(orbit_samples) < 10:
                if is_prime(r):
                    sq = sqrt_mod_prime(D % r, r)
                    if sq is not None:
                        lam = ((s + sq) * pow(2, -1, r)) % r
                        assert (lam * lam - s * lam + d) % r == 0
                        k = mult_order(lam, r)
                        # Verify r | N(phi^k - 1) using modular Lucas exponentiation
                        # Compute exact N(phi^k - 1) when k <= 60; otherwise verify mod r
                        pk_mod = (1, 0)
                        base_mod = (0, 1)
                        kk = k
                        while kk > 0:
                            if kk & 1:
                                a1, b1 = pk_mod
                                a2, b2 = base_mod
                                pk_mod = ((a1 * a2 - d * b1 * b2) % r, (a1 * b2 + b1 * a2 + s * b1 * b2) % r)
                            a1, b1 = base_mod
                            base_mod = ((a1 * a1 - d * b1 * b1) % r, (2 * a1 * b1 + s * b1 * b1) % r)
                            kk >>= 1
                        nm1_mod = q_norm(s, d, (pk_mod[0] - 1, pk_mod[1])) % r
                        assert nm1_mod == 0
                        # Verify r <= 2 * d^k + 2 (always true since k >= log_d((r-2)/2))
                        lb_k = math.ceil(math.log((r - 2) / 2.0, d))
                        assert k >= lb_k
                        if k <= 40:
                            pk_exact = q_pow_phi(s, d, k)
                            nm1_exact = q_norm(s, d, (pk_exact[0] - 1, pk_exact[1]))
                            assert nm1_exact % r == 0
                            assert r <= nm1_exact <= 2 * (d ** k) + 2
                            if k % 2 == 0:
                                assert r <= (d ** (k // 2) + 1) ** 2
                        orbit_samples.append({"r": r, "lam": lam, "ord_r_lam": k, "min_k_bound": lb_k})
                        total_orbit_checks += 1
                r += 2

        disc_records.append({
            "D": D,
            "s": s,
            "d": d,
            "unit_count": len(units),
            "min_nonscalar_deg": min_nonscalar_norm,
            "expected_ceil_absD_div_4": expected_min_deg,
            "orbit_samples_count": len(orbit_samples),
            "min_observed_ord_r": min((x["ord_r_lam"] for x in orbit_samples), default=None),
        })

    # 5. Quotient-walk net-work penalty & 2D GLV-MITM verification
    for r in [1009, 65537, 1048583]:
        for k in [2, 3, 5, 10, 25]:
            T = math.isqrt((r + k - 1) // k) + 1
            assert k * T * T >= r
            for c in [1, 2, 3]:
                W = k * c * T
                assert W * W >= r * k * c * c
        m = math.isqrt(r) + 1
        k_steps = (r + 4 * m - 1) // (4 * m)
        assert r <= 4 * m * k_steps
        assert r <= (m + k_steps) ** 2

    elapsed = round(time.perf_counter() - t0, 4)
    summary = {
        "ok": True,
        "heegner_discriminants_verified": len(disc_records),
        "unit_counts": {str(rec["D"]): rec["unit_count"] for rec in disc_records},
        "min_nonscalar_degrees": {str(rec["D"]): rec["min_nonscalar_deg"] for rec in disc_records},
        "total_norm_mul_checks": total_norm_mul_checks,
        "total_nonscalar_checks": total_nonscalar_checks,
        "total_lucas_checks": total_lucas_checks,
        "total_orbit_checks": total_orbit_checks,
        "all_bounds_ok": all_bounds_ok,
    }
    full_out = {
        "summary": summary,
        "discriminants": disc_records,
        "elapsed_s": elapsed,
    }
    with open("t1169_results.json", "w", encoding="utf-8") as f:
        json.dump(full_out, f, indent=2)
    print(json.dumps(summary, separators=(",", ":")))


if __name__ == "__main__":
    main()
