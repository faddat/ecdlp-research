#!/usr/bin/env python3
"""T-1208 part (1): exact Tate order |Jac(C_2)| = |E_b||E_{b^2}| for C_2: y^2 = x^6 + b via Weil zeta counts on small primes,
plus six-trace (Cornacchia) certification on 16 pseudo-Mersenne prime-order j=0 curves of 10-18 bits. Stdlib only."""
import math, json, random

def isp(n):
    if n < 2: return False
    i = 2
    while i * i <= n:
        if n % i == 0: return False
        i += 1
    return True

def chi_table(p):
    t = [0] * p
    for y in range(1, p): t[y * y % p] = 1
    return t  # 1 for nonzero squares

def count_E(p, b, sq):
    # #E_b(F_p) for y^2 = x^3 + b
    n = 1
    for x in range(p):
        v = (x * x * x + b) % p
        n += 1 if v == 0 else (2 if sq[v] else 0)
    return n

def fp2_mul(u, v, p, s):
    return ((u[0] * v[0] + s * u[1] * v[1]) % p, (u[0] * v[1] + u[1] * v[0]) % p)

def fp2_pow(u, e, p, s):
    r = (1, 0)
    while e:
        if e & 1: r = fp2_mul(r, u, p, s)
        u = fp2_mul(u, u, p, s); e >>= 1
    return r

def count_C(p, b):
    """(#C(F_p), #C(F_{p^2})) for y^2 = x^6 + b, counting 2 points at infinity (monic degree 6)."""
    sq = chi_table(p)
    N1 = 2
    for x in range(p):
        v = (pow(x, 6, p) + b) % p
        N1 += 1 if v == 0 else (2 if sq[v] else 0)
    s = next(a for a in range(2, p) if not sq[a])
    squares = set()
    for u0 in range(p):
        for u1 in range(p):
            squares.add(((u0 * u0 + s * u1 * u1) % p, (2 * u0 * u1) % p))
    squares.discard((0, 0))
    N2 = 2
    for x0 in range(p):
        for x1 in range(p):
            x = (x0, x1)
            x2 = fp2_mul(x, x, p, s)
            x6 = fp2_mul(fp2_mul(x2, x2, p, s), x2, p, s)
            v = ((x6[0] + b) % p, x6[1])
            if v == (0, 0): N2 += 1
            elif v in squares: N2 += 2
    return N1, N2

def sextic_traces(p):
    for v in range(0, int(math.sqrt(4 * p / 3)) + 2):
        t2 = 4 * p - 3 * v * v
        t = math.isqrt(t2)
        if t * t == t2 and t2 >= 0:
            if (t - v) % 2: continue
            return t, v
    return None

def six_set(p):
    t0, v0 = sextic_traces(p)
    s = {t0, -t0, (t0 + 3 * v0) // 2, -(t0 + 3 * v0) // 2, (t0 - 3 * v0) // 2, -(t0 - 3 * v0) // 2}
    return s, (t0, v0)

def is_prime_order(n): return isp(n)

def lpf(n):
    best, d = 1, 2
    while d * d <= n:
        while n % d == 0: best, n = d, n // d
        d += 1
    return max(best, n) if n > 1 else best

def main():
    rows_small = []
    ok = True
    # small primes p <= 257, p = 1 mod 3, E_b prime order
    for p in [q for q in range(7, 258) if q % 3 == 1 and isp(q)]:
        if len(rows_small) >= 7: break
        sq = chi_table(p)
        for b in range(1, p):
            Eb = count_E(p, b, sq)
            if not isp(Eb): continue
            Eb2 = count_E(p, b * b % p, sq)
            N1, N2 = count_C(p, b)
            a1 = p + 1 - N1
            a2 = (a1 * a1 + N2 - (p * p + 1)) // 2
            assert (a1 * a1 + N2 - (p * p + 1)) % 2 == 0
            L1 = 1 - a1 + a2 - p * a1 + p * p
            match = (L1 == Eb * Eb2)
            ts, _ = six_set(p)
            tb, tb2 = p + 1 - Eb, p + 1 - Eb2
            rows_small.append({"p": p, "b": b, "Eb": Eb, "Eb2": Eb2, "N1": N1, "N2": N2, "L1": L1, "match": match,
                               "a1_is_tb_plus_tb2": a1 == tb + tb2, "traces_in_six": tb in ts and tb2 in ts})
            ok &= match and a1 == tb + tb2 and tb in ts and tb2 in ts
            break
    # pseudo-Mersenne curves p = 2^k - c = 1 mod 3, k = 10..18, two curves per k (18 curves)
    rows = []
    rng = random.Random(7)
    for k in range(10, 19):
        got = 0
        for c in range(1, 4000, 2):
            p = (1 << k) - c
            if not (p % 3 == 1 and isp(p)): continue
            sq = chi_table(p)
            for b in rng.sample(range(1, p), min(300, p - 1)):
                Eb = count_E(p, b, sq)
                if not isp(Eb): continue
                Eb2 = count_E(p, b * b % p, sq)
                ts, (t0, v0) = six_set(p)
                tb, tb2 = p + 1 - Eb, p + 1 - Eb2
                good = tb in ts and tb2 in ts and tb != tb2
                ok &= good
                rows.append({"k": k, "c": c, "p": p, "b": b, "r": Eb, "t0": t0, "v0": v0, "t_b": tb, "t_b2": tb2, "Eb2": Eb2,
                             "Eb2_largest_prime": lpf(Eb2), "Eb2_prime": isp(Eb2), "traces_ok": good})
                got += 1
                break
            if got >= 2: break
    print("small-prime rows", len(rows_small), "all match", all(r["match"] for r in rows_small))
    print("pseudo-Mersenne curves", len(rows), "bits", sorted({r["k"] for r in rows}), "all traces ok", all(r["traces_ok"] for r in rows))
    json.dump({"small": rows_small, "curves": rows}, open("census1.json", "w"), indent=1)
    ok &= len(rows_small) >= 6 and len(rows) >= 16
    print("ECDLP_RESULT_JSON: " + json.dumps({"ok": bool(ok)}))

if __name__ == "__main__":
    main()
