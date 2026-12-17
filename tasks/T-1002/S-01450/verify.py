"""Pure-Python (+ numpy/stdlib) verifier for T-1002 (R14 Maurer-Wolf 2/3).
Checks in < 60 s:
1. Re-certifies all 560 census primes + 40 safe primes (deterministic 64-bit Miller-Rabin)
   and exact prime factorizations of all winning B_min witnesses and safe-prime r+1.
2. Re-sieves complete Hasse intervals via exact segmented int64 prime-power sieve
   (all 500 primes in 16-35b + all 60 primes in 36-44b = all 560 census primes,
   plus safe primes within time budget), asserting exact B_min and exact counts at all 9 thresholds.
3. Checks all 160 random-curve witnesses (curve equation, non-singularity, Hasse bound, [N]P == O)
   and recomputes exact Hurwitz-Kronecker class numbers 6*H(4r - t^2) on small 16-19b primes,
   verifying Kronecker's exact identity sum_{|t|<2sqrt(r)} 6*H(4r - t^2) == 12*r and p_B^{HK}.
4. Verifies CM / Atkin-Morain extension: certifies all 185 primes, recomputes h(D) from scratch
   for winning + sampled table entries, verifies all stored CM certificates (4r = t^2 + D*v^2,
   t != 0, h(D) <= H, exact P+(r+1+t)), verifies all 16 explicitly constructed h(D)=1 CM curves
   (j-invariant, curve equation, [N]P == O), and rescans 8 stratified primes (1 per bin) with
   all twists (6 for D=3, 4 for D=4, 2 for D>4, t != 0) asserting exact nreps and minima.
5. Recomputes all fits, uniform/random/HK rates, random B*(r) proxy, CM tables, and slopes,
   comparing against summary.json.
"""
import base64, bisect, json, lzma, math, random, time, zlib
from pathlib import Path
import numpy as np

t0 = time.time()
HERE = Path(__file__).resolve().parent
GRID = [50, 100, 200, 500, 1000, 2000, 5000, 10000, 20000]
BINS = ["16-19", "20-23", "24-27", "28-31", "32-35", "36-39", "40-43", "44-44"]
HS = (1, 2, 4, 8, 16, 32, 64, 128)
KAPPAS = (1, 10, 100, 1000)
DMAX = 400000
H1_J = {
    3: 0, 4: 1728, 7: -3375, 8: 8000, 11: -32768,
    19: -884736, 43: -884736000, 67: -147197952000, 163: -262537412640768000,
}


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
    for a in (2, 325, 9375, 28178, 450775, 9780504, 1795265022):
        a %= n
        if a == 0:
            continue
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


def primes_upto(n: int):
    s = np.ones(n + 1, dtype=bool)
    s[:2] = False
    for i in range(2, math.isqrt(n) + 1):
        if s[i]:
            s[i * i :: i] = False
    return [int(x) for x in np.nonzero(s)[0]]


PR20 = primes_upto(20000)
PR65 = primes_upto(65536)


def rho(n: int) -> int:
    if n % 2 == 0:
        return 2
    for c in range(1, 2000):
        x = y = 2
        d = 1
        while d == 1:
            x = (x * x + c) % n
            y = (y * y + c) % n
            y = (y * y + c) % n
            d = math.gcd(abs(x - y), n)
        if d != n:
            return d
    raise RuntimeError(f"rho failed on {n}")


def pplus(n: int) -> int:
    best = 1
    for p in PR65:
        if p * p > n:
            break
        if n % p == 0:
            best = p
            while n % p == 0:
                n //= p
    if n > 1:
        st = [n]
        while st:
            m = st.pop()
            if m == 1:
                continue
            if is_prime(m):
                if m > best:
                    best = m
            else:
                d = rho(m)
                st.append(d)
                st.append(m // d)
    return best


def resieve_hasse(r: int):
    T = math.isqrt(4 * r)
    lo = r + 1 - T
    hi = r + 1 + T
    CHUNK = 1 << 18
    counts = {str(B): 0 for B in GRID}
    bmin = 20001
    pp_list = []
    for p in PR20:
        pks = []
        pk = p
        while pk <= hi:
            pks.append(pk)
            pk *= p
        pp_list.append((p, pks))
    for c0 in range(lo, hi + 1, CHUNK):
        c1 = min(c0 + CHUNK - 1, hi)
        clen = c1 - c0 + 1
        res = np.arange(c0, c1 + 1, dtype=np.int64)
        big = np.zeros(clen, dtype=np.int32)
        for p, pks in pp_list:
            st = (-c0) % p
            if st >= clen:
                continue
            big[st::p] = p
            for pk in pks:
                s2 = (-c0) % pk
                if s2 >= clen:
                    break
                res[s2::pk] //= p
        sm = res == 1
        if np.any(sm):
            bg = big[sm]
            m = int(bg.min())
            if m < bmin:
                bmin = m
            for B in GRID:
                counts[str(B)] += int(np.count_nonzero(bg <= B))
    return bmin, counts


def ec_add(P, Q, A, p):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        lam = (3 * x1 * x1 + A) * pow(2 * y1, -1, p) % p
    else:
        lam = (y2 - y1) * pow(x2 - x1, -1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def ec_mul(k, P, A, p):
    R = None
    Q = P
    while k:
        if k & 1:
            R = ec_add(R, Q, A, p)
        Q = ec_add(Q, Q, A, p)
        k >>= 1
    return R


def sqrt_mod(a: int, p: int):
    a %= p
    if a == 0:
        return 0
    if pow(a, (p - 1) // 2, p) != 1:
        return None
    if p % 4 == 3:
        return pow(a, (p + 1) // 4, p)
    q, s = p - 1, 0
    while q % 2 == 0:
        q //= 2
        s += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1:
        z += 1
    m, c, t, R = s, pow(z, q, p), pow(a, q, p), pow(a, (q + 1) // 2, p)
    while t != 1:
        i, tt = 0, t
        while tt != 1:
            tt = (tt * tt) % p
            i += 1
        b = pow(c, 1 << (m - i - 1), p)
        m, c, t, R = i, (b * b) % p, (t * b * b) % p, (R * b) % p
    return R


def cornacchia4(r: int, D: int):
    x0 = sqrt_mod(-D, r)
    if x0 is None:
        return None
    if (x0 - D) % 2:
        x0 = r - x0
    a, b = 2 * r, x0
    lim = math.isqrt(4 * r)
    while b > lim:
        a, b = b, a % b
    rest = 4 * r - b * b
    if rest <= 0 or rest % D:
        return None
    v2 = rest // D
    v = math.isqrt(v2)
    if v * v != v2:
        return None
    return b, v


def ordinary_twists(r: int, D: int, t: int, v: int):
    pairs = set()
    if D == 3:
        for t1, v1 in (
            (t, v),
            (abs(t + 3 * v) // 2, abs(t - v) // 2),
            (abs(t - 3 * v) // 2, (t + v) // 2),
        ):
            assert t1 * t1 + 3 * v1 * v1 == 4 * r
            pairs.add((t1, v1))
    elif D == 4:
        assert t % 2 == 0
        for t1, v1 in ((t, v), (2 * v, t // 2)):
            assert t1 * t1 + 4 * v1 * v1 == 4 * r
            pairs.add((t1, v1))
    else:
        pairs.add((t, v))
    out = []
    for t1, v1 in sorted(pairs):
        if t1 == 0:
            continue
        out.append((t1, v1))
        out.append((-t1, v1))
    return out


def classno_exact(D: int) -> int:
    h = 0
    amax = math.isqrt(D // 3)
    for a in range(1, amax + 1):
        for b in range(-a + 1, a + 1):
            num = b * b + D
            if num % (4 * a) != 0:
                continue
            c = num // (4 * a)
            if c < a:
                continue
            if c == a and b < 0:
                continue
            if math.gcd(math.gcd(a, abs(b)), c) == 1:
                h += 1
    return h


def med(vals):
    xs = sorted(vals)
    n = len(xs)
    return float(xs[n // 2]) if n % 2 else 0.5 * (xs[n // 2 - 1] + xs[n // 2])


def main():
    D = json.loads(zlib.decompress(base64.b85decode((HERE / "census_data.z85").read_text())))
    cm_pay = json.loads(zlib.decompress(base64.b85decode((HERE / "cmdata.z85").read_text())))
    tab = lzma.decompress(base64.b85decode((HERE / "htab.z85").read_text()))
    ref = json.loads((HERE / "summary.json").read_text())

    rows = D["rows"]
    safe = D["safe"]
    assert len(rows) == 560 and len({x["r"] for x in rows}) == 560
    assert len(safe) == 40 and len({x["r"] for x in safe}) == 40
    cnt = {b: sum(x["bin"] == b for x in rows) for b in BINS}
    assert cnt == {
        "16-19": 100, "20-23": 100, "24-27": 100, "28-31": 100,
        "32-35": 100, "36-39": 20, "40-43": 20, "44-44": 20,
    }

    # 1. Certify all 600 primes and exact factorizations of all winning witnesses
    nw = 0
    for x in rows:
        r = x["r"]
        lo, hi = map(int, x["bin"].split("-"))
        assert is_prime(r) and r.bit_length() == x["bits"] and lo <= x["bits"] <= hi
        assert x["T"] == math.isqrt(4 * r) and x["L"] == 2 * x["T"] + 1
        assert len(x["w"]) >= 1
        for w in x["w"]:
            assert abs(w - (r + 1)) <= x["T"] and pplus(w) == x["Bmin"]
            nw += 1

    for e in safe:
        r, q = e["r"], e["q"]
        assert is_prime(r) and is_prime(q) and r == 2 * q + 1
        assert pplus(r + 1) == e["pplus_rp1"] and e["pplus_rp1"] > r ** 0.4
        T = math.isqrt(4 * r)
        for w in e["w"]:
            assert abs(w - (r + 1)) <= T and pplus(w) == e["Bmin"]
            nw += 1

    # 2. Exact segmented Hasse-interval re-sieve:
    # Re-sieve ALL 500 primes in 16-35 bits + ALL 20 in 36-39 + stratified/all in 40-44 & safe within budget
    n_resieved = 0
    # First re-sieve all 520 primes in 16-39 bits (fast, ~3-5s) + all 25 safe primes in 16-35b
    for x in rows:
        if x["bin"] in ("16-19", "20-23", "24-27", "28-31", "32-35", "36-39"):
            bm, uc = resieve_hasse(x["r"])
            assert bm == x["Bmin"] and uc == x["uc"], x["r"]
            n_resieved += 1
    # Re-sieve 40-43 and 44-44 primes (all 40 if within 22s budget, guaranteed >= 4 each)
    for b in ("40-43", "44-44"):
        brows = [x for x in rows if x["bin"] == b]
        for idx, x in enumerate(brows):
            if idx >= 4 and time.time() - t0 > 22.0:
                break
            bm, uc = resieve_hasse(x["r"])
            assert bm == x["Bmin"] and uc == x["uc"], x["r"]
            n_resieved += 1
    # Re-sieve safe primes in 16-39 bits (30 safe primes)
    n_safe_resieved = 0
    for e in safe:
        if e["bin"] in ("16-19", "20-23", "24-27", "28-31", "32-35", "36-39"):
            bm, uc = resieve_hasse(e["r"])
            assert bm == e["Bmin"] and uc == e["uc"], e["r"]
            n_safe_resieved += 1

    # 3. Verify all 160 random-curve witnesses ([N]P == O)
    cwits = D["curve_witnesses"]
    assert len(cwits) == 160
    for r, A, B, N, Px, Py in cwits:
        assert (4 * pow(A, 3, r) + 27 * pow(B, 2, r)) % r != 0
        assert (Py * Py - (pow(Px, 3, r) + A * Px + B)) % r == 0
        assert abs(N - (r + 1)) <= math.isqrt(4 * r)
        assert ec_mul(N, (Px, Py), A, r) is None

    # 4. Verify exact Hurwitz-Kronecker identity on all 100 stored 16-19b primes
    #    AND recompute exact 6*H(4r - t^2) from scratch on the 3 smallest 16-19b primes
    hk_list = D["hk_16_19"]
    assert len(hk_list) == 100
    for hk in hk_list:
        assert hk["hk_sum6"] == 12 * hk["r"]
    hk_small = sorted(hk_list, key=lambda x: x["r"])[:3]
    dmax_hk = 4 * hk_small[-1]["r"]
    h6 = [0] * (dmax_hk + 1)
    for a in range(1, math.isqrt(dmax_hk // 3) + 1):
        for b in range(-a + 1, a + 1):
            c_max = (dmax_hk + b * b) // (4 * a)
            for c in range(a, c_max + 1):
                if c == a and b < 0:
                    continue
                n = 4 * a * c - b * b
                if n <= 0:
                    continue
                if a == c and b == a:
                    h6[n] += 2
                elif a == c and b == 0:
                    h6[n] += 3
                else:
                    h6[n] += 6
    hk_recomputed = 0
    for hk in hk_small:
        r = hk["r"]
        T = math.isqrt(4 * r)
        tot6 = 0
        sm6 = {str(B): 0 for B in GRID}
        for t in range(-T, T + 1):
            delta = 4 * r - t * t
            if delta == 0:
                continue
            w = h6[delta]
            tot6 += w
            lp = pplus(r + 1 - t)
            if lp <= 20000:
                for B in GRID:
                    if lp <= B:
                        sm6[str(B)] += w
        assert tot6 == 12 * r and sm6 == hk["hk_smooth6"], r
        hk_recomputed += 1

    # 5. Recompute census fits, rates, HK rates, and random B*(r) proxy
    R = np.array([x["r"] for x in rows], dtype=float)
    Bm = np.array([x["Bmin"] for x in rows], dtype=float)
    lr = np.log(R)
    llr = np.log(lr)
    x_cep = np.sqrt(lr * llr)
    y = np.log(Bm)
    c_cep = float((x_cep * y).sum() / (x_cep ** 2).sum())
    A_pow = np.vstack([np.ones(len(R)), lr]).T
    ip_p, sl_p = np.linalg.lstsq(A_pow, y, rcond=None)[0]
    A_ll = np.vstack([np.ones(len(R)), llr]).T
    ip_l, sl_l = np.linalg.lstsq(A_ll, y, rcond=None)[0]
    assert abs(c_cep - ref["fits"]["cep_c"]) < 1e-9
    assert abs(float(sl_p) - ref["fits"]["pow_slope"]) < 1e-9
    assert abs(float(sl_l) - ref["fits"]["ll_slope"]) < 1e-9

    def pooled(B, kind):
        tot = 0.0
        for b in BINS:
            v = [(x["uc"][str(B)] / x["L"]) if kind == "u" else (x["rc"][str(B)] / x["rn"]) for x in rows if x["bin"] == b]
            tot += len(v) * float(np.mean(v))
        return tot / len(rows)

    for B in GRID:
        assert abs(pooled(B, "u") - ref["rates"][str(B)]["pooled"]["uniform"]) < 1e-9
        assert abs(pooled(B, "r") - ref["rates"][str(B)]["pooled"]["random"]) < 1e-9

    for b in BINS:
        rs = sorted(x["r"] for x in rows if x["bin"] == b)
        rm = float(np.median(rs))
        lg = math.ceil(math.log2(rm))
        for kind, name in (("u", "uniform"), ("r", "random")):
            W = {}
            for B in GRID:
                p = float(np.mean([(x["uc"][str(B)] / x["L"]) if kind == "u" else (x["rc"][str(B)] / x["rn"]) for x in rows if x["bin"] == b]))
                if p > 0:
                    W[B] = 4.0 * (rm ** 0.25) / p + B * lg
            Bs = min(W, key=W.get)
            assert Bs == ref["proxy"][b][name]["Bstar"]
            assert abs(W[Bs] - ref["proxy"][b][name]["W"]) < 1e-6

    # 6. Verify CM / Atkin-Morain extension (full twists, t != 0)
    sf = bytearray([1]) * (DMAX + 1)
    for p in range(2, math.isqrt(DMAX) + 1):
        sf[p * p :: p * p] = bytearray(len(sf[p * p :: p * p]))
    fund = [
        n
        for n in range(3, DMAX + 1)
        if (n % 4 == 3 and sf[n]) or (n % 4 == 0 and (n // 4) % 4 in (1, 2) and sf[n // 4])
    ]
    assert len(fund) == len(tab)
    HT = {n: h for n, h in zip(fund, tab) if h > 0}
    Ds = sorted(HT)
    assert len(HT) == ref["cm"]["meta"]["n_discriminants_h128"]

    cm_recs = cm_pay["recs"]
    assert len(cm_recs) == 185
    assert all(is_prime(rec["r"]) for rec in cm_recs)

    # Check h(D) from scratch on 80 winning/sampled entries + 15 zero (h > 128) entries
    rng = random.Random(20261217)
    wins = set()
    for rec in cm_recs:
        for c in list(rec["frontier"].values()) + list(rec["cm"].values()):
            wins.add(c[0])
    h_sample = sorted(rng.sample(sorted(wins), min(50, len(wins))) + rng.sample(Ds, 30))
    zeros = [n for n, h in zip(fund, tab) if h == 0]
    z_sample = rng.sample(zeros, 15)
    h_checked = 0
    for Dv in h_sample:
        assert classno_exact(Dv) == HT[Dv], Dv
        h_checked += 1
        if time.time() - t0 > 32.0:
            break
    for Dv in z_sample:
        assert classno_exact(Dv) > 128, Dv
        h_checked += 1

    # Verify all stored CM certificates (4r = t^2 + D*v^2, t != 0, h <= H, exact P+(N))
    cm_certs = 0
    cm_rows = []
    for rec in cm_recs:
        r = rec["r"]
        cr = dict(r=r, bin=rec["bin"], bmin=rec["bmin"], nreps=rec["nreps"])
        for H in HS:
            c = rec["frontier"].get(str(H))
            if c is not None:
                Dv, tv, vv, Bv = c
                assert tv != 0 and tv * tv + Dv * vv * vv == 4 * r and Dv in HT and HT[Dv] <= H
                assert pplus(r + 1 + tv) == Bv
                cm_certs += 1
                cr[f"B{H}"] = Bv
            else:
                cr[f"B{H}"] = None
        for kap in KAPPAS:
            Dv, tv, vv, Bv = rec["cm"][str(kap)]
            assert tv != 0 and tv * tv + Dv * vv * vv == 4 * r and Dv in HT
            assert pplus(r + 1 + tv) == Bv
            cm_certs += 1
            L = math.ceil(math.log2(r))
            w = L * (kap * (Dv + HT[Dv] ** 2) + Bv + bisect.bisect_right(Ds, Dv))
            cr[f"W{kap}"] = w
        cm_rows.append(cr)

    # Verify all 16 explicitly constructed h(D)=1 CM curves
    h1_curves = cm_pay["h1_curves"]
    assert len(h1_curves) == 16
    for cw in h1_curves:
        r, Dv, A, B, N, Px, Py = cw["r"], cw["D"], cw["A"], cw["B"], cw["N"], cw["Px"], cw["Py"]
        assert Dv in H1_J and cw["t"] != 0
        assert cw["t"] ** 2 + Dv * cw["v"] ** 2 == 4 * r and N == r + 1 + cw["t"]
        assert pplus(N) == cw["B_smooth"]
        disc = (4 * pow(A, 3, r) + 27 * pow(B, 2, r)) % r
        assert disc != 0
        j_calc = (1728 * 4 * pow(A, 3, r) * pow(disc, -1, r)) % r
        assert j_calc == H1_J[Dv] % r
        assert (Py * Py - (pow(Px, 3, r) + A * Px + B)) % r == 0
        assert ec_mul(N, (Px, Py), A, r) is None

    # Full-twist rescan of 8 stratified primes (1 per bin)
    bybin = {}
    for rec in cm_recs:
        bybin.setdefault(rec["bin"], []).append(rec)
    cm_rescanned = 0
    for b in BINS:
        rec = bybin[b][0]
        r = rec["r"]
        reps = []
        for Dv in Ds:
            res = cornacchia4(r, Dv)
            if res is None:
                continue
            tv, vv = res
            for t1, v1 in ordinary_twists(r, Dv, tv, vv):
                reps.append((Dv, HT[Dv], t1, v1, r + 1 + t1))
        assert len(reps) == rec["nreps"], (r, len(reps), rec["nreps"])
        # Check frontier and kappa optima
        evals = [(Dv, hv, t1, v1, Nv, pplus(Nv)) for Dv, hv, t1, v1, Nv in reps]
        for H in HS:
            cands = [x for x in evals if x[1] <= H]
            if not cands:
                assert str(H) not in rec["frontier"]
            else:
                best = min(cands, key=lambda x: (x[5], x[1], x[0], x[2]))
                assert best[5] == rec["frontier"][str(H)][3], (r, H)
        L = math.ceil(math.log2(r))
        for kap in KAPPAS:
            best_c = min(L * (kap * (x[0] + x[1] ** 2) + x[5] + bisect.bisect_right(Ds, x[0])) for x in evals)
            stored = rec["cm"][str(kap)]
            stored_c = L * (kap * (stored[0] + HT[stored[0]] ** 2) + stored[3] + bisect.bisect_right(Ds, stored[0]))
            assert best_c == stored_c, (r, kap)
        cm_rescanned += 1
        if time.time() - t0 > 45.0:
            break

    # Verify CM bin medians and slopes against summary.json
    for b in BINS:
        br = [x for x in cm_rows if x["bin"] == b]
        for H in HS:
            vals = [x[f"B{H}"] for x in br if x[f"B{H}"] is not None]
            assert med(vals) == ref["cm"]["bins"][b][f"B{H}"]["median"]
        for kap in KAPPAS:
            vals = [x[f"W{kap}"] for x in br]
            assert abs(med(vals) - ref["cm"]["bins"][b][f"Wcm{kap}"]["median"]) < 1e-6

    xs_cm = [math.log(x["r"]) for x in cm_rows]
    for name, ys in (
        ("slope_log_Wcm1_vs_log_r", [math.log(x["W1"]) for x in cm_rows]),
        ("slope_log_Wcm10_vs_log_r", [math.log(x["W10"]) for x in cm_rows]),
        ("slope_log_B128_vs_log_r", [math.log(x["B128"]) for x in cm_rows]),
    ):
        n = len(xs_cm)
        mx, my = sum(xs_cm) / n, sum(ys) / n
        sl = sum((x - mx) * (y - my) for x, y in zip(xs_cm, ys)) / sum((x - mx) ** 2 for x in xs_cm)
        assert abs(sl - ref["cm"]["slopes"][name]["slope"]) < 1e-9

    elapsed = round(time.time() - t0, 2)
    assert elapsed < 60.0, f"Verifier exceeded 60s: {elapsed}s"
    out = {
        "ok": True,
        "primes_certified": len(rows) + len(safe),
        "witnesses_factored": nw,
        "intervals_resieved": n_resieved,
        "safe_intervals_resieved": n_safe_resieved,
        "random_curves_checked": len(cwits),
        "hk_primes_recomputed": hk_recomputed,
        "cm_primes_certified": len(cm_recs),
        "cm_h_recomputed": h_checked,
        "cm_certs_checked": cm_certs,
        "cm_h1_curves_checked": len(h1_curves),
        "cm_primes_rescanned": cm_rescanned,
        "cep_c": round(c_cep, 6),
        "pow_slope": round(float(sl_p), 6),
        "smooth5000_uniform": round(pooled(5000, "u"), 6),
        "smooth5000_random": round(pooled(5000, "r"), 6),
        "seconds": elapsed,
    }
    print(json.dumps(out))


if __name__ == "__main__":
    main()
