"""Step 3: Exact CM / Atkin-Morain scan over all fundamental discriminants
|D| <= 400000 with h(D) <= 128 (51,838 discriminants) for 185 certified primes
across 16-44 bits, including ALL sextic twists (D=3) and quartic twists (D=4),
strictly ordinary (t != 0), plus explicit h(D)=1 CM curve construction witnesses."""
import base64, bisect, json, lzma, math, os, random, time, zlib
from multiprocessing import Pool
from pathlib import Path

OUT_DIR = Path(__file__).resolve().parent
DMAX = 400000
HMAX = 128
HS = (1, 2, 4, 8, 16, 32, 64, 128)
KAPPAS = (1, 10, 100, 1000)

H1_J = {
    3: 0,
    4: 1728,
    7: -3375,
    8: 8000,
    11: -32768,
    19: -884736,
    43: -884736000,
    67: -147197952000,
    163: -262537412640768000,
}


def small_primes(lim=65536):
    s = bytearray([1]) * (lim + 1)
    s[0:2] = b"\x00\x00"
    for i in range(2, math.isqrt(lim) + 1):
        if s[i]:
            s[i * i :: i] = bytearray(len(s[i * i :: i]))
    return [i for i in range(lim + 1) if s[i]]


PR = small_primes()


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
    for p in PR:
        if p * p > n:
            break
        if n % p == 0:
            best = p
            while n % p == 0:
                n //= p
    if n > 1:
        stack = [n]
        while stack:
            m = stack.pop()
            if m == 1:
                continue
            if is_prime(m):
                if m > best:
                    best = m
            else:
                d = rho(m)
                stack.append(d)
                stack.append(m // d)
    return best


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
    """Solve t^2 + D*v^2 = 4*r (D > 0 fundamental, D = 0,3 mod 4). Returns (t, v) or None."""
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
    """Return all ordinary (t' != 0) pairs (t', v') solving t'^2 + D*v'^2 = 4*r,
    including all 6 sextic twists for D=3 and all 4 quartic twists for D=4."""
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
            continue  # exclude supersingular curves (r | t)
        out.append((t1, v1))
        out.append((-t1, v1))
    return out


def load_fundamental_table(h_file: Path, dmax: int = DMAX):
    hs = {}
    with open(h_file) as f:
        for line in f:
            n, h = map(int, line.split())
            if n <= dmax:
                hs[n] = h
    sf = bytearray([1]) * (dmax + 1)
    for p in range(2, math.isqrt(dmax) + 1):
        pp = p * p
        sf[pp::pp] = bytearray(len(sf[pp::pp]))
    full = []
    for n in range(3, dmax + 1):
        if (n % 4 == 3 and sf[n]) or (n % 4 == 0 and (n // 4) % 4 in (1, 2) and sf[n // 4]):
            full.append((n, hs[n]))
    return full


# Globals populated for multiprocessing workers
G_FUND = []
G_DS = []


def cm_cost(r: int, kap: int, D: int, h: int, B: int, Ds):
    L = math.ceil(math.log2(r))
    return L * (kap * (D + h * h) + B + bisect.bisect_right(Ds, D))


def scan_prime(r: int):
    reps = []
    for D, h in G_FUND:
        res = cornacchia4(r, D)
        if res is None:
            continue
        t, v = res
        for t1, v1 in ordinary_twists(r, D, t, v):
            N = r + 1 + t1
            reps.append((D, h, t1, v1, N, pplus(N)))
    # Compute frontier and kappa winners directly to keep output compact
    frontier = {}
    for H in HS:
        cands = [x for x in reps if x[1] <= H]
        if cands:
            best = min(cands, key=lambda x: (x[5], x[1], x[0], x[2]))
            frontier[str(H)] = [best[0], best[2], best[3], best[5]]
    cm_win = {}
    for kap in KAPPAS:
        best_cost, best = min(
            ((cm_cost(r, kap, x[0], x[1], x[5], G_DS), x) for x in reps),
            key=lambda z: (z[0], z[1][0], z[1][2]),
        )
        cm_win[str(kap)] = [best[0], best[2], best[3], best[5]]
    return {"r": r, "nreps": len(reps), "frontier": frontier, "cm": cm_win}


# EC helpers for explicit h(D)=1 CM curve construction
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


def random_point(A, B, p, rng):
    while True:
        x = rng.randrange(p)
        rhs = (pow(x, 3, p) + A * x + B) % p
        y = sqrt_mod(rhs, p)
        if y is not None:
            return (x, y)


def construct_h1_curve(r: int, D: int, N: int, rng):
    """Explicitly construct an ordinary elliptic curve y^2 = x^3 + A*x + B over F_r
    with CM by O_{Q(sqrt(-D))} (h(D)=1) and exact group order N = r + 1 + t."""
    assert D in H1_J
    j = H1_J[D] % r
    cands = []
    if D == 3:
        # Find a generator g of F_r^* / (F_r^*)^6 (non-square and non-cube)
        g = 2
        while pow(g, (r - 1) // 2, r) == 1 or pow(g, (r - 1) // 3, r) == 1:
            g += 1
        for k in range(6):
            cands.append((0, pow(g, k, r)))
    elif D == 4:
        # Find a non-square g mod r; powers g^0..g^3 cover all 4 quartic twists
        g = 2
        while pow(g, (r - 1) // 2, r) == 1:
            g += 1
        for k in range(4):
            cands.append((pow(g, k, r), 0))
    else:
        c = (j * pow((1728 - j) % r, -1, r)) % r
        A0, B0 = (3 * c) % r, (2 * c) % r
        d = 2
        while pow(d, (r - 1) // 2, r) == 1:
            d += 1
        cands.append((A0, B0))
        cands.append(((A0 * d * d) % r, (B0 * d * d * d) % r))

    # Identify unique twist whose order is N by testing 6 random points!
    matches = []
    for A, B in cands:
        assert (4 * pow(A, 3, r) + 27 * pow(B, 2, r)) % r != 0
        ok = True
        pts = []
        for _ in range(6):
            P = random_point(A, B, r, rng)
            pts.append(P)
            if ec_mul(N, P, A, r) is not None:
                ok = False
                break
        if ok:
            matches.append((A, B, pts[0]))
    assert len(matches) == 1, f"Expected unique twist for r={r}, D={D}, N={N}, got {len(matches)}"
    A, B, P = matches[0]
    return {"r": r, "D": D, "j": H1_J[D], "A": A, "B": B, "N": N, "Px": P[0], "Py": P[1]}


def _init_worker(fund, ds):
    global G_FUND, G_DS
    G_FUND = fund
    G_DS = ds


def main():
    global G_FUND, G_DS
    t0 = time.time()
    full = load_fundamental_table(OUT_DIR / "h_all.txt", DMAX)
    G_FUND = [(n, h) for n, h in full if h <= HMAX]
    G_DS = [n for n, _ in G_FUND]
    print(f"Fundamental D <= {DMAX}: {len(full)}, with h <= {HMAX}: {len(G_FUND)}")

    # Save compressed class-number table (1 byte per fundamental D: h if h<=128 else 0)
    tab = bytes(h if h <= HMAX else 0 for _, h in full)
    (OUT_DIR / "htab.z85").write_text(
        base64.b85encode(lzma.compress(tab, preset=9 | lzma.PRESET_EXTREME)).decode()
    )

    cens = json.load(open(OUT_DIR / "census_raw.json"))
    by_bin = {}
    bmin_map = {}
    bin_map = {}
    for row in cens["rows"]:
        by_bin.setdefault(row["bin"], []).append(row["r"])
        bmin_map[row["r"]] = row["Bmin"]
        bin_map[row["r"]] = row["bin"]

    primes = []
    for b in sorted(by_bin):
        primes.extend(sorted(by_bin[b])[:25])
    print(f"Scanning {len(primes)} certified primes across {len(G_FUND)} discriminants (full twists)...")

    with Pool(min(8, os.cpu_count() or 4), initializer=_init_worker, initargs=(G_FUND, G_DS)) as pool:
        recs = pool.map(scan_prime, primes, chunksize=2)

    for rec in recs:
        r = rec["r"]
        rec["bin"] = bin_map[r]
        rec["bmin"] = bmin_map[r]

    # Construct 16 explicit h(D)=1 CM curves (2 per bin)
    rng = random.Random(20261217)
    h1_curves = []
    for b in sorted(by_bin):
        brecs = [rec for rec in recs if rec["bin"] == b and "1" in rec["frontier"]]
        # Prefer showing D=3 or D=4 twists plus another h=1 discriminant when available
        chosen = []
        for rec in brecs:
            if rec["frontier"]["1"][0] in (3, 4) and len(chosen) < 1:
                chosen.append(rec)
        for rec in brecs:
            if rec not in chosen and len(chosen) < 2:
                chosen.append(rec)
        for rec in chosen:
            D, t, v, B = rec["frontier"]["1"]
            N = rec["r"] + 1 + t
            cw = construct_h1_curve(rec["r"], D, N, rng)
            cw["bin"] = b
            cw["t"] = t
            cw["v"] = v
            cw["B_smooth"] = B
            h1_curves.append(cw)

    payload = {"recs": recs, "h1_curves": h1_curves}
    (OUT_DIR / "cmdata.z85").write_text(
        base64.b85encode(zlib.compress(json.dumps(payload, separators=(",", ":")).encode(), 9)).decode()
    )
    print(f"Done Step 3 in {time.time()-t0:.2f}s! Total reps={sum(x['nreps'] for x in recs)}, "
          f"h1_curves={len(h1_curves)}, cmdata.z85={os.path.getsize(OUT_DIR / 'cmdata.z85')}B, "
          f"htab.z85={os.path.getsize(OUT_DIR / 'htab.z85')}B")


if __name__ == "__main__":
    main()
