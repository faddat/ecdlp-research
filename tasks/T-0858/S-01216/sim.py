import sys, json, math, random, time, statistics

M64 = (1 << 64) - 1
def H(v):
    return ((v * 0x9E3779B97F4A7C15) & M64) ^ (v >> 7)

def is_prime(n):
    if n < 2: return False
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % q == 0: return n == q
    d, s = n-1, 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x = pow(a, d, n)
        if x in (1, n-1): continue
        for _ in range(s-1):
            x = x*x % n
            if x == n-1: break
        else: return False
    return True

def rand_prime(rng, bits):
    while True:
        n = rng.getrandbits(bits) | (1 << (bits-1)) | 1
        if is_prime(n): return n

# ---- abstract walk on Z_r (identity of a point R = aP+bQ is a+b*k mod r) ----
def solve_abstract(r, k, s, T, d, rng):
    """Shared-table r-adding DP rho in the exponent representation.
    Returns (ops, recovered_k)."""
    tab = [(rng.randrange(r), rng.randrange(r)) for _ in range(s)]
    mask = (1 << d) - 1
    A = [rng.randrange(r) for _ in range(T)]
    B = [rng.randrange(r) for _ in range(T)]
    V = [(A[i] + B[i]*k) % r for i in range(T)]
    seen = {}
    ops = 0
    while True:
        for i in range(T):
            h = H(V[i])
            j = h % s
            al, be = tab[j]
            A[i] = (A[i] + al) % r; B[i] = (B[i] + be) % r
            V[i] = (V[i] + al + be*k) % r
            ops += 1
            if (H(V[i]) >> 20) & mask == 0:
                v = V[i]
                if v in seen:
                    a2, b2 = seen[v]
                    if b2 != B[i]:
                        kk = (A[i] - a2) * pow(b2 - B[i], -1, r) % r
                        return ops, kk
                else:
                    seen[v] = (A[i], B[i])
                A[i] = rng.randrange(r); B[i] = rng.randrange(r)
                V[i] = (A[i] + B[i]*k) % r

def model_median(r, s, T, d):
    # pre-registered heuristic: birthday median with Teske inflation (1+1/s)
    # plus lockstep detection delay T/theta (no fitted constants)
    rp = r / (1 + 1.0/s)
    return math.sqrt(2*math.log(2)*rp) + T * (1 << d)

def median_ci(xs):
    xs = sorted(xs); n = len(xs)
    lo = xs[max(0, int(n/2 - 0.98*math.sqrt(n)) - 0)]
    hi = xs[min(n-1, int(n/2 + 0.98*math.sqrt(n)))]
    return lo, hi

# ---- real-curve end-to-end check (small sizes), verifies Q == [n]P ----
def ec_add(p, a, P, Q):
    if P is None: return Q
    if Q is None: return P
    x1,y1 = P; x2,y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0: return None
        l = (3*x1*x1 + a) * pow(2*y1, -1, p) % p
    else:
        l = (y2-y1) * pow(x2-x1, -1, p) % p
    x3 = (l*l - x1 - x2) % p
    return (x3, (l*(x1-x3) - y1) % p)

def ec_mul(p, a, n, P):
    R = None
    while n:
        if n & 1: R = ec_add(p, a, R, P)
        P = ec_add(p, a, P, P); n >>= 1
    return R

def sqrt_mod(p, n):
    n %= p
    if n == 0: return 0
    if pow(n, (p-1)//2, p) != 1: return None
    if p % 4 == 3: return pow(n, (p+1)//4, p)
    q, s = p-1, 0
    while q % 2 == 0: q //= 2; s += 1
    z = 2
    while pow(z, (p-1)//2, p) != p-1: z += 1
    m, c, t, R = s, pow(z, q, p), pow(n, q, p), pow(n, (q+1)//2, p)
    while t != 1:
        i, t2 = 0, t
        while t2 != 1: t2 = t2*t2 % p; i += 1
        b = pow(c, 1 << (m-i-1), p)
        m, c, t, R = i, b*b % p, t*b*b % p, R*b % p
    return R

def make_curve(rng, bits):
    while True:
        p = rand_prime(rng, bits)
        if p % 4 == 1 and p < 100: continue
        a, b = rng.randrange(p), rng.randrange(p)
        if (4*a**3 + 27*b*b) % p == 0: continue
        sq = bytearray(p)
        for x in range(1, p): sq[x*x % p] = 1
        cnt = 1
        for x in range(p):
            f = (x*x*x + a*x + b) % p
            cnt += 1 if f == 0 else (2 if sq[f] else 0)
        for h in (1, 2, 3, 4, 5, 6, 8):
            if cnt % h == 0 and is_prime(cnt // h) and cnt // h > 1000:
                r = cnt // h
                for _ in range(50):
                    x = rng.randrange(p)
                    y = sqrt_mod(p, x**3 + a*x + b)
                    if y is None: continue
                    P = ec_mul(p, a, h, (x, y))
                    if P is not None and ec_mul(p, a, r, P) is None:
                        return p, a, b, r, P
                break

def ec_rho(p, a, r, P, Q, s, T, d, rng):
    tab = []
    for _ in range(s):
        al, be = rng.randrange(r), rng.randrange(r)
        tab.append((al, be, ec_add(p, a, ec_mul(p, a, al, P), ec_mul(p, a, be, Q))))
    mask = (1 << d) - 1
    def start():
        al, be = rng.randrange(r), rng.randrange(r)
        return [al, be, ec_add(p, a, ec_mul(p, a, al, P), ec_mul(p, a, be, Q))]
    tr = [start() for _ in range(T)]
    seen = {}; ops = 0
    while True:
        for i in range(T):
            A_, B_, R = tr[i]
            if R is None: tr[i] = start(); continue
            al, be, S = tab[H(R[0]) % s]
            R = ec_add(p, a, R, S); tr[i] = [(A_+al) % r, (B_+be) % r, R]; ops += 1
            if R is not None and (H(R[0]) >> 20) & mask == 0:
                if R in seen and seen[R][1] != tr[i][1]:
                    a2, b2 = seen[R]
                    return ops, (tr[i][0]-a2) * pow(b2-tr[i][1], -1, r) % r
                seen[R] = (tr[i][0], tr[i][1]); tr[i] = start()

def main():
    full = "--full" in sys.argv
    sizes = [20, 24, 28, 32] + ([36, 40] if full else [])
    NS = 30
    combos = [(32, 16, 0), (8, 64, 0), (32, 64, 2)]
    rng = random.Random(20261214)
    rows = []; worst = 0.0; bad = 0; total = 0
    t0 = time.time()
    for bits in sizes:
        r = rand_prime(rng, bits)
        for (s, T, dsh) in combos:
            d = max(1, bits//2 - int(math.log2(T)) - 3 + dsh)
            ops_l = []
            for _ in range(NS):
                k = rng.randrange(1, r)
                ops, kk = solve_abstract(r, k, s, T, d, rng)
                total += 1
                if kk != k: bad += 1
                ops_l.append(ops)
            med = statistics.median(ops_l); lo, hi = median_ci(ops_l)
            pred = model_median(r, s, T, d)
            err = (pred - med) / med
            worst = max(worst, abs(err))
            rows.append(dict(bits=bits, s=s, T=T, d=d, c_med=round(med/math.sqrt(r), 3),
                             ci=[round(lo/math.sqrt(r), 3), round(hi/math.sqrt(r), 3)],
                             c_pred=round(pred/math.sqrt(r), 3), err=round(err, 3)))
    for row in rows: print(json.dumps(row), file=sys.stderr)
    # real-curve end-to-end check
    ec_ok = ec_n = 0
    for bits in (14, 16, 18):
        p, a, b, r, P = make_curve(rng, bits)
        for _ in range(2):
            k = rng.randrange(1, r); Q = ec_mul(p, a, k, P)
            ops, kk = ec_rho(p, a, r, P, Q, 16, 8, 2, rng)
            ec_n += 1; ec_ok += (ec_mul(p, a, kk, P) == Q)
    print("ECDLP_RESULT_JSON: " + json.dumps(dict(
        ok=(bad == 0 and ec_ok == ec_n), abstract_solves=total, abstract_bad=bad,
        ec_solves=ec_n, ec_verified=ec_ok, max_abs_err=round(worst, 3),
        within_15pct=sum(1 for x in rows if abs(x["err"]) <= 0.15), pred_in_ci=sum(1 for x in rows if x["ci"][0] <= x["c_pred"] <= x["ci"][1]), cells=len(rows),
        secs=round(time.time()-t0, 1))))
main()
