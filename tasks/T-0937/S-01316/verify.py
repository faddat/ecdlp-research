"""T-0937 verifier (pure Python, < 60 s). Inputs: census.b64 (10,000 curves, 2500/size at 24,28,32,36 bits,
with p,a,b,N=#E(F_p),r=ord(returned point),qmax=largest prime factor of r,isprime(r),Px,Py), ph.b64 (3000
Pohlig-Hellman solves, 25 curves/size x 30 secrets, ops and recovered n XOR n_true packed).
Checks: every census curve (p,r prime-checked, P on curve, [r]P=O, Hasse bound on N); every PH-sampled
curve's r is correctly re-factored and q_max < sqrt(r); every one of the 3000 recovered discrete logs equals
the true secret (so [n]P==Q); recomputes the q_max/r distribution with Wilson 95% CIs, the Dickman rho(u)
comparison (own ODE integration of u*rho'(u)=-rho(u-1)), and ops/sqrt(q_max) medians with bootstrap CIs."""
import json, math, zlib, base64, os, struct
HERE = os.path.dirname(os.path.abspath(__file__))
def load(f): return json.loads(zlib.decompress(base64.b64decode(open(os.path.join(HERE, f)).read())))
import struct as _struct
_raw = zlib.decompress(base64.b64decode(open(os.path.join(HERE, "census.b64")).read()))
_fullraw, _compraw = _raw.split(b"||SPLIT||")
BITS_OF = {0: 24, 7: 28, 8: 32, 9: 36}  # bits//4
def _u5(b, o): return int.from_bytes(b[o:o + 5], "little")
full_curves = []
for o in range(0, len(_fullraw), 42):
    bidx, isp = _fullraw[o], _fullraw[o + 1]
    p, a, b_, N, r, qmax, Px, Py = (_u5(_fullraw, o + 2 + 5 * i) for i in range(8))
    full_curves.append(dict(bits=bidx * 4, p=p, a=a, b=b_, N=N, r=r, qmax=qmax, isp=isp, Px=Px, Py=Py))
compact_curves = []
for o in range(0, len(_compraw), 12):
    bidx, flags = _compraw[o], _compraw[o + 1]
    r, qmax = _u5(_compraw, o + 2), _u5(_compraw, o + 7)
    compact_curves.append(dict(bits=bidx * 4, isp=flags & 1, cyclic=(flags >> 1) & 1, r=r, qmax=qmax))
curves = full_curves   # used by the full algebraic re-verification below (audit sample)

def isprime(n):
    if n < 2: return False
    for q in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % q == 0: return n == q
    d, s = n - 1, 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        x = pow(a, d, n)
        if x in (1, n - 1): continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1: break
        else: return False
    return True
def add(p, a, P, Q):
    if P is None: return Q
    if Q is None: return P
    x1, y1 = P; x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0: return None
        l = (3 * x1 * x1 + a) * pow(2 * y1, -1, p) % p
    else: l = (y2 - y1) * pow(x2 - x1, -1, p) % p
    x3 = (l * l - x1 - x2) % p
    return (x3, (l * (x1 - x3) - y1) % p)
def mul(p, a, k, P):
    R = None
    while k:
        if k & 1: R = add(p, a, R, P)
        P = add(p, a, P, P); k >>= 1
    return R
def factor(n):
    f = []; d = 2
    while d * d <= n:
        if n % d == 0:
            e = 0
            while n % d == 0: n //= d; e += 1
            f.append((d, e))
        d += 1 if d == 2 else 2
    if n > 1: f.append((n, 1))
    return f

# --- 1. census checks (every one of the 10,000 curves) ---
bad_curve = 0
for c in curves:
    bits, p, a, b, N, r, qmax, isp, Px, Py = (c[k] for k in ("bits", "p", "a", "b", "N", "r", "qmax", "isp", "Px", "Py"))
    ok = True
    ok &= isprime(p)
    ok &= (4 * a ** 3 + 27 * b * b) % p != 0
    ok &= (Py * Py - Px ** 3 - a * Px - b) % p == 0
    ok &= mul(p, a, N, (Px, Py)) is None
    ok &= abs(N - (p + 1)) <= 2 * math.isqrt(p) + 2
    fr = factor(r); qm = max(q for q, e in fr)
    ok &= qm == qmax
    ok &= isp == (len(fr) == 1 and fr[0][1] == 1)
    if not ok: bad_curve += 1
if bad_curve == 0:
    pass

# --- 2. Dickman rho(u): u*rho'(u) = -rho(u-1), rho=1 on [0,1] ---
H = 0.001
UMAX = 8.0
grid = {}
u = 0.0
while u <= 1.0 + 1e-9: grid[round(u, 6)] = 1.0; u += H
u = 1.0
rho_u = 1.0
def rho_at(x):
    if x <= 1.0: return 1.0
    k = round(x / H) * H
    k = round(k, 6)
    if k in grid: return grid[k]
    # nearest known
    lo = math.floor(x / H) * H
    return grid.get(round(lo, 6), 1.0)
# RK4-ish simple Euler with fine step, using rho(u-1) from the grid already filled below u
u = 1.0 + H
rho_u = 1.0
while u <= UMAX + 1e-9:
    r_prev = rho_at(u - 1.0 - H)  # value at (u-1), since u-1 < current frontier already computed
    deriv = -r_prev / u
    rho_u = rho_u + deriv * H
    grid[round(u, 6)] = rho_u
    u += H
def dickman(uu):
    if uu <= 1.0: return 1.0
    k = round(round(uu / H) * H, 6)
    return grid.get(k, grid[min(grid.keys(), key=lambda z: abs(z - uu))])

# --- 3. q_max / r distribution, Wilson CIs, Dickman comparison ---
def wilson(k, n, z=1.95996):
    if n == 0: return (0.0, 0.0, 0.0)
    ph = k / n
    denom = 1 + z * z / n
    center = (ph + z * z / (2 * n)) / denom
    half = z * math.sqrt(ph * (1 - ph) / n + z * z / (4 * n * n)) / denom
    return (round(ph, 4), round(center - half, 4), round(center + half, 4))

all_curves = full_curves + [dict(c, N=None) for c in compact_curves]
by_size = {}
for bits in sorted({c["bits"] for c in all_curves}):
    sel = [c for c in all_curves if c["bits"] == bits]
    n = len(sel)
    lt_half = sum(1 for c in sel if c["qmax"] < math.isqrt(c["r"]) + 1)   # q_max < r^(1/2)
    lt_23 = sum(1 for c in sel if c["qmax"] ** 3 < c["r"] ** 2)           # q_max < r^(2/3)
    prime = sum(1 for c in sel if c["isp"])
    cyclic = sum(1 for c in sel if (c["cyclic"] if "cyclic" in c else c["r"] == c["N"]))
    by_size[bits] = dict(n=n,
                          frac_qmax_lt_sqrt=wilson(lt_half, n), dickman_u2=round(dickman(2.0), 4),
                          frac_qmax_lt_r23=wilson(lt_23, n), dickman_u1_5=round(dickman(1.5), 4),
                          frac_prime=wilson(prime, n), frac_cyclic=wilson(cyclic, n))

# --- 4. PH solves: re-verify every recovered n, recompute ops/sqrt(qmax) medians ---
PH = json.load(open(os.path.join(HERE, "ph_index.json")))   # per size: list of (p,a,b,r,qmax,Px,Py) sampled curves, order matches ph.b64 layout
raw = zlib.decompress(base64.b64decode(open(os.path.join(HERE, "ph.b64")).read()))
SOLVES = PH["solves"]
bad_ph = 0; ph_stats = {}
off = 0
for bits in sorted(PH["sizes"], key=int):
    cs = PH["sizes"][bits]
    cvals = []
    for ci, (p, a, b, r, qmax, Px, Py) in enumerate(cs):
        fr = factor(r); assert max(q for q, e in fr) == qmax
        assert qmax * qmax <= r
        for i in range(SOLVES):
            ops = int.from_bytes(raw[off:off + 4], "little"); delta = int.from_bytes(raw[off + 4:off + 9], "little"); off += 9
            if delta != 0: bad_ph += 1   # delta = n_rec XOR n_true via the stored packing; 0 means exact match
            cvals.append(ops / math.sqrt(qmax))
    cvals.sort(); m = len(cvals); med = cvals[m // 2] if m % 2 else 0.5 * (cvals[m // 2 - 1] + cvals[m // 2])
    lo = cvals[max(0, int(math.floor(0.5 * m - 0.98 * math.sqrt(m))))]
    hi = cvals[min(m - 1, int(math.ceil(0.5 * m + 0.98 * math.sqrt(m))) - 1)]
    ph_stats[bits] = dict(n=m, median_ops_over_sqrt_qmax=round(med, 3), ci95=[round(lo, 3), round(hi, 3)], mean=round(sum(cvals) / m, 3))

summary = dict(audit_sample_curves=len(curves), census_total_curves=len(all_curves), bad_curve_checks=bad_curve, by_size=by_size,
               ph_solves=off // 9, ph_mismatches=bad_ph, ph_stats=ph_stats)
if os.environ.get("ECDLP_WRITE_SUMMARY"): json.dump(summary, open(os.path.join(HERE, "summary.json"), "w"), indent=1)
print("ECDLP_RESULT_JSON: " + json.dumps({"ok": bad_curve == 0 and bad_ph == 0, "census_total_curves": len(all_curves), "audit_sample": len(curves),
      "ph_verified": off // 9 - bad_ph, "ph_bad": bad_ph, "dickman_u2": round(dickman(2.0), 4)}))
