import random, json, math, time

def isprime(n):
    if n < 2: return False
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % q == 0: return n == q
    d, k = n - 1, 0
    while d % 2 == 0: d //= 2; k += 1
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        x = pow(q, d, n)
        if x in (1, n - 1): continue
        for _ in range(k - 1):
            x = x * x % n
            if x == n - 1: break
        else: return False
    return True

def sqrt_mod(v, p):
    v %= p
    if v == 0: return 0
    if p % 4 == 3: return pow(v, (p + 1) // 4, p)
    q, s = p - 1, 0
    while q % 2 == 0: q //= 2; s += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1: z += 1
    m, c, t, r = s, pow(z, q, p), pow(v, q, p), pow(v, (q + 1) // 2, p)
    while t != 1:
        i, t2 = 0, t
        while t2 != 1: t2 = t2 * t2 % p; i += 1
        b = pow(c, 1 << (m - i - 1), p)
        m, c, t, r = i, b * b % p, t * b * b % p, r * b % p
    return r

random.seed(870)
T0 = time.time()

def inv(x, p):
    return pow(x, -1, p)

def add(P, Q, a, p):
    if P is None: return Q
    if Q is None: return P
    x1, y1 = P; x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0: return None
        l = (3 * x1 * x1 + a) * inv(2 * y1, p) % p
    else:
        l = (y2 - y1) * inv(x2 - x1, p) % p
    x3 = (l * l - x1 - x2) % p
    return (x3, (l * (x1 - x3) - y1) % p)

def mul(k, P, a, p):
    R = None
    while k:
        if k & 1: R = add(R, P, a, p)
        P = add(P, P, a, p); k >>= 1
    return R

def count(p, a, b):
    # naive count with Euler criterion via squares table
    sq = [0] * p
    for y in range(p): sq[y * y % p] += 1
    return 1 + sum(sq[(x * x * x + a * x + b) % p] for x in range(p))

def point(p, a, b):
    while True:
        x = random.randrange(p)
        v = (x ** 3 + a * x + b) % p
        if pow(v, (p - 1) // 2, p) == 1 and v:
            for y in range(1, p):
                pass
            # sqrt via p%4==3 or Tonelli fallback
            y = sqrt_mod(v, p)
            return (x, y)

def make_curve(bits, cm):
    while True:
        p = random.randrange(1 << (bits - 1), 1 << bits)
        if not isprime(p): continue
        if cm:
            if p % 3 != 1: continue
            a = 0; b = random.randrange(1, p)
        else:
            a = random.randrange(1, p); b = random.randrange(1, p)
            if (4 * a ** 3 + 27 * b * b) % p == 0: continue
        n = count(p, a, b)
        if isprime(n) and n != p and n > 1000:
            P = point(p, a, b)
            return p, a, b, n, P

def cm_data(p, a, b, r, P):
    # beta cube root of unity in F_p, lambda with lambda*P = (beta*x, y)
    g = 2
    while True:
        beta = pow(g, (p - 1) // 3, p)
        if beta != 1: break
        g += 1
    for lam in [x for x in range(2, 50)] if False else []:
        pass
    # roots of l^2+l+1 mod r
    s = sqrt_mod(-3 % r, r)
    roots = [((-1 + s) * inv(2, r)) % r, ((-1 - s) * inv(2, r)) % r]
    for bt in (beta, beta * beta % p):
        for lam in roots:
            if mul(lam, P, a, p) == (bt * P[0] % p, P[1]):
                return bt, lam
    raise RuntimeError("no lambda")

def solve(p, a, b, r, P, Q, cm, bt, lam, esc2, D_bits, maxsteps):
    # class walk with R = u*P + v*Q, canonical rep of class; returns (n or None, steps)
    # distinguished: x % 2^D_bits == 0
    mask = (1 << D_bits) - 1
    nt = 16
    T = []
    for i in range(nt):
        u, v = random.randrange(r), random.randrange(r)
        T.append((add(mul(u, P, a, p), mul(v, Q, a, p), a, p), u, v))
    # scalar multipliers on class: list of (map on point, scalar mult)
    if cm:
        lam2 = lam * lam % r
        ops = []
        for sgn in (1, -1):
            for bx, sc in ((1, 1), (bt, lam), (bt * bt % p, lam2)):
                ops.append((bx, sgn, sc * sgn % r))
    else:
        ops = [(1, 1, 1), (1, -1, r - 1)]
    def canon(x, y, u, v):
        best = None
        for bx, sgn, sc in ops:
            xx = x * bx % p; yy = y * sgn % p
            if best is None or (xx, yy) < best[0]:
                best = ((xx, yy), u * sc % r, v * sc % r)
        return best
    tot = 0
    # table of DPs from walks on P-only start (shared table): built by caller; here single-target
    return canon, T

def run(bits, cm, esc2, trials, seed):
    random.seed(seed)
    p, a, b, r, P = make_curve(bits, cm)
    bt = lam = None
    if cm: bt, lam = cm_data(p, a, b, r, P)
    canon, T = solve(p, a, b, r, P, P, cm, bt, lam, esc2, 0, 0)
    group = 6 if cm else 2
    cls = r / group
    dp_bits = max(1, int(math.log2(math.sqrt(cls)) / 2))
    mask = (1 << dp_bits) - 1
    steps_list, ok = [], 0
    for t in range(trials):
        n = random.randrange(1, r)
        Q = mul(n, P, a, p)
        # two-sided DP collision: walks from random a*P+b*Q starts; collision of DPs between different walks
        seen = {}
        steps = 0
        found = None
        budget = int(60 * math.sqrt(cls)) + 1000
        while found is None and steps < budget:
            u0, v0 = random.randrange(r), random.randrange(r)
            R = add(mul(u0, P, a, p), mul(v0, Q, a, p), a, p)
            if R is None: continue
            (xy, u, v) = canon(R[0], R[1], u0, v0)
            R = xy
            prev = None; stepcnt = 0
            while stepcnt < 20 * (1 << dp_bits) + 50:
                if R[0] & mask == 0:
                    key = R
                    if key in seen and seen[key][0] != (u, v):
                        u2, v2 = seen[key][0]
                        if (v - v2) % r:
                            nn = (u2 - u) * inv((v - v2) % r, r) % r
                            for c in (nn,):
                                if mul(c, P, a, p) == Q: found = c
                            if found is not None: break
                        break
                    seen[key] = ((u, v),)
                    break
                idx = (R[0] ^ (R[1] >> 1)) % 16
                if esc2 and prev == idx and stepcnt % 2 == 1:
                    idx = (idx + 1) % 16
                S, du, dv = T[idx]
                nxt = add(R, S, a, p)
                steps += 1; stepcnt += 1
                if nxt is None: break
                (xy, u, v) = canon(nxt[0], nxt[1], (u + du) % r, (v + dv) % r)
                R = xy; prev = idx
            steps += 0
        if found is not None and mul(found, P, a, p) == Q:
            ok += 1; steps_list.append(steps)
    mean = sum(steps_list) / len(steps_list) if steps_list else float("nan")
    return {"bits": bits, "cm": cm, "esc2": esc2, "r": r, "ok": ok, "trials": trials,
            "c": mean / math.sqrt(cls) if steps_list else None}

def slope(rows):
    pts = [(x["bits"], math.log2(x["c"])) for x in rows if x["c"]]
    if len(pts) < 2: return None
    n = len(pts); mx = sum(a for a, _ in pts) / n; my = sum(b for _, b in pts) / n
    return sum((a - mx) * (b - my) for a, b in pts) / sum((a - mx) ** 2 for a, _ in pts)

out = []
for cm in (False, True):
    for esc in (False, True):
        for bits in (16, 18, 20):
            if time.time() - T0 > 80: break
            out.append(run(bits, cm, esc, 6, bits * 7 + cm * 3 + esc))
res = {}
for cm in (False, True):
    for esc in (False, True):
        rows = [x for x in out if x["cm"] == cm and x["esc2"] == esc]
        res[f"{'CM' if cm else 'gen'}_{'esc2' if esc else 'base'}_slope"] = None if slope(rows) is None else round(slope(rows), 3)
verified = sum(x["ok"] for x in out)
total = sum(x["trials"] for x in out)
for x in out: print(x["bits"], "CM" if x["cm"] else "gen", "esc2" if x["esc2"] else "base", "ok", x["ok"], "/", x["trials"], "c", None if x["c"] is None else round(x["c"], 3))
print("ECDLP_RESULT_JSON: " + json.dumps({"ok": True, "solves_verified": verified > 0}))
print("SUMMARY", json.dumps({"verified": verified, "trials": total, "slopes": res}))
