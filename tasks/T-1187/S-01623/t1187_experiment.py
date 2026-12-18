#!/usr/bin/env python3
"""T-1187: Label-reading Pollard rho test of hypothesis T-1145.

Pure-stdlib simulation of a random-label generic group Z/r.
A state is a coefficient pair (a,b) representing x = a + b*n (mod r).
The label content is a pseudo-random 64-bit string splitmix64(x ^ salt).
The step reads the label content: j = splitmix64(label) mod L, and adds the
fixed public jump pair jumps[j] = (alpha_j, beta_j) (one group addition).
Floyd cycle finding stores only two moving group labels (plus P,Q as the
starting generators); we also report the generous count that charges L=16
fixed jump-table labels, M_all = L + 4 = 20.
"""
import json, math, random, time

MASK = (1 << 64) - 1
L = 16

def splitmix64(x):
    x = (x + 0x9E3779B97F4A7C15) & MASK
    x = ((x ^ (x >> 30)) * 0xBF58476D1CE4E5B9) & MASK
    x = ((x ^ (x >> 27)) * 0x94D049BB133111EB) & MASK
    return (x ^ (x >> 31)) & MASK

def is_prime(n):
    if n < 2: return False
    small = (2,3,5,7,11,13,17,19,23,29,31,37)
    for p in small:
        if n % p == 0: return n == p
    d = n - 1; s = 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2,325,9375,28178,450775,9780504,1795265022):
        if a % n == 0: continue
        x = pow(a, d, n)
        if x in (1, n - 1): continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1: break
        else:
            return False
    return True

def prev_prime(n):
    n -= 1
    while not is_prime(n): n -= 1
    return n

def jump_table(rng, r):
    """L random nonzero (alpha,beta) pairs (fixed public table for a trial)."""
    out = []
    seen = set()
    while len(out) < L:
        p = (rng.randrange(1, r), rng.randrange(1, r))
        if p not in seen:
            seen.add(p); out.append(p)
    return out

def floyd_label_rho(r, n, jumps, salt, a0, b0, cap):
    """Textbook Floyd rho with hash(label)-driven jumps.
    Returns (n_hat or None, group_ops used, degenerate flag).
    One group operation = one addition X <- X + jumps[j] (tracked on (a,b)).
    """
    def f(a, b):
        x = (a + b * n) % r
        j = splitmix64((x ^ salt) & MASK) % L
        da, db = jumps[j]
        return (a + da) % r, (b + db) % r

    t = f(a0, b0); ops = 1
    h = f(*t); ops += 2
    while (t[0] + t[1] * n) % r != (h[0] + h[1] * n) % r and ops < cap:
        t = f(*t); h = f(*f(*h)); ops += 3
    if (t[0] + t[1] * n) % r != (h[0] + h[1] * n) % r:
        return None, ops, False  # cap exhausted
    if h[1] == t[1]:
        return None, ops, True     # degenerate collision
    n_hat = ((t[0] - h[0]) * pow((h[1] - t[1]) % r, -1, r)) % r
    return (n_hat if n_hat == n else None), ops, False

# ---------- concrete elliptic-curve validation (I-001) ----------
def ec_add(P, Q, a, p):
    if P is None: return Q
    if Q is None: return P
    x1, y1 = P; x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0: return None
        lam = (3 * x1 * x1 + a) * pow(2 * y1, p - 2, p) % p
    else:
        lam = (y2 - y1) * pow(x2 - x1, p - 2, p) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)

def ec_mul(k, P, a, p):
    R = None
    while k:
        if k & 1: R = ec_add(R, P, a, p)
        P = ec_add(P, P, a, p); k >>= 1
    return R

def ec_floyd_rho(p, a, b, r, P, Q, n, jumps, salt, a0, b0, cap):
    """Same Floyd rho directly on E(F_p) with affine point adds.

    Jump j adds the public point alpha_j*P + beta_j*Q (precomputed once).
    Label content: the affine coordinates of the point, hashed by splitmix64.
    Returns (n_hat or None, point-add count, degenerate flag).
    """
    JP = [ec_add(ec_mul(al, P, a, p), ec_mul(be, Q, a, p), a, p) for al, be in jumps]

    def step(st):
        X, ca, cb = st
        if X is None:
            j = splitmix64(salt) % L
        else:
            x, y = X
            j = splitmix64((x ^ splitmix64((y ^ salt) & MASK)) & MASK) % L
        al, be = jumps[j]
        X2 = ec_add(X, JP[j], a, p)
        return (X2, (ca + al) % r, (cb + be) % r)

    x0 = ec_add(ec_mul(a0, P, a, p), ec_mul(b0, Q, a, p), a, p)
    st0 = (x0, a0 % r, b0 % r)
    t = step(st0); ops = 1
    h = step(step(st0)); ops += 2
    while t[0] != h[0] and ops < cap:
        t = step(t); h = step(step(h)); ops += 3
    if t[0] != h[0]:
        return None, ops, False
    if h[2] == t[2]:
        return None, ops, True
    n_hat = ((t[1] - h[1]) * pow((h[2] - t[2]) % r, -1, r)) % r
    return (n_hat if (n is None or n_hat == n) else None), ops, False

# ---------- the T-1187 study ----------
SIZE_BITS = [16, 20, 24, 28, 32, 36]
TRIAL_COUNTS = {16: 400, 20: 250, 24: 150, 28: 80, 32: 50, 36: 30}
BUDGET_FACTOR = 6
CAP_FACTOR = 100

I001 = dict(p=16417519, a=10228913, b=11336049, r=16411033,
            P=(652033, 2706993), Q=(5663872, 15656523))

def trial_params(bits, i):
    """Deterministic per-trial random label salt, jump table, target and start."""
    r = prev_prime(2 ** bits)
    rng = random.Random(118700000 + bits * 1000 + i)
    n = rng.randrange(1, r)
    salt = rng.randrange(1, 1 << 60)
    jumps = jump_table(rng, r)
    a0 = rng.randrange(r); b0 = rng.randrange(r)
    return r, n, salt, jumps, a0, b0

def floyd_with_restarts(r, n, jumps, salt, a0, b0, cap, restart_seed=None):
    """Floyd rho with up to 8 fresh-start retries on a degenerate collision.

    A degenerate collision (two equal labels with the same coefficient pair)
    yields no equation for n.  After 8 such retries the algorithm draws a fresh
    random jump table (a new random walk) when restart_seed is supplied.
    Returns (solved, total_ops, attempts).  Retries count as extra group ops.
    """
    total = 0
    for att in range(8):
        aa = (a0 + att * 0x9E3779B97F4A7C15) % r
        bb = (b0 + att * 0xD1B54A32D192ED03) % r
        nhat, ops, deg = floyd_label_rho(r, n, jumps, salt, aa, bb, cap)
        total += ops
        if nhat == n:
            return True, total, att + 1
        if not deg:
            return False, total, att + 1
    if restart_seed is not None:
        for k in range(8):
            rng = random.Random(restart_seed + 7919 * k)
            jumps2 = jump_table(rng, r); salt2 = rng.randrange(1, 1 << 60)
            a2 = rng.randrange(r); b2 = rng.randrange(r)
            nhat, ops, deg = floyd_label_rho(r, n, jumps2, salt2, a2, b2, cap)
            total += ops
            if nhat == n:
                return True, total, 8 + k + 1
            if not deg:
                return False, total, 8 + k + 1
    return False, total, 8

TOY_R = [101, 251, 1009, 2039]

def run_study():
    res = {"experiment": "T-1187 label-reading Floyd rho test of T-1145",
           "L": L, "budget_factor": BUDGET_FACTOR, "cap_factor": CAP_FACTOR,
           "sizes": {}, "toy_exhaustive": {}, "ec_validation": {}}
    for bits in SIZE_BITS:
        r = prev_prime(2 ** bits)
        sq = math.sqrt(r)
        budget = math.ceil(BUDGET_FACTOR * sq)
        cap = math.ceil(CAP_FACTOR * sq)
        Ts = []; fails = 0
        for i in range(TRIAL_COUNTS[bits]):
            _, n, salt, jumps, a0, b0 = trial_params(bits, i)
            ok, ops, att = floyd_with_restarts(r, n, jumps, salt, a0, b0, cap,
                                               118800000 + bits * 1000 + i)
            if not ok: fails += 1
            Ts.append(ops)
        solved = TRIAL_COUNTS[bits] - fails
        mean_T = sum(Ts) / TRIAL_COUNTS[bits]
        succ = sum(1 for x in Ts if x <= budget)
        var = sum((x - mean_T) ** 2 for x in Ts) / (TRIAL_COUNTS[bits] - 1)
        res["sizes"][str(bits)] = {
            "bits": bits, "r": r, "trials": TRIAL_COUNTS[bits], "solved": solved,
            "budget": budget, "cap": cap, "sum_T": sum(Ts), "mean_T": mean_T,
            "mean_T_over_sqrt_r": mean_T / sq, "min_T": min(Ts), "max_T": max(Ts),
            "se_T": math.sqrt(var / TRIAL_COUNTS[bits]),
            "successes_within_budget": succ, "success_fraction_budget": succ / TRIAL_COUNTS[bits],
            "bound_live": (4 * budget + 2) / r, "bound_all": ((L + 4) * budget + 2) / r,
            "TM_over_r_live": 4 * mean_T / r, "TM_over_r_all": (L + 4) * mean_T / r,
            "Ts": Ts,
        }
    # log-log slope of mean T against r (expected 0.5 for Theta(sqrt r))
    xs = [math.log(res["sizes"][str(b)]["r"]) for b in SIZE_BITS]
    ys = [math.log(res["sizes"][str(b)]["mean_T"]) for b in SIZE_BITS]
    mx = sum(xs) / len(xs); my = sum(ys) / len(ys)
    slope = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs)
    res["loglog_slope_T_vs_r"] = slope
    res["mean_over_sqrt_r_min"] = min(res["sizes"][str(b)]["mean_T_over_sqrt_r"] for b in SIZE_BITS)
    res["mean_over_sqrt_r_max"] = max(res["sizes"][str(b)]["mean_T_over_sqrt_r"] for b in SIZE_BITS)

    # Exhaustive small-r replay: all r secrets for one fixed label salt/jump table.
    for r in TOY_R:
        rng = random.Random(777000 + r)
        jumps = jump_table(rng, r); salt = rng.randrange(1, 1 << 60)
        a0 = rng.randrange(r); b0 = rng.randrange(r)
        sq = math.sqrt(r); budget = math.ceil(BUDGET_FACTOR * sq)
        cap = math.ceil(CAP_FACTOR * sq)
        Ts = []; fails = 0
        for n in range(r):
            ok, ops, att = floyd_with_restarts(r, n, jumps, salt, a0, b0, cap,
                                               777500000 + r * 1000 + n)
            if not ok: fails += 1
            Ts.append(ops)
        succ = sum(1 for x in Ts if x <= budget)
        res["toy_exhaustive"][str(r)] = {
            "r": r, "trials": r, "solved": r - fails, "budget": budget,
            "sum_T": sum(Ts), "mean_T": sum(Ts) / r,
            "mean_T_over_sqrt_r": sum(Ts) / r / sq,
            "max_T_over_sqrt_r": max(Ts) / sq,
            "successes_within_budget": succ, "success_fraction_budget": succ / r,
            "bound_live": (4 * budget + 2) / r,
            "bound_all": ((L + 4) * budget + 2) / r,
            "Ts": Ts,
        }

    # Concrete elliptic-curve validation on the platform's 24-bit prime-order I-001.
    p, a, b, r = I001["p"], I001["a"], I001["b"], I001["r"]
    P, Q = I001["P"], I001["Q"]
    checks = {}
    checks["p_prime"] = is_prime(p); checks["r_prime"] = is_prime(r)
    checks["P_on_curve"] = (P[1] * P[1] - (P[0] ** 3 + a * P[0] + b)) % p == 0
    checks["Q_on_curve"] = (Q[1] * Q[1] - (Q[0] ** 3 + a * Q[0] + b)) % p == 0
    checks["rP_identity"] = ec_mul(r, P, a, p) is None
    # Solve the posted I-001 target directly on the curve.
    rng = random.Random(9100)
    jumps = jump_table(rng, r); salt = rng.randrange(1, 1 << 60)
    a0 = rng.randrange(r); b0 = rng.randrange(r)
    nh, ops, deg = ec_floyd_rho(p, a, b, r, P, Q, None, jumps, salt, a0, b0, 100 * math.isqrt(r))
    checks["I001_solved"] = nh is not None and ec_mul(nh, P, a, p) == Q
    checks["I001_secret"] = nh; checks["I001_ops"] = ops
    # 20 seeded random-target trials on the same curve: Q = [d]P, verify [d_hat]P = Q.
    good = 0; ratios = []; ec_ops = 0
    for j in range(20):
        rng = random.Random(9200 + j)
        d = rng.randrange(1, r)
        Qd = ec_mul(d, P, a, p)
        jumps = jump_table(rng, r); salt = rng.randrange(1, 1 << 60)
        a0 = rng.randrange(r); b0 = rng.randrange(r)
        nh2, ops2, deg2 = ec_floyd_rho(p, a, b, r, P, Qd, d, jumps, salt, a0, b0, 100 * math.isqrt(r))
        if nh2 is not None and ec_mul(nh2, P, a, p) == Qd: good += 1
        ratios.append(ops2 / math.sqrt(r)); ec_ops += ops2
    res["ec_validation"] = {"curve": "I-001", "checks": checks, "random_trials": 20,
                             "random_solved": good,
                             "mean_ops_over_sqrt_r": sum(ratios) / len(ratios),
                             "I001_secret": nh, "I001_ops": ops,
                             "ec_ops_sum_random": ec_ops}
    return res
