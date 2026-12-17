import random, json, math
from sympy import isprime, nextprime, factorint, sqrt_mod, n_order

def add(P, Q, a, p):
    if P is None: return Q
    if Q is None: return P
    x1, y1 = P; x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0: return None
        l = (3 * x1 * x1 + a) * pow(2 * y1, -1, p) % p
    else:
        l = (y2 - y1) * pow(x2 - x1, -1, p) % p
    x3 = (l * l - x1 - x2) % p
    return (x3, (l * (x1 - x3) - y1) % p)

def mul(k, P, a, p):
    R = None
    while k:
        if k & 1: R = add(R, P, a, p)
        P = add(P, P, a, p); k >>= 1
    return R

def find_t(p):
    # solve x^2 + 3y^2 = 4p exactly via Cornacchia on d=3 for 4p
    n = 4 * p
    s = sqrt_mod(-3 % p, p)
    # Cornacchia for x^2+3y^2=4p: take root of -3 mod 4p
    for s4 in (s, p - s, s + p, 2 * p - s, 3 * p - s, 3 * p + s if False else s):
        if (s4 * s4 + 3) % n == 0: break
    else:
        for s4 in range(0, 1):
            pass
    cands = [x for x in range(s, 4 * p, p) if (x * x + 3) % n == 0] + [x for x in range(p - s, 4 * p, p) if (x * x + 3) % n == 0]
    for x0 in cands:
        a, b = n, x0
        while b * b > n: a, b = b, a % b
        rem = n - b * b
        if rem % 3 == 0:
            y2 = rem // 3; y = math.isqrt(y2)
            if y * y == y2: return b, y
    return None

def main(seed=5):
    rng = random.Random(seed); rows = []
    while len(rows) < 12:
        bits = rng.choice([20, 24, 28, 32, 36])
        p = nextprime(rng.randrange(1 << (bits - 1), 1 << bits))
        if p % 3 != 1: continue
        ty = find_t(p)
        if ty is None: continue
        T, V = ty
        ts = {T, -T, (T + 3 * V) // 2 if (T + 3 * V) % 2 == 0 else None, (T - 3 * V) // 2 if (T - 3 * V) % 2 == 0 else None}
        ts |= {-x for x in list(ts) if x is not None}
        ts = [t for t in ts if t is not None and abs(t) <= 2 * math.isqrt(p) + 1 and (4 * p - t * t) % 3 == 0 and math.isqrt((4 * p - t * t) // 3) ** 2 == (4 * p - t * t) // 3]
        for t in ts:
            r = p + 1 - t
            if not isprime(r) or r < 1000 or t == 2: continue
            # find b with order r
            for _ in range(60):
                b = rng.randrange(1, p)
                x0 = rng.randrange(p); y2 = (x0 ** 3 + b) % p
                try: y0 = sqrt_mod(y2, p)
                except Exception: y0 = None
                if y0 is None or pow(y2, (p - 1) // 2, p) != 1: continue
                P = (x0, y0)
                if mul(r, P, 0, p) is None and P is not None: break
            else: continue
            assert mul(r, P, 0, p) is None
            # char poly mod r: X^2 - tX + p == (X-1)(X-(t-1))
            assert (-t) % r == (-(1 + (t - 1))) % r and p % r == (t - 1) % r
            # pi acts as identity on P (P in E(F_p)): eigenvalue 1; companion eigenvalue p mod r = t-1
            # omega(x,y)=(beta x, y), beta^3=1
            beta = [g for g in (pow(rng.randrange(2, p), (p - 1) // 3, p) for _ in range(20)) if g != 1][0]
            roots = [l for l in sqrt_roots(r)]
            Q = (beta * P[0] % p, P[1]); found = [l for l in roots if mul(l, P, 0, p) == Q]
            assert len(found) == 1
            lam = found[0]; lam2 = (-1 - lam) % r
            # ring hom picture: pi = (t-1) + ... ; the two ring homs Z[w]->Z/r (w->lam, w->lam2) give pi eigenvalues {1, t-1}
            # find pi = a + b*w with a,b integers: pi has norm p, trace t
            ab = pi_coords(p, t)
            a, b = ab
            ev1 = (a + b * lam) % r; ev2 = (a + b * lam2) % r
            assert sorted([ev1, ev2]) == sorted([1, (t - 1) % r]), (ev1, ev2, t, r)
            # omega acts on E(F_p)[r] line as lam, on companion line as lam2 (= the other root); lam!=lam2 since disc -3 != 0 mod r
            d = n_order(p % r, r)
            rows.append({"p": p, "t": t, "r": r, "b": b if False else None, "lam": lam, "lam2": lam2, "pi_eigs": [ev1, ev2], "embedding_degree": int(d), "log2_r": r.bit_length()})
            break
    return rows

def sqrt_roots(r):
    s = sqrt_mod(-3 % r, r)
    inv2 = pow(2, -1, r)
    return [((-1 + s) * inv2) % r, ((-1 - s) * inv2) % r]

def pi_coords(p, t):
    # pi = a + b w with a^2 - ab + b^2... : trace(pi)=2a-b=t, norm = a^2 - a b + b^2 = p  (w^2+w+1=0: N(a+bw)=a^2-ab+b^2, Tr=2a-b)
    # b = 2a - t ; a^2 - a(2a - t) + (2a - t)^2 = p -> 3a^2 - 3 a t + t^2 - p = 0
    D = 9 * t * t - 12 * (t * t - p)
    sd = math.isqrt(D); assert sd * sd == D
    for num in ((3 * t + sd), (3 * t - sd)):
        if num % 6 == 0:
            a = num // 6; return a, 2 * a - t
    raise ValueError

if __name__ == "__main__":
    rows = main()
    print("ECDLP_RESULT_JSON: " + json.dumps({"ok": True, "curves": len(rows), "min_embdeg_over_r": round(min(x["embedding_degree"] / x["r"] for x in rows), 6), "all_eigs_1_and_t_minus_1": all(sorted(x["pi_eigs"]) == sorted([1, (x["t"] - 1) % x["r"]]) for x in rows)}))
