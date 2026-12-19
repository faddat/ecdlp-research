"""Family generator for j=0 curves y^2 = x^3 + b over pseudo-Mersenne primes p = 2^k - c, p = 1 mod 3, prime order r (cofactor 1).

Fresh, self-written code. Uses gmpy2 for arithmetic.
Trace construction via Cornacchia: 4p = t^2 + 3v^2; the 6 twists of y^2=x^3+b over p=1 mod 3
have traces t, (t+3v)/2, (t-3v)/2 and their negatives (when integrally valid).
"""
import gmpy2, random, json, sys
from gmpy2 import mpz, invert, is_prime, powmod, legendre


def find_pseudo_mersenne(k, maxc=4096):
    """Find small odd c with p = 2^k - c prime and p = 1 mod 3."""
    for c in range(1, maxc, 2):
        p = (1 << k) - c
        if p % 3 != 1:
            continue
        if is_prime(p):
            return p, c
    return None, None


def cornacchia_4p(p):
    """Return list of (t, v) with 4p = t^2 + 3v^2, t > 0 (standard Cornacchia, d=3, m=4p)."""
    m = 4 * p
    # sqrt(-3) mod p via primitive 6th root rho: (2 rho - 1)^2 = -3
    for g in range(2, 200):
        if powmod(mpz(g), (p - 1) // 3, p) != 1:
            rho = powmod(mpz(g), (p - 1) // 6, p)
            x = (2 * rho - 1) % p
            break
    else:
        raise RuntimeError("no cubic non-residue found")
    out = []
    for base in (x % p, (p - x) % p):
        s = base
        if s % 2 == 0:
            s = s + p  # lift to odd representative mod 4p (p odd -> toggles parity)
        s = s % m
        if s == 0 or gmpy2.gcd(s, m) != 1:
            continue
        if powmod(mpz(s), 2, m) != (m - 3) % m:
            continue
        a, b = mpz(m), mpz(s)
        while b * b > m:
            a, b = b, a % b
        cand = b
        rem = m - cand * cand
        if rem >= 0 and rem % 3 == 0:
            v2 = rem // 3
            v = gmpy2.isqrt(v2)
            if v * v == v2:
                out.append((int(cand), int(v)))
    return out


def traces_for_p(p):
    """All valid traces t (|t| <= 2 sqrt p) for j=0 curves over F_p."""
    reps = cornacchia_4p(p)
    out = set()
    for t, v in reps:
        for tt in (t, (t + 3 * v) // 2, (t - 3 * v) // 2):
            if (t + 3 * v) % 2 == 0:
                pass
        cands = [t]
        if (t + 3 * v) % 2 == 0:
            cands.append((t + 3 * v) // 2)
        if (t - 3 * v) % 2 == 0:
            cands.append((t - 3 * v) // 2)
        for tt in cands:
            if tt % 2 == t % 2:
                for s in (tt, -tt):
                    if abs(s) <= 2 * gmpy2.isqrt(p):
                        out.add(int(s))
    return sorted(out)


# ---- affine EC arithmetic on y^2 = x^3 + b ----
INF = None


def pt_add(P, Q, p, b):
    if P is None: return Q
    if Q is None: return P
    x1, y1 = P; x2, y2 = Q
    if x1 == x2 and (y1 + y2) % p == 0:
        return None
    if P == Q:
        l = (3 * x1 * x1) * invert(mpz(2 * y1), p) % p
    else:
        l = (y2 - y1) * invert(mpz(x2 - x1), p) % p
    x3 = (l * l - x1 - x2) % p
    y3 = (l * (x1 - x3) - y1) % p
    return (x3, y3)


def pt_mul(n, P, p, b):
    R = None
    while n > 0:
        if n & 1:
            R = pt_add(R, P, p, b)
        P = pt_add(P, P, p, b)
        n >>= 1
    return R


def has_point(x, b, p):
    return powmod(mpz(x) ** 3 + b, (p - 1) // 2, p) == 1


def rand_point(b, p, rng):
    while True:
        x = rng.randrange(0, p)
        rhs = (x ** 3 + b) % p
        if legendre(mpz(rhs), p) == 1:
            y = powmod(mpz(rhs), (p + 1) // 4, p) if p % 4 == 3 else None
            if y is None:
                y = powmod(mpz(rhs), (p + 1) // 4, p)  # fallback; p%4==1 needs sqrt; use Tonelli via sympy-free approach
                if y * y % p != rhs % p:
                    # generic sqrt by brute for small p only
                    y = None
            if y is not None and y * y % p == rhs % p:
                return (x, y)
            # p % 4 == 1 case: use sympy sqrt_mod
            from sympy.ntheory.residue_ntheory import sqrt_mod
            y = sqrt_mod(rhs, p)
            if y is not None:
                return (x, int(y))


def all_pseudo_mersenne(k, maxc):
    for c in range(1, maxc, 2):
        p = (1 << k) - c
        if p % 3 != 1:
            continue
        if is_prime(p):
            yield p, c


def find_instance(k, maxc=200000, maxb=5000, seed=1):
    rng = random.Random(seed)
    for p, c in all_pseudo_mersenne(k, maxc):
        ts = traces_for_p(p)
        for t in ts:
            r = p + 1 - t
            if not is_prime(r):
                continue
            # find b with this trace: test small b
            for b in range(1, maxb):
                if powmod(mpz(b), (p - 1) // 3, p) == 1:
                    continue  # need b not a cube to be a "generic" element; actually any b fine, but test order directly
                P = rand_point(b, p, rng)
                O = pt_mul(r, P, p, b)
                if O is None:
                    # nontrivial cube root of unity: find g with g^((p-1)/3) != 1
                    beta = None
                    for g in range(2, 500):
                        cand = powmod(mpz(g), (p - 1) // 3, p)
                        if cand != 1:
                            beta = cand
                            break
                    assert beta is not None and beta ** 3 % p == 1
                    # eigenvalue of phi on <P>: phi(P) = (beta*x, y) must be mu*P, mu in {roots}
                    phiP = (beta * P[0] % p, P[1])
                    for g2 in range(2, 500):
                        if powmod(mpz(g2), (r - 1) // 3, r) != 1:
                            w = powmod(mpz(g2), (r - 1) // 6, r)
                            lam = int(w * w % r)
                            lam2 = lam * lam % r
                            mu = None
                            for cand in (lam, lam2):
                                if pt_mul(cand, P, p, b) == (phiP[0] % p, phiP[1] % p):
                                    mu = cand
                                    break
                            if mu is None:
                                continue
                            return {"k": k, "p": int(p), "c": c, "b": b, "r": int(r),
                                    "t": int(t), "px": int(P[0]), "py": int(P[1]),
                                    "beta": int(beta), "lambda": int(mu)}
                    raise RuntimeError("no eigenvalue match")
    return None


if __name__ == "__main__":
    out = {}
    for k in [24, 28, 32, 36, 40, 44, 48]:
        inst = find_instance(k, seed=42)
        if inst is None:
            print(k, "FAILED")
            continue
        # verify: P on curve, order r, phi(P) = lambda P, lambda^2+lambda+1=0 mod r
        p, b, r, lam, beta = inst["p"], inst["b"], inst["r"], inst["lambda"], inst["beta"]
        P = (inst["px"], inst["py"])
        assert (P[0] ** 3 + b - P[1] ** 2) % p == 0
        assert pt_mul(r, P, p, b) is None
        assert pt_mul((r - 1) // 2, P, p, b) is not None  # P has order exactly r
        assert is_prime(r)
        assert beta ** 3 % p == 1 and beta != 1
        assert powmod(lam, 3, r) == 1 and (lam * lam + lam + 1) % r == 0 and lam != 1
        phiP = (beta * P[0] % p, P[1])
        assert pt_mul(lam, P, p, b) == (phiP[0], phiP[1]), "phi(P) != lambda P"
        out[k] = inst
        print(k, "OK c=", inst["c"], "b=", inst["b"], "t=", inst["t"], "lambda ok")
    json.dump(out, open("/Users/faddat/.zcode/workspace/1d78ada0-439f-4fcc-944f-f7b8c7fb305b/ecdlpwork/instances.json", "w"))
