#!/usr/bin/env python3
"""
Deterministic reproduce script for the T-0001 submission (lease experiment):
period-2 cycle-rate ratio R(J) of the A=2 negation walk vs the A=6 order-6
class walk on certified prime-order j=0 curves over F_p, restart-on-repeat
protocol (shortest lag 1..10 counted, history cleared).

Runs 2 instances at J in {16, 64} with a fixed seed and a fixed addition
budget per session; prints one JSON object on the final line. Stdlib only.
Runtime target: < 120 s.
"""
import json, math, random, sys

def is_prime(n):
    if n < 2: return False
    for p in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % p == 0: return n == p
    d = n - 1; s = 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x = pow(a, d, n)
        if x in (1, n-1): continue
        for _ in range(s-1):
            x = x*x % n
            if x == n-1: break
        else:
            return False
    return True



def sqrt_mod(a, m):
    """Tonelli-Shanks for prime modulus m; returns x with x^2 = a (mod m)."""
    a %= m
    if a == 0: return 0
    if pow(a, (m-1)//2, m) != 1: return None
    if m % 4 == 3:
        r = pow(a, (m+1)//4, m)
        return r if r*r % m == a else None
    q = m - 1; s = 0
    while q % 2 == 0: q //= 2; s += 1
    z = 2
    while pow(z, (m-1)//2, m) != m-1: z += 1
    c, t, r, M = pow(z, q, m), pow(a, q, m), pow(a, (q+1)//2, m), s
    while t != 1:
        i, t2 = 0, t
        while t2 != 1: t2 = t2*t2 % m; i += 1
        b = pow(c, 1 << (M - i - 1), m)
        M, c, t, r = i, b*b % m, t*b*b % m, r*b % m
    return r



def cornacchia_t(p):
    """All t with t^2 + 3v^2 = 4p, t >= 0, via Cornacchia (m = 4p, d = 3)."""
    m = 4 * p
    sp = sqrt_mod(m - 3, p)   # x^2 = -3 mod p  (p = 1 mod 3 => exists)
    if sp is None: return []
    # lift to x^2 = -3 mod 4p via CRT: x = +-1 mod 4 (as -3 = 1 mod 4)
    roots = []
    for r4 in (1, 3):
        # x = r4 mod 4, x = sp mod p  and x = -sp mod p
        for s in (sp, p - sp):
            # CRT: x = s + p * k, k* p = r4 - s mod 4
            k = ((r4 - s) % 4) * pow(p % 4, -1, 4) % 4
            roots.append((s + p * k) % m)
    out = set()
    for x0 in roots:
        a, b = m, x0
        while b*b > m:
            a, b = b, a % b
        for t in (b, ):
            r2 = m - t*t
            if r2 < 0 or r2 % 3: continue
            v = math.isqrt(r2 // 3)
            if v*v == r2 // 3:
                out.add(t)
    return sorted(out)



def prime_cube_root(p):
    """Deterministic primitive cube root of unity mod p (p = 1 mod 3)."""
    g = 2
    while True:
        z = pow(g, (p-1)//3, p)
        if z != 1 and pow(z, 3, p) == 1:
            return min(z, pow(z, 2, p))
        g += 1



class Curve:
    """E: y^2 = x^3 + b over F_p, prime-order subgroup N (here #E = N)."""
    def __init__(self, p, b, N, zeta):
        self.p = p; self.b = b % p; self.N = N; self.zeta = zeta
        self.zeta2 = zeta*zeta % p

    def add(self, P, Q):
        p = self.p
        if P is None: return Q
        if Q is None: return P
        x1, y1 = P; x2, y2 = Q
        if x1 == x2:
            if (y1 + y2) % p == 0: return None
            m = 3*x1*x1 * pow(2*y1, -1, p) % p
        else:
            m = (y2 - y1) * pow(x2 - x1, -1, p) % p
        x3 = (m*m - x1 - x2) % p
        return (x3, (m*(x1 - x3) - y1) % p)

    def mul(self, k, P):
        R = None; Qp = P
        while k:
            if k & 1: R = self.add(R, Qp)
            Qp = self.add(Qp, Qp); k >>= 1
        return R



def certify_lambda(cur, G):
    """lambda in F_N: lambda*P == (zeta*x(P), y(P)) on 5 random points."""
    N = cur.N
    s3 = sqrt_mod(N-3, N)
    if s3 is None: return None
    inv2 = pow(2, -1, N)
    cands = ((s3-1)*inv2 % N, (-s3-1)*inv2 % N)
    rng = random.Random(2026)
    pts = []
    Pk = G
    for _ in range(5):
        pts.append(Pk); Pk = cur.add(Pk, G)
    for lam in cands:
        if all(cur.mul(lam, P) == (cur.zeta*P[0] % cur.p, P[1]) for P in pts):
            return lam
    return None



def gen_instance(bits, rng):
    """Certified prime-order j=0 curve instance. Returns (cur, G, lam, N)."""
    for _ in range(200000):
        lo = 1 << (bits-1)
        p = rng.randrange(lo, 2*lo) | 1
        while p < 2*lo and (not is_prime(p) or p % 3 != 1):
            p += 2
        if p >= 2*lo or not is_prime(p) or p % 3 != 1:
            continue
        ok = False
        for t in cornacchia_t(p):
            if t == 0: continue
            N = p + 1 - t
            if N <= 4 or not is_prime(N) or (N-1) % 3: continue
            for b in (rng.randrange(2, p) for _ in range(20)):
                cur = Curve(p, b, N, prime_cube_root(p))
                G = None
                for _ in range(60):
                    x = rng.randrange(0, p)
                    rhs = (x*x % p * x + cur.b) % p
                    y = sqrt_mod(rhs, p)
                    if y is not None: G = (x, y); break
                if G is None or cur.mul(N, G) is not None: continue
                lam = certify_lambda(cur, G)
                if lam is None: continue
                return cur, G, lam, N
    raise RuntimeError('no instance')

# ---------------- walks ----------------



def make_canon(mode, cur):
    p = cur.p
    if mode == 'neg':
        def canon(P):
            x, y = P
            yl = y if y <= p - y else p - y
            return (x, yl)
        def fold_scalar(x_u, y_u, lam, N):
            # s in {1,-1}: cn = (x_u, sign*y_u)
            yl = y_u if y_u <= p - y_u else p - y_u
            return 1 if y_u == yl else N - 1
    else:
        z, z2 = cur.zeta, cur.zeta2
        def canon(P):
            x, y = P
            yn = p - y
            best = None
            for xx in (x, z*x % p, z2*x % p):
                for yy in (y, yn):
                    t = (xx, yy)
                    if best is None or t < best: best = t
            return best
        def fold_scalar(x_u, y_u, lam, N):
            # find e with zeta^e * x_u == cn_x ; then sign from y
            yn = p - y_u
            best = None; best_e = 0; best_sign = 1
            for e, xx in enumerate((x_u, z*x_u % p, z2*x_u % p)):
                for sg, yy in ((1, y_u), (N-1, yn)):
                    t = (xx, yy)
                    if best is None or t < best:
                        best = t; best_e = e; best_sign = sg
            if x_u == 0: raise ZeroDivisionError
            s = best_sign
            if best_e == 1: s = s * lam % N
            elif best_e == 2: s = s * (lam*lam % N) % N
            return s
    return canon, fold_scalar



WINDOW = 10

def run_session(cur, G, lam, Q, J, mode, max_add, rng):
    p = cur.p; N = cur.N
    z = cur.zeta; z2 = z*z % p
    if mode == 'neg':
        def canon(P):
            x, y = P
            return (x, y if y <= p-y else p-y)
        def fold_scalar(wpt, cn):
            return 1 if wpt[1] == cn[1] else N-1
    else:
        def canon(P):
            x, y = P
            yn = p - y
            return min(((x,y),(x,yn),(z*x % p,y),(z*x % p,yn),
                        (z2*x % p,y),(z2*x % p,yn)))
        def fold_scalar(wpt, cn):
            x_u, y_u = wpt
            yn = p - y_u
            for e, xx in enumerate((x_u, z*x_u % p, z2*x_u % p)):
                for sg, yy in ((1, y_u), (N-1, yn)):
                    if (xx, yy) == cn:
                        return sg if e == 0 else (sg*lam % N if e == 1
                                                  else sg*(lam*lam % N) % N)
            return None
    tab = sorted({rng.randrange(1, N) for _ in range(J*2)})[:J]
    pts = [cur.mul(a, G) for a in tab]
    dpmod = 1 << 8
    def new_walker():
        A0 = rng.randrange(1, N); B0 = rng.randrange(0, N)
        wpt = cur.add(cur.mul(A0, G), cur.mul(B0, Q)) if B0 else cur.mul(A0, G)
        if wpt is None: return new_walker()
        c0 = canon(wpt)
        s0 = fold_scalar(wpt, c0)
        if s0 is None: return new_walker()
        return [s0*A0 % N, s0*B0 % N, c0, []]
    walkers = [new_walker() for _ in range(4)]
    ev2 = elig2 = 0
    solved = None
    dps = {}
    additions = 0
    while additions < max_add:
        for w in walkers:
            a_hat, b_hat, c, hist = w
            i = c[0] % J
            u = cur.add(c, pts[i])
            additions += 1; elig2 += 1
            if u is None:
                w[:] = new_walker(); continue
            x_u, y_u = u
            if x_u == 0:
                w[:] = new_walker(); continue
            cn = canon(u)
            s = fold_scalar(u, cn)
            if s is None:
                w[:] = new_walker(); continue
            na = s * (a_hat + tab[i]) % N
            nb = s * b_hat % N
            hit = None
            if cn == c: hit = 1
            else:
                for l in range(1, min(WINDOW, len(hist)) + 1):
                    if cn == hist[-l]:
                        hit = l; break
            if hit is not None:
                if hit == 2: ev2 += 1
                w[:] = new_walker()
                continue
            hist.append(cn)
            if len(hist) > WINDOW: hist = hist[1:]
            w[0], w[1], w[2], w[3] = na, nb, cn, hist
            if cn[0] % dpmod == 0:
                prev = dps.get(cn[0])
                if prev is None:
                    dps[cn[0]] = (na, nb)
                else:
                    A2, B2 = prev
                    dB = (nb - B2) % N
                    if dB:
                        K = (A2 - na) * pow(dB, -1, N) % N
                        if cur.mul(K, G) == Q:
                            solved = K
                    w[:] = new_walker()
    return ev2, elig2, solved

def main():
    rng = random.Random(0x1201)
    out = {}
    ok = bad = 0
    for J in (16, 64):
        acc = {'neg': [0,0], 'class': [0,0]}
        for inst in range(2):
            cur, G, lam, N = gen_instance(24, rng)
            K = rng.randrange(1, N)
            Q = cur.mul(K, G)
            for mode in ('neg', 'class'):
                ev2, elig2, solved = run_session(cur, G, lam, Q, J, mode, 60000, rng)
                acc[mode][0] += ev2; acc[mode][1] += elig2
                if solved is not None:
                    if solved == K: ok += 1
                    else: bad += 1
        rn = acc['neg'][0]/acc['neg'][1]
        rc = acc['class'][0]/acc['class'][1]
        out[f'J{J}'] = {'rate_neg': rn, 'rate_neg_AJ': rn*2*J,
                        'rate_class': rc, 'rate_class_AJ': rc*6*J,
                        'R': rn/rc, 'pred_R': 3*(1-1/(2*J))**2,
                        'events_neg': acc['neg'][0], 'events_class': acc['class'][0],
                        'elig_neg': acc['neg'][1], 'elig_class': acc['class'][1]}
    out['solves_ok'] = ok; out['solves_bad'] = bad
    print('RESULT_JSON ' + json.dumps(out))

if __name__ == '__main__':
    main()
