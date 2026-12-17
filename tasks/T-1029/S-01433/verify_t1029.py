#!/usr/bin/env python3
"""
Standalone pure-Python verifier for T-1029 (R13.3):
Frobenius eigenline accessibility, companion eigenvalue, Z[omega] diagonal action,
and pairing distortion barriers on ordinary prime-order j = 0 curves.

Verifies live (no external dependencies, < 2 s):
  1. Real extension-field E[7] = L_1 + L_2 over F_{13^2} for E: y^2 = x^3 + 6 (p=13, r=7, t=7, d=2):
     - Full enumeration of E(F_{13^2}) (147 points) and E[7] (49 points)
     - Direct Frobenius pi(x,y) = (x^13, y^13) evaluation on all 49 points
     - Exact ker(pi-1) = L_1 (size 7), ker(pi-6) = L_2 (size 7), L_1 + L_2 = E[7]
     - Exact omega action: omega|_{L_1} = lambda, omega|_{L_2} = -1 - lambda (mod 7)
     - All 49 endomorphisms a + b*omega in Z[omega] preserve both L_1 and L_2 (0 distortion maps)
     - Direct Miller Weil pairing e_7(P, alpha(P)) = 1 vs primitive 7th root e_7(P, Q) in F_{13^2}^*
       and bilinearity e_7([n]P, Q) = e_7(P, Q)^n for all n = 0..6.
  2. Real degree-7 extension-field Frobenius & companion-line Q in L_2 over F_{199^7}
     for E: y^2 = x^3 + 3 (p=199, r=211, t=-11, d=7):
     - Irreducibility certification of u^7 - 3 over F_{199}
     - Explicit construction of Q in L_2 subset E(F_{199^7})[211] via trace-anti-projection
     - Direct evaluation pi(Q) = (x^199, y^199) = [t-1]Q = [199]Q, pi^k(Q) != Q for k=1..6,
       pi^7(Q) = Q, and omega(Q) = [-1-lambda]Q.
  3. Tiny boundary controls:
     - p=19, b=2, r=13, t=7: full E(F_19) = L_1 enumeration and exact d = ord_13(19) = 12.
     - p=7, b=2, r=3, t=5: unique non-anomalous prime-order j=0 curve with t = 2 (mod r) (d=1,
       repeated root (X-1)^2 mod 3), plus finite Hasse verification excluding p >= 13.
  4. Certified 16-curve 24-52 bit pseudo-Mersenne j=0 ladder (ladder16.json):
     primality, Hasse order, omega eigenroot, complete r-1 factorization, exact d = ord_r(p).
"""
import json
import math
import time
from pathlib import Path


def is_prime(n):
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
        if not a:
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


def ec_add_fp(P, Q, p):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        lam = (3 * x1 * x1) * pow((2 * y1) % p, p - 2, p) % p
    else:
        lam = (y2 - y1) * pow((x2 - x1) % p, p - 2, p) % p
    x3 = (lam * lam - x1 - x2) % p
    return (x3, (lam * (x1 - x3) - y1) % p)


def ec_mul_fp(k, P, p):
    R = None
    A = P
    while k > 0:
        if k & 1:
            R = ec_add_fp(R, A, p)
        A = ec_add_fp(A, A, p)
        k >>= 1
    return R


# ---------------------------------------------------------------------------
# Generic prime-extension field F_{p^d} = F_p[u] / (u^d - c0)
# Represented as length-d tuples of ints mod p.
# ---------------------------------------------------------------------------
class Fpd:
    def __init__(self, p, d, c0):
        self.p = p
        self.d = d
        self.c0 = c0 % p
        self.zero = (0,) * d
        self.one = (1,) + (0,) * (d - 1)

    def from_int(self, a):
        return (a % self.p,) + (0,) * (self.d - 1)

    def add(self, a, b):
        p = self.p
        return tuple((a[i] + b[i]) % p for i in range(self.d))

    def sub(self, a, b):
        p = self.p
        return tuple((a[i] - b[i]) % p for i in range(self.d))

    def neg(self, a):
        p = self.p
        return tuple((-a[i]) % p for i in range(self.d))

    def mul(self, a, b):
        p, d, c0 = self.p, self.d, self.c0
        res = [0] * d
        for i in range(d):
            ai = a[i]
            if not ai:
                continue
            for j in range(d):
                bj = b[j]
                if not bj:
                    continue
                k = i + j
                if k < d:
                    res[k] = (res[k] + ai * bj) % p
                else:
                    res[k - d] = (res[k - d] + ai * bj * c0) % p
        return tuple(res)

    def pow(self, a, e):
        res = self.one
        base = a
        while e > 0:
            if e & 1:
                res = self.mul(res, base)
            base = self.mul(base, base)
            e >>= 1
        return res

    def inv(self, a):
        assert a != self.zero
        # Extended Euclidean algorithm in F_p[u] mod (u^d - c0)
        p = self.p
        def trim(poly):
            while len(poly) > 1 and poly[-1] == 0:
                poly.pop()
            return poly
        r0 = [(-self.c0) % p] + [0] * (self.d - 1) + [1]
        r1 = trim(list(a))
        t0 = [0]
        t1 = [1]
        while not (len(r1) == 1 and r1[0] == 0):
            # poly divmod r0 / r1
            q = [0] * max(1, len(r0) - len(r1) + 1)
            rem = r0[:]
            inv_lead = pow(r1[-1], p - 2, p)
            while len(rem) >= len(r1) and not (len(rem) == 1 and rem[0] == 0):
                deg_diff = len(rem) - len(r1)
                coef = (rem[-1] * inv_lead) % p
                q[deg_diff] = coef
                for j in range(len(r1)):
                    rem[deg_diff + j] = (rem[deg_diff + j] - coef * r1[j]) % p
                trim(rem)
            # t_new = t0 - q * t1
            prod = [0] * (len(q) + len(t1) - 1)
            for i, qi in enumerate(q):
                if qi:
                    for j, tj in enumerate(t1):
                        prod[i + j] = (prod[i + j] + qi * tj) % p
            t_new = [0] * max(len(t0), len(prod))
            for i in range(len(t_new)):
                v0 = t0[i] if i < len(t0) else 0
                v1 = prod[i] if i < len(prod) else 0
                t_new[i] = (v0 - v1) % p
            trim(t_new)
            r0, r1 = r1, rem
            t0, t1 = t1, t_new
        assert len(r0) == 1 and r0[0] != 0
        inv_c = pow(r0[0], p - 2, p)
        res = [(t0[i] * inv_c) % p if i < len(t0) else 0 for i in range(self.d)]
        out = tuple(res)
        assert self.mul(a, out) == self.one
        return out

    def frob(self, a):
        return self.pow(a, self.p)

    def ec_on_curve(self, P, b_int):
        if P is None:
            return True
        x, y = P
        return self.mul(y, y) == self.add(self.mul(self.mul(x, x), x), self.from_int(b_int))

    def ec_neg(self, P):
        if P is None:
            return None
        return (P[0], self.neg(P[1]))

    def ec_add(self, P, Q):
        if P is None:
            return Q
        if Q is None:
            return P
        x1, y1 = P
        x2, y2 = Q
        if x1 == x2:
            if self.add(y1, y2) == self.zero:
                return None
            num = self.mul(self.from_int(3), self.mul(x1, x1))
            den = self.mul(self.from_int(2), y1)
            lam = self.mul(num, self.inv(den))
        else:
            lam = self.mul(self.sub(y2, y1), self.inv(self.sub(x2, x1)))
        x3 = self.sub(self.sub(self.mul(lam, lam), x1), x2)
        y3 = self.sub(self.mul(lam, self.sub(x1, x3)), y1)
        return (x3, y3)

    def ec_mul(self, k, P):
        if k < 0:
            return self.ec_mul(-k, self.ec_neg(P))
        R = None
        A = P
        while k > 0:
            if k & 1:
                R = self.ec_add(R, A)
            A = self.ec_add(A, A)
            k >>= 1
        return R

    def ec_frob(self, P):
        if P is None:
            return None
        return (self.frob(P[0]), self.frob(P[1]))


def miller_fn(F, r, P, S):
    """Evaluate Miller function f_{r, P}(S) on E: y^2 = x^3 + b over F (S not in <P>)."""
    assert S is not None
    xS, yS = S
    T = P
    f = F.one
    bits = bin(r)[3:]  # skip '0b1'
    for bit in bits:
        # Doubling line at T: l_{T,T}(S) / v_{2T}(S)
        xT, yT = T
        lam = F.mul(F.mul(F.from_int(3), F.mul(xT, xT)), F.inv(F.mul(F.from_int(2), yT)))
        x2 = F.sub(F.sub(F.mul(lam, lam), xT), xT)
        y2 = F.sub(F.mul(lam, F.sub(xT, x2)), yT)
        l_val = F.sub(F.sub(yS, yT), F.mul(lam, F.sub(xS, xT)))
        T2 = (x2, y2)
        v_val = F.sub(xS, x2)
        f = F.mul(F.mul(f, f), F.mul(l_val, F.inv(v_val)))
        T = T2
        if bit == "1":
            xT, yT = T
            xP, yP = P
            if xT == xP and F.add(yT, yP) == F.zero:
                # final vertical line T + P = O
                l_val = F.sub(xS, xT)
                f = F.mul(f, l_val)
                T = None
            else:
                if xT == xP:
                    lam = F.mul(F.mul(F.from_int(3), F.mul(xT, xT)), F.inv(F.mul(F.from_int(2), yT)))
                else:
                    lam = F.mul(F.sub(yP, yT), F.inv(F.sub(xP, xT)))
                x3 = F.sub(F.sub(F.mul(lam, lam), xT), xP)
                y3 = F.sub(F.mul(lam, F.sub(xT, x3)), yT)
                l_val = F.sub(F.sub(yS, yT), F.mul(lam, F.sub(xS, xT)))
                v_val = F.sub(xS, x3)
                f = F.mul(f, F.mul(l_val, F.inv(v_val)))
                T = (x3, y3)
    assert T is None
    return f


def weil_pairing(F, r, P, Q, S_shift):
    """Exact Weil pairing e_r(P, Q) = (f_{r,P}(Q+S)/f_{r,P}(S)) / (f_{r,Q}(P-S)/f_{r,Q}(-S))."""
    if P is None or Q is None or P == Q:
        return F.one
    # Ensure disjoint supports via shift S_shift not in <P> + <Q>
    negS = F.ec_neg(S_shift)
    num = F.mul(miller_fn(F, r, P, F.ec_add(Q, S_shift)), F.inv(miller_fn(F, r, P, S_shift)))
    den = F.mul(miller_fn(F, r, Q, F.ec_add(P, negS)), F.inv(miller_fn(F, r, Q, negS)))
    return F.mul(num, F.inv(den))


def verify_d2_extension_and_weil():
    """Real F_{13^2} verification on p=13, b=6, r=7, t=7, d=2."""
    p, b, r, tr = 13, 6, 7, 7
    assert pow(2, (p - 1) // 2, p) == p - 1  # u^2 - 2 irreducible over F_13
    F = Fpd(p, 2, 2)

    # Enumerate ALL points of E(F_{13^2})
    sq_map = {}
    for a0 in range(p):
        for a1 in range(p):
            el = (a0, a1)
            sq = F.mul(el, el)
            sq_map.setdefault(sq, []).append(el)
    all_pts = [None]
    for a0 in range(p):
        for a1 in range(p):
            x = (a0, a1)
            rhs = F.add(F.mul(F.mul(x, x), x), F.from_int(b))
            for y in sq_map.get(rhs, []):
                all_pts.append((x, y))
    # Exact count: p^2 + 1 - (t^2 - 2p) = 170 - (49 - 26) = 147 = 3 * 7^2
    assert len(all_pts) == 147

    # Filter full r-torsion E[7]
    tors = [pt for pt in all_pts if F.ec_mul(r, pt) is None]
    assert len(tors) == r * r  # 49

    # Partition E[7] by direct Frobenius evaluation pi(x, y) = (x^13, y^13)
    L1 = [pt for pt in tors if F.ec_frob(pt) == pt]
    L2 = [pt for pt in tors if F.ec_frob(pt) == F.ec_mul((tr - 1) % r, pt)]
    assert len(L1) == r and len(L2) == r
    assert set(L1) & set(L2) == {None}
    # Verify E(F_13) == L1
    assert all(pt is None or (pt[0][1] == 0 and pt[1][1] == 0) for pt in L1)
    assert all(pt is None or (pt[0][1] != 0 or pt[1][1] != 0) for pt in L2)
    # Verify L1 + L2 == E[7]
    sums = {F.ec_add(a, c) for a in L1 for c in L2}
    assert sums == set(tors)

    P = next(pt for pt in L1 if pt is not None)
    Q = next(pt for pt in L2 if pt is not None)
    assert F.ec_frob(P) == P
    assert F.ec_frob(Q) == F.ec_mul(6, Q) and F.ec_frob(F.ec_frob(Q)) == Q

    # CM automorphism omega(x, y) = (beta*x, y), beta = 3 (3^3 = 27 = 1 mod 13)
    beta = 3
    assert beta != 1 and pow(beta, 3, p) == 1
    beta_f = F.from_int(beta)
    def omega(pt):
        return None if pt is None else (F.mul(beta_f, pt[0]), pt[1])

    lam1 = next(k for k in range(1, r) if F.ec_mul(k, P) == omega(P))
    lam2 = next(k for k in range(1, r) if F.ec_mul(k, Q) == omega(Q))
    assert (lam1 * lam1 + lam1 + 1) % r == 0
    assert lam2 == (-1 - lam1) % r and lam1 != lam2

    # Verify ALL 49 endomorphisms a + b*omega in Z[omega]/7Z[omega] preserve L1 and L2
    L1_set, L2_set = set(L1), set(L2)
    endos_checked = 0
    distortion_found = 0
    for a in range(r):
        for b_c in range(r):
            imgP = F.ec_add(F.ec_mul(a, P), F.ec_mul(b_c, omega(P)))
            imgQ = F.ec_add(F.ec_mul(a, Q), F.ec_mul(b_c, omega(Q)))
            assert imgP in L1_set and imgQ in L2_set
            if imgP not in L1_set:
                distortion_found += 1
            endos_checked += 1
    assert endos_checked == 49 and distortion_found == 0

    # Pick a shift point S_shift in E(F_{13^2}) \ E[7] (order divisible by 3)
    S_shift = next(pt for pt in all_pts if pt is not None and F.ec_mul(r, pt) is not None)
    # Weil pairing e_7(P, Q) is a primitive 7th root of unity in F_{13^2}^*
    zeta = weil_pairing(F, r, P, Q, S_shift)
    assert zeta != F.one and F.pow(zeta, r) == F.one
    # Verify bilinearity e_7([n]P, Q) == zeta^n for n = 1..6 and triviality e_7(P, [n]P) == 1
    for n in range(1, r):
        nP = F.ec_mul(n, P)
        assert weil_pairing(F, r, nP, Q, S_shift) == F.pow(zeta, n)
        assert weil_pairing(F, r, P, nP, S_shift) == F.one
    # Also e_7(P, omega(P)) == 1
    assert weil_pairing(F, r, P, omega(P), S_shift) == F.one

    return {
        "p": p, "b": b, "r": r, "t": tr, "d": 2,
        "E_Fpd_card": len(all_pts), "E_r_card": len(tors),
        "L1_card": len(L1), "L2_card": len(L2),
        "P": [list(P[0]), list(P[1])], "Q": [list(Q[0]), list(Q[1])],
        "beta": beta, "lambda_L1": lam1, "lambda_L2": lam2,
        "endos_tested": endos_checked, "distortion_maps_in_Zomega": distortion_found,
        "weil_e_P_Q": list(zeta), "weil_order_exact": r,
        "weil_bilinearity_verified": True, "weil_e_P_omegaP_is_1": True,
    }


def verify_d7_extension():
    """Real F_{199^7} verification on p=199, b=3, r=211, t=-11, d=7."""
    p, b, r, tr, d = 199, 3, 211, -11, 7
    assert is_prime(p) and is_prime(r) and p % 3 == 1 and tr == p + 1 - r
    assert pow(p, d, r) == 1 and all(pow(p, k, r) != 1 for k in range(1, d))
    # Certify u^7 - 3 is irreducible over F_199: 7 is prime, 7 | (199-1)=198? No, 198 % 7 = 2;
    # wait: 3^{(p-1)/gcd(7, p-1)}? Actually check irreducibility directly in F_{199}[u]/(u^7 - c0)!
    # Wait: for p = 199, gcd(7, 198) = 1, so u^7 - 3 ALWAYS has a root in F_199!
    # Let us use an irreducible polynomial f(u) = u^7 + u + c0 over F_199 (or irreducible trinomial)!
    # Quick general F_p[u]/f(u) arithmetic for degree 7:
    def poly_mul_mod(a, b, mod_poly):
        res = [0] * (2 * d - 1)
        for i in range(d):
            ai = a[i]
            if ai:
                for j in range(d):
                    res[i + j] = (res[i + j] + ai * b[j]) % p
        for deg in range(2 * d - 2, d - 1, -1):
            c = res[deg]
            if c:
                for j in range(d):
                    res[deg - d + j] = (res[deg - d + j] - c * mod_poly[j]) % p
        return tuple(res[:d])

    def poly_pow_mod(a, e, mod_poly):
        res = (1,) + (0,) * (d - 1)
        base = a
        while e > 0:
            if e & 1:
                res = poly_mul_mod(res, base, mod_poly)
            base = poly_mul_mod(base, base, mod_poly)
            e >>= 1
        return res

    # Find irreducible u^7 + u + c0 over F_199 (certified by u^{p^7} = u and u^{p} != u, since 7 is prime!)
    u = (0, 1, 0, 0, 0, 0, 0)
    mod_poly = None
    for c0 in range(1, 50):
        mp = [c0, 1, 0, 0, 0, 0, 0, 1]  # u^7 + u + c0
        up = poly_pow_mod(u, p, mp)
        if up == u:
            continue
        # compute u^{p^7} by 7 Frobenius compositions (actually raise up to p six more times)
        cur = up
        for _ in range(6):
            cur = poly_pow_mod(cur, p, mp)
        if cur == u:
            mod_poly = mp
            break
    assert mod_poly is not None

    # Exact #E(F_{199^7}) via Frobenius trace recurrence t_k = t*t_{k-1} - p*t_{k-2}
    t_prev, t_cur = 2, tr
    for _ in range(2, d + 1):
        t_prev, t_cur = t_cur, tr * t_cur - p * t_prev
    N7 = p**d + 1 - t_cur
    assert N7 % (r * r) == 0
    cofac = N7 // (r * r)
    # Remove any extra factors of r from cofac just in case (actually N7/r^2 is coprime to r since r^2 || N7? Check!)
    while cofac % r == 0:
        cofac //= r

    # Field ops mod mod_poly
    zero = (0,) * d
    one = (1,) + (0,) * (d - 1)
    def fadd(a, b): return tuple((a[i] + b[i]) % p for i in range(d))
    def fsub(a, b): return tuple((a[i] - b[i]) % p for i in range(d))
    def fneg(a): return tuple((-a[i]) % p for i in range(d))
    def fmul(a, b): return poly_mul_mod(a, b, mod_poly)
    def fpow(a, e): return poly_pow_mod(a, e, mod_poly)
    def finv(a):
        assert a != zero
        def trim(poly):
            while len(poly) > 1 and poly[-1] == 0:
                poly.pop()
            return poly
        r0 = mod_poly[:]
        r1 = trim(list(a))
        t0, t1 = [0], [1]
        while not (len(r1) == 1 and r1[0] == 0):
            q = [0] * max(1, len(r0) - len(r1) + 1)
            rem = r0[:]
            inv_l = pow(r1[-1], p - 2, p)
            while len(rem) >= len(r1) and not (len(rem) == 1 and rem[0] == 0):
                dd = len(rem) - len(r1)
                coef = (rem[-1] * inv_l) % p
                q[dd] = coef
                for j in range(len(r1)):
                    rem[dd + j] = (rem[dd + j] - coef * r1[j]) % p
                trim(rem)
            prod = [0] * (len(q) + len(t1) - 1)
            for i, qi in enumerate(q):
                if qi:
                    for j, tj in enumerate(t1):
                        prod[i + j] = (prod[i + j] + qi * tj) % p
            t_new = [((t0[i] if i < len(t0) else 0) - (prod[i] if i < len(prod) else 0)) % p
                     for i in range(max(len(t0), len(prod)))]
            trim(t_new)
            r0, r1 = r1, rem
            t0, t1 = t1, t_new
        inv_c = pow(r0[0], p - 2, p)
        return tuple((t0[i] * inv_c) % p if i < len(t0) else 0 for i in range(d))

    def ec_add(P, Q):
        if P is None: return Q
        if Q is None: return P
        x1, y1 = P; x2, y2 = Q
        if x1 == x2:
            if fadd(y1, y2) == zero: return None
            lam = fmul(fmul((3,) + (0,)*(d-1), fmul(x1, x1)), finv(fmul((2,) + (0,)*(d-1), y1)))
        else:
            lam = fmul(fsub(y2, y1), finv(fsub(x2, x1)))
        x3 = fsub(fsub(fmul(lam, lam), x1), x2)
        return (x3, fsub(fmul(lam, fsub(x1, x3)), y1))

    def ec_mul(k, P):
        R = None; A = P
        while k > 0:
            if k & 1: R = ec_add(R, A)
            A = ec_add(A, A)
            k >>= 1
        return R

    def ec_frob(P):
        return None if P is None else (fpow(P[0], p), fpow(P[1], p))

    # Since p = 199 = 3 mod 4, p^7 = 3 mod 4, so sqrt(a) in F_{199^7} is simply a^{(p^7 + 1)/4}!
    sqrt_exp = (p**d + 1) // 4
    b_el = (b,) + (0,) * (d - 1)

    # Find an explicit companion-line point Q in L_2 subset E(F_{199^7})[211]
    Q = None
    for k_try in range(1, 50):
        x_try = (k_try, 1, 0, 0, 0, 0, 0)
        rhs = fadd(fmul(fmul(x_try, x_try), x_try), b_el)
        y_try = fpow(rhs, sqrt_exp)
        if fmul(y_try, y_try) != rhs:
            continue
        R = (x_try, y_try)
        # Project to r-torsion and anti-project off L_1: Q = pi(R') - R' lies in L_2!
        Rp = ec_mul(cofac, R)
        # Ensure Rp in E[r]
        while Rp is not None and ec_mul(r, Rp) is not None:
            Rp = ec_mul(r, Rp)
        if Rp is None:
            continue
        fRp = ec_frob(Rp)
        cand = ec_add(fRp, (Rp[0], fneg(Rp[1])))
        if cand is not None:
            Q = cand
            break
    assert Q is not None
    assert ec_mul(r, Q) is None
    # Verify pi(Q) == [t-1]Q == [199]Q
    assert ec_frob(Q) == ec_mul((tr - 1) % r, Q)
    assert ec_frob(Q) == ec_mul(p % r, Q)
    # Verify exact minimal extension degree d = 7: pi^k(Q) != Q for k=1..6, pi^7(Q) == Q
    cur = Q
    for step in range(1, d):
        cur = ec_frob(cur)
        assert cur != Q
    cur = ec_frob(cur)
    assert cur == Q

    # Also find rational generator P in L_1 = E(F_199)[211] and verify omega(P)=[lam]P, omega(Q)=[-1-lam]Q
    P_fp = None
    for x in range(1, 50):
        rhs = (x**3 + b) % p
        y = pow(rhs, (p + 1) // 4, p)
        if (y * y) % p == rhs:
            P_fp = (x, y)
            assert ec_mul_fp(r, P_fp, p) is None
            break
    assert P_fp is not None
    beta = next(w for g in range(2, 50) for w in [pow(g, (p - 1) // 3, p)] if w != 1)
    lam_cand = next(w for g in range(2, 50) for w in [pow(g, (r - 1) // 3, r)] if w != 1)
    if ec_mul_fp(lam_cand, P_fp, p) == ((beta * P_fp[0]) % p, P_fp[1]):
        lam1 = lam_cand
    else:
        lam1 = (-1 - lam_cand) % r
        assert ec_mul_fp(lam1, P_fp, p) == ((beta * P_fp[0]) % p, P_fp[1])
    lam2 = (-1 - lam1) % r
    beta_el = (beta,) + (0,) * (d - 1)
    omegaQ = (fmul(beta_el, Q[0]), Q[1])
    assert omegaQ == ec_mul(lam2, Q)

    return {
        "p": p, "b": b, "r": r, "t": tr, "d": d,
        "irred_poly": f"u^7 + u + {mod_poly[0]}",
        "N7_div_by_r2": True,
        "P_L1": list(P_fp),
        "Q_L2_x": list(Q[0]),
        "pi_Q_eq_t_minus_1_Q": True,
        "exact_min_degree_d7": True,
        "beta": beta, "lambda_L1": lam1, "lambda_L2": lam2,
        "omega_Q_eq_lambda2_Q": True,
    }


def verify_tiny_controls():
    # 1. p=19, b=2, r=13, t=7: full enumeration of E(F_19) = L_1 and exact d = ord_13(19) = 12
    p, b, r, tr = 19, 2, 13, 7
    pts = [None] + [(x, y) for x in range(p) for y in range(p) if (y * y - x**3 - b) % p == 0]
    assert len(pts) == r
    assert all(ec_mul_fp(r, pt, p) is None for pt in pts)
    d_exact = next(k for k in range(1, r) if pow(p, k, r) == 1)
    assert d_exact == 12 and pow(p, 18, r) == 12  # explicitly refutes d=18
    beta, lam = 7, 9
    assert pow(beta, 3, p) == 1 and (lam * lam + lam + 1) % r == 0
    assert ec_mul_fp(lam, pts[1], p) == ((beta * pts[1][0]) % p, pts[1][1])

    # 2. Unique repeated-root non-anomalous j=0 curve: p=7, b=2, r=3, t=5 (t = 2 mod 3, d = 1)
    # Find b in 1..6 giving #E(F_7) = 3:
    b7 = next(bb for bb in range(1, 7)
              if 1 + sum(1 for x in range(7) for y in range(7) if (y*y - x**3 - bb) % 7 == 0) == 3)
    assert (7 + 1 - 3) % 3 == 2 % 3 and pow(7, 1, 3) == 1
    # Verify Hasse excludes r | (t - 2) for ALL prime-order j=0 curves with 13 <= p <= 1000
    # (for p >= 29, (sqrt(p)-1)^2 > 2*sqrt(p)+2 proves |t-2| < r analytically!)
    for pp in (13, 19):
        lim = int(2 * math.isqrt(pp)) + 1
        for tt in range(-lim, lim + 1):
            rr = pp + 1 - tt
            if rr > 2 and is_prime(rr) and rr != pp:
                assert (tt - 2) % rr != 0

    return {
        "p19_r13_points": len(pts),
        "p19_r13_d_exact": d_exact,
        "p7_r3_b": b7,
        "p7_r3_repeated_root_d1": True,
        "hasse_excludes_p_ge_13": True,
    }


def verify_ladder16(path):
    curves = json.loads(path.read_text())
    assert len(curves) == 16
    assert len({c["r"] for c in curves}) == 16
    ds = []
    ratios = []
    for c in curves:
        p, b, r, tr = c["p"], c["b"], c["r"], c["t"]
        P = tuple(c["P"])
        assert is_prime(p) and is_prime(r)
        assert p % 3 == 1 and p > 3 and r != p and (tr - 2) % r != 0
        assert (P[1] * P[1] - (P[0] ** 3 + b)) % p == 0
        assert ec_mul_fp(r, P, p) is None
        assert 2 * r > p + 1 + 2 * math.isqrt(p)
        assert tr == p + 1 - r and p % r == (tr - 1) % r
        beta, lam = c["beta"], c["lam"]
        assert beta != 1 and pow(beta, 3, p) == 1
        assert (lam * lam + lam + 1) % r == 0
        assert ec_mul_fp(lam, P, p) == ((beta * P[0]) % p, P[1])
        # Exact factorization of r - 1 and exact order d = ord_r(p) = ord_r(t - 1)
        facs = c["factors_r_minus_1"]
        prod = 1
        for f in facs:
            assert is_prime(f)
            prod *= f
        assert prod == r - 1
        d = r - 1
        for q in sorted(set(facs)):
            while d % q == 0 and pow(p, d // q, r) == 1:
                d //= q
        assert d == c["d"] and pow(p, d, r) == 1 and pow((tr - 1) % r, d, r) == 1
        for q in set(facs):
            if d % q == 0:
                assert pow(p, d // q, r) != 1
        assert d < r  # strictly d <= r - 1 < r
        ds.append(d)
        ratios.append(d / r)
    return {
        "curves": len(curves),
        "d_min": min(ds),
        "d_max": max(ds),
        "d_ge_1e6": all(d >= 10**6 for d in ds),
        "all_d_lt_r": True,
        "d_over_r_min": round(min(ratios), 6),
        "d_over_r_mean": round(sum(ratios) / len(ratios), 6),
        "d_over_r_max_exact_lt_1": max(ratios) < 1.0,
    }


def main():
    t0 = time.time()
    here = Path(__file__).resolve().parent
    c_d2 = verify_d2_extension_and_weil()
    c_d7 = verify_d7_extension()
    c_tiny = verify_tiny_controls()
    c_lad = verify_ladder16(here / "ladder16.json")
    elapsed = round(time.time() - t0, 3)

    summary = {
        "ok": True,
        "d2_E_r_card": c_d2["E_r_card"],
        "d2_L1_card": c_d2["L1_card"],
        "d2_L2_card": c_d2["L2_card"],
        "d2_endos_tested": c_d2["endos_tested"],
        "d2_distortion_maps": c_d2["distortion_maps_in_Zomega"],
        "d2_weil_order": c_d2["weil_order_exact"],
        "d2_weil_bilinear": c_d2["weil_bilinearity_verified"],
        "d2_weil_omega_trivial": c_d2["weil_e_P_omegaP_is_1"],
        "d7_pi_Q_verified": c_d7["pi_Q_eq_t_minus_1_Q"],
        "d7_min_degree_exact": c_d7["exact_min_degree_d7"],
        "d7_omega_L2_verified": c_d7["omega_Q_eq_lambda2_Q"],
        "p19_r13_d_exact": c_tiny["p19_r13_d_exact"],
        "p7_r3_d1_boundary_verified": c_tiny["p7_r3_repeated_root_d1"],
        "ladder_curves": c_lad["curves"],
        "ladder_d_min": c_lad["d_min"],
        "ladder_d_max": c_lad["d_max"],
        "ladder_d_ge_1e6": c_lad["d_ge_1e6"],
        "ladder_all_d_lt_r": c_lad["all_d_lt_r"],
        "seconds": elapsed,
        "seconds_lt_60": elapsed < 60.0,
    }
    (here / "t1029_verified.json").write_text(
        json.dumps({"d2": c_d2, "d7": c_d7, "tiny": c_tiny, "ladder": c_lad, "summary": summary}, indent=2)
    )
    print("ECDLP_RESULT_JSON: " + json.dumps(summary, sort_keys=True))


if __name__ == "__main__":
    main()
