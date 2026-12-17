"""Exact xedni lift: general plane cubic through s lifted points -> y^2 = x^3 + A x + B over Q.
Pure stdlib, Fraction arithmetic only.

Chain (base point P0 = one of the lifted points, not a flex):
  F(x0+l, y0+t l) = l (C1(t) + B2(t) l + A3(t) l^2),  deg C1<=1, B2<=2, A3<=3.
  tangent at P0: slope t0 (C1(t0)=0); third intersection R: l_R=-B2(t0)/A3(t0).
  W = 2 A3 l + B2 satisfies W^2 = D(t) = B2^2 - 4 A3 C1 (quartic).  D(t0) = B2(t0)^2 (a square, NOT a root).
  a := -B2(t0), so D(t0)=a^2.  Put t = t0 + 1/u, w = W u^2:  w^2 = a^2 u^4 + d1 u^3 + d2 u^2 + d3 u + d4
  (d_k = Taylor coefficients of D at t0).  beta = d1/(2a), L = d2 - beta^2, z = w - a u^2 - beta u gives
  u^2 (2 a z - L) + u (2 beta z - d3) + (z^2 - d4) = 0, a quadratic in u; with v = 2(2az-L)u + (2 beta z - d3):
  v^2 = c3 z^3 + c2 z^2 + c1 z + c0, c3=-8a.  X=c3 z, Y=c3 v gives Y^2 = X^3 + c2 X^2 + c1 c3 X + c0 c3^2,
  then x = X + c2/3 removes the square term.  P0 maps to infinity, R to the finite point 2az=L.
"""
import random
from fractions import Fraction as Fr

MONS = [(3, 0), (2, 1), (2, 0), (1, 2), (1, 1), (1, 0), (0, 3), (0, 2), (0, 1), (0, 0)]  # x^i y^j, Z=1


class Degenerate(Exception):
    pass


class BadReduction(Exception):
    pass


def eval_cubic(c, x, y):
    return sum(ci * x ** i * y ** j for ci, (i, j) in zip(c, MONS))


def nullspace(rows, ncols):
    """exact rational null space basis of the matrix rows (list of lists of Fractions)"""
    m = [list(map(Fr, r)) for r in rows]
    piv = []
    r = 0
    for col in range(ncols):
        pr = next((i for i in range(r, len(m)) if m[i][col] != 0), None)
        if pr is None:
            continue
        m[r], m[pr] = m[pr], m[r]
        inv = 1 / m[r][col]
        m[r] = [v * inv for v in m[r]]
        for i in range(len(m)):
            if i != r and m[i][col] != 0:
                f = m[i][col]
                m[i] = [a - f * b for a, b in zip(m[i], m[r])]
        piv.append(col)
        r += 1
        if r == len(m):
            break
    free = [c for c in range(ncols) if c not in piv]
    basis = []
    for fcol in free:
        v = [Fr(0)] * ncols
        v[fcol] = Fr(1)
        for k, pc in enumerate(piv):
            v[pc] = -m[k][fcol]
        basis.append(v)
    return basis, len(piv)


# ---- tiny polynomials in t (list of coefficients, low degree first) ----
def padd(a, b):
    n = max(len(a), len(b))
    return [(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(n)]


def pmul(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


def pscale(a, c):
    return [c * x for x in a]


def peval(a, t):
    r = 0
    for c in reversed(a):
        r = r * t + c
    return r


def ppow(a, n):
    r = [1]
    for _ in range(n):
        r = pmul(r, a)
    return r


def taylor(a, t0):
    """coefficients of a(t0 + s) in s (low first), by repeated synthetic division by (t - t0)"""
    cur = list(reversed(a))
    out = []
    while cur:
        q = []
        rem = 0
        for c in cur:
            rem = rem * t0 + c
            q.append(rem)
        out.append(q.pop())
        cur = q
    return out


def pencil(c, x0, y0):
    """F(x0+l, y0+t l) = sum_k l^k P_k(t); returns [P0,P1,P2,P3] as t-polynomials"""
    out = [[0] for _ in range(4)]
    for ci, (i, j) in zip(c, MONS):
        if ci == 0:
            continue
        # (x0+l)^i (y0+t l)^j = sum_a sum_b C(i,a)x0^(i-a) l^a * C(j,b) y0^(j-b) t^b l^b
        from math import comb
        for a_ in range(i + 1):
            for b_ in range(j + 1):
                k = a_ + b_
                coef = ci * comb(i, a_) * x0 ** (i - a_) * comb(j, b_) * y0 ** (j - b_)
                poly = [0] * b_ + [coef]
                out[k] = padd(out[k], poly)
    return out


class Chain:
    """parameters of the transform for a given cubic and base point; works over Fraction or Mod"""

    def __init__(self, c, x0, y0, one):
        P = pencil(c, x0, y0)
        if any(v != 0 for v in P[0]):
            raise Degenerate("P0 not on cubic")
        self.C1, self.B2, self.A3 = P[1][:2], P[2][:3], P[3][:4]
        self.C1 += [0] * (2 - len(self.C1)); self.B2 += [0] * (3 - len(self.B2)); self.A3 += [0] * (4 - len(self.A3))
        self.x0, self.y0 = x0, y0
        if self.C1[1] == 0:
            raise Degenerate("vertical tangent at P0")
        self.t0 = -self.C1[0] / self.C1[1]
        b0 = peval(self.B2, self.t0)
        if b0 == 0:
            raise Degenerate("P0 is a flex")
        a3 = peval(self.A3, self.t0)
        if a3 == 0:
            raise Degenerate("R at infinity")
        self.lR = -b0 / a3
        self.R = (x0 + self.lR, y0 + self.t0 * self.lR)
        D = padd(pmul(self.B2, self.B2), pscale(pmul(self.A3, self.C1), -4))
        D += [0] * (5 - len(D))
        self.D = D
        d = taylor(D, self.t0)
        d += [0] * (5 - len(d))
        self.a = -b0
        assert d[0] == self.a * self.a
        self.d1, self.d2, self.d3, self.d4 = d[1], d[2], d[3], d[4]
        self.beta = self.d1 / (2 * self.a)
        self.L = self.d2 - self.beta * self.beta
        a, be, L, d3, d4 = self.a, self.beta, self.L, self.d3, self.d4
        self.c3 = -8 * a
        self.c2 = 4 * L + 4 * be * be
        self.c1 = -4 * be * d3 + 8 * a * d4
        self.c0 = d3 * d3 - 4 * L * d4
        c3, c2, c1, c0 = self.c3, self.c2, self.c1, self.c0
        self.A = c1 * c3 - c2 * c2 / 3
        self.B = 2 * c2 ** 3 / 27 - c1 * c3 * c2 / 3 + c0 * c3 * c3
        if 4 * self.A ** 3 + 27 * self.B ** 2 == 0:
            raise Degenerate("singular Weierstrass cubic")

    def forward(self, x, y):
        lam = x - self.x0
        if lam == 0:
            raise Degenerate("point on vertical line through P0")
        t = (y - self.y0) / lam
        if t == self.t0:
            raise Degenerate("point on tangent line at P0")
        u = 1 / (t - self.t0)
        W = 2 * peval(self.A3, t) * lam + peval(self.B2, t)
        w = W * u * u
        z = w - self.a * u * u - self.beta * u
        v = 2 * (2 * self.a * z - self.L) * u + (2 * self.beta * z - self.d3)
        return (self.c3 * z + self.c2 / 3, self.c3 * v)

    def inverse(self, x, y):
        z = (x - self.c2 / 3) / self.c3
        v = y / self.c3
        den = 2 * (2 * self.a * z - self.L)
        if den == 0:
            raise Degenerate("image is R's image")
        u = (v - (2 * self.beta * z - self.d3)) / den
        if u == 0:
            raise Degenerate("u=0")
        w = z + self.a * u * u + self.beta * u
        W = w / (u * u)
        t = self.t0 + 1 / u
        A3t = peval(self.A3, t)
        if A3t == 0:
            raise Degenerate("A3(t)=0")
        lam = (W - peval(self.B2, t)) / (2 * A3t)
        return (self.x0 + lam, self.y0 + t * lam)


class Mod:
    __slots__ = ("v", "p")

    def __init__(self, v, p):
        self.v, self.p = v % p, p

    def _c(self, o):
        return o if isinstance(o, Mod) else Mod(o, self.p)

    def __add__(s, o): o = s._c(o); return Mod(s.v + o.v, s.p)
    __radd__ = __add__
    def __sub__(s, o): o = s._c(o); return Mod(s.v - o.v, s.p)
    def __rsub__(s, o): return Mod(o - s.v, s.p)
    def __mul__(s, o): o = s._c(o); return Mod(s.v * o.v, s.p)
    __rmul__ = __mul__
    def __neg__(s): return Mod(-s.v, s.p)
    def __pow__(s, n): return Mod(pow(s.v, n, s.p), s.p)
    def __truediv__(s, o):
        o = s._c(o)
        if o.v == 0:
            raise ZeroDivisionError
        return Mod(s.v * pow(o.v, -1, s.p), s.p)
    def __rtruediv__(s, o): return Mod(o, s.p) / s
    def __eq__(s, o): return s.v == (o.v if isinstance(o, Mod) else o % s.p)
    def __ne__(s, o): return not s == o
    def __hash__(s): return hash(s.v)


def red(fr, p):
    fr = Fr(fr)
    if fr.denominator % p == 0:
        raise BadReduction("denominator divisible by p")
    return Mod(fr.numerator * pow(fr.denominator, -1, p), p)


def lift_points(curve, pts, seed, krange=3):
    """step 2: x_i + p*k_i, y_i + p*m_i with k_i, m_i in [0, krange]"""
    p = curve[0]
    rnd = random.Random(seed)
    return [(x + p * rnd.randint(0, krange), y + p * rnd.randint(0, krange)) for (x, y) in pts]


def lift_xedni_info(curve, lifted, seed, max_tries=500, cubic=None, base=None):
    p = curve[0]
    s = len(lifted)
    rnd = random.Random(seed)
    stats = {}
    rows = [[Fr(x) ** i * Fr(y) ** j for (i, j) in MONS] for (x, y) in lifted]
    basis, rank = nullspace(rows, 10)
    if rank != s:
        raise Degenerate("lifted points impose dependent conditions on cubics")
    for attempt in range(max_tries):
        # random rational point in null space (integer coefficients; at s=9 the space is 1-dim: unique cubic)
        if len(basis) == 1:
            coef = [Fr(1)]
        else:
            coef = [Fr(rnd.randint(-5, 5)) for _ in basis]
            if all(c == 0 for c in coef):
                continue
        cub = [sum(c * b[k] for c, b in zip(coef, basis)) for k in range(10)]
        den = 1
        for v in cub:
            den = den * v.denominator // __import__("math").gcd(den, v.denominator)
        cub = [int(v * den) for v in cub]
        if cubic is not None:   # hand-chosen cubic (worked examples)
            cub = list(cubic)
        assert all(eval_cubic(cub, Fr(x), Fr(y)) == 0 for (x, y) in lifted)
        order = list(range(s)) if base is None else [base]
        if base is None:
            rnd.shuffle(order)
        for i0 in order:
            x0, y0 = Fr(lifted[i0][0]), Fr(lifted[i0][1])
            try:
                ch = Chain(cub, x0, y0, 1)
                imgs = []
                for k, (x, y) in enumerate(lifted):
                    imgs.append(None if k == i0 else ch.forward(Fr(x), Fr(y)))
                # exact checks
                for k, im in enumerate(imgs):
                    if im is None:
                        continue
                    assert im[1] ** 2 == im[0] ** 3 + ch.A * im[0] + ch.B, "image off curve"
                    assert ch.inverse(*im) == (Fr(lifted[k][0]), Fr(lifted[k][1])), "inverse mismatch"
                # reduction mod p: curve with good reduction, images reduce to points on it, and
                # the inverse map evaluated in F_p returns the original F_p points
                chp = None
                try:
                    cubp = [Mod(v, p) for v in cub]
                    chp = Chain(cubp, red(x0, p), red(y0, p), 1)
                except (Degenerate, ZeroDivisionError):
                    raise BadReduction("chain degenerates mod p")
                Ap, Bp = red(ch.A, p), red(ch.B, p)
                if (4 * Ap ** 3 + 27 * Bp ** 2).v == 0:
                    raise BadReduction("bad reduction of final curve")
                for k, im in enumerate(imgs):
                    if im is None:
                        continue
                    xm, ym = red(im[0], p), red(im[1], p)
                    assert (ym * ym - xm ** 3 - Ap * xm - Bp).v == 0, "reduction off curve"
                    try:
                        back = chp.inverse(xm, ym)
                    except (Degenerate, ZeroDivisionError):
                        raise BadReduction("inverse degenerates mod p")
                    assert back[0].v == lifted[k][0] % p and back[1].v == lifted[k][1] % p, "reduction mismatch"
                return dict(A=ch.A, B=ch.B, images=imgs, p0_index=i0, cubic=cub, t0=ch.t0, R=ch.R, D=ch.D,
                            chain=ch, degenerate=stats, attempts=attempt + 1)
            except Degenerate as e:
                stats[str(e)] = stats.get(str(e), 0) + 1
            except BadReduction as e:
                stats["bad reduction: " + str(e)] = stats.get("bad reduction: " + str(e), 0) + 1
            except ZeroDivisionError:
                stats["zero division"] = stats.get("zero division", 0) + 1
    raise RuntimeError("no non-degenerate configuration found: %r" % stats)


def lift_xedni(curve, lifted_points, seed):
    """-> (A, B, [(x_i, y_i) exact Fractions, None for the base point P0 = point at infinity])"""
    r = lift_xedni_info(curve, lifted_points, seed)
    return r["A"], r["B"], r["images"]
