"""Degree-6 real hyperelliptic balanced Mumford arithmetic, C_2: y^2=x^6+b.

Polynomial helpers and the RealGenus2Jac class follow the standard
Galbraith-Harrison-Mireles balanced formulas as used in the verified T-1112
implementation; trimmed to the generic add_slow/mul path needed here.
"""

def p_strip(A):
    while A and A[-1] == 0:
        A.pop()
    return A


def p_add(A, B, p):
    n = max(len(A), len(B))
    return p_strip([((A[i] if i < len(A) else 0) + (B[i] if i < len(B) else 0)) % p for i in range(n)])


def p_sub(A, B, p):
    n = max(len(A), len(B))
    return p_strip([((A[i] if i < len(A) else 0) - (B[i] if i < len(B) else 0)) % p for i in range(n)])


def p_neg(A, p):
    return p_strip([(-c) % p for c in A])


def p_mul(A, B, p):
    if not A or not B:
        return []
    R = [0] * (len(A) + len(B) - 1)
    for i, a in enumerate(A):
        if a:
            for j, b in enumerate(B):
                R[i + j] = (R[i + j] + a * b) % p
    return p_strip(R)


def p_divmod(A, B, p):
    A = p_strip(list(A))
    db = len(B) - 1
    inv_lb = pow(B[-1], -1, p)
    if len(A) - 1 < db:
        return [], A
    Q = [0] * (len(A) - db)
    while len(A) - 1 >= db:
        c = A[-1] * inv_lb % p
        sh = len(A) - 1 - db
        Q[sh] = c
        for i in range(db + 1):
            A[sh + i] = (A[sh + i] - c * B[i]) % p
        p_strip(A)
    return p_strip(Q), A


def p_mod(A, B, p):
    return p_divmod(A, B, p)[1]


def p_monic(A, p):
    A = p_strip(list(A))
    if not A:
        return []
    inv = pow(A[-1], -1, p)
    return [(c * inv) % p for c in A]


def p_xgcd(A, B, p):
    r0, r1 = p_strip(list(A)), p_strip(list(B))
    s0, s1, t0, t1 = [1], [], [], [1]
    while r1:
        q, r2 = p_divmod(r0, r1, p)
        r0, r1 = r1, r2
        s0, s1 = s1, p_sub(s0, p_mul(q, s1, p), p)
        t0, t1 = t1, p_sub(t0, p_mul(q, t1, p), p)
    if not r0:
        return [], [], []
    inv = pow(r0[-1], -1, p)
    return [(c * inv) % p for c in r0], [(c * inv) % p for c in s0], [(c * inv) % p for c in t0]


def p_deriv(A, p):
    return p_strip([(i * A[i]) % p for i in range(1, len(A))])


def p_eval(A, x, p):
    v = 0
    for c in reversed(A):
        v = (v * x + c) % p
    return v


def is_squarefree(F, p):
    g, _, _ = p_xgcd(F, p_deriv(F, p), p)
    return len(g) == 1


# ---------------------------------------------------------------------------
# 2. Elliptic curve arithmetic (short & general cubic y^2 = x^3 + a2 x^2 + a4 x + a6)
# ---------------------------------------------------------------------------

class RealGenus2Jac:
    """Exact Galbraith-Harrison-Mireles balanced Mumford Jacobian on monic deg-6 y^2 = F(x)."""

    def __init__(self, F, p):
        self.F = p_strip(list(F))
        self.p = p
        assert len(self.F) == 7 and self.F[6] == 1
        assert is_squarefree(self.F, p)
        self.f0, self.f1, self.f2, self.f3, self.f4, self.f5 = self.F[:6]
        inv2 = (p + 1) // 2
        g2 = (self.f5 * inv2) % p
        g1 = ((self.f4 - g2 * g2) * inv2) % p
        g0 = ((self.f3 - 2 * g2 * g1) * inv2) % p
        self.Gp = [g0, g1, g2, 1]
        self.Gm = p_neg(self.Gp, p)
        assert len(p_sub(self.F, p_mul(self.Gp, self.Gp, p), p)) - 1 <= 2
        self.id = ((1,), (), 1)

    def _flip(self, u, v, n, V):
        p = self.p
        diff = p_sub(self.F, p_mul(V, V, p), p)
        q, rem = p_divmod(diff, u, p)
        assert not rem
        u_new = p_monic(q, p)
        v_new = p_mod(p_neg(V, p), u_new, p)
        deg_u = len(u) - 1
        deg_un = len(u_new) - 1
        l3 = V[3] if len(V) == 4 else 0
        n_new = (n + deg_u - 3) if l3 == 1 else (n + 3 - deg_un)
        return u_new, v_new, n_new

    def reduce(self, u, v, n):
        p = self.p
        u = p_monic(u, p)
        v = p_mod(v, u, p)
        while True:
            du = len(u) - 1
            if du > 2:
                if du >= 4:
                    V = v
                else:
                    if n >= 0:
                        V = p_sub(self.Gp, p_mod(p_sub(self.Gp, v, p), u, p), p)
                    else:
                        V = p_sub(self.Gm, p_mod(p_sub(self.Gm, v, p), u, p), p)
                u, v, n = self._flip(u, v, n, V)
            elif n < 0:
                V = p_sub(self.Gm, p_mod(p_sub(self.Gm, v, p), u, p), p)
                u, v, n = self._flip(u, v, n, V)
            elif n > 2 - du:
                V = p_sub(self.Gp, p_mod(p_sub(self.Gp, v, p), u, p), p)
                u, v, n = self._flip(u, v, n, V)
            else:
                return (tuple(u), tuple(v), n)

    def neg(self, D):
        u, v, n = D
        return (u, tuple(p_neg(v, self.p)), 2 - (len(u) - 1) - n)

    def add_slow(self, D1, D2):
        p = self.p
        u1, v1, n1 = list(D1[0]), list(D1[1]), D1[2]
        u2, v2, n2 = list(D2[0]), list(D2[1]), D2[2]
        d1, e1, e2 = p_xgcd(u1, u2, p)
        d, c1, c2 = p_xgcd(d1, p_add(v1, v2, p), p)
        d0 = len(d) - 1
        s1 = p_mul(c1, e1, p)
        s2 = p_mul(c1, e2, p)
        s3 = c2
        u1d = p_divmod(u1, d, p)[0]
        u2d = p_divmod(u2, d, p)[0]
        u = p_mul(u1d, u2d, p)
        num = p_add(p_mul(p_mul(s1, u1, p), v2, p), p_mul(p_mul(s2, u2, p), v1, p), p)
        num = p_add(num, p_mul(s3, p_add(p_mul(v1, v2, p), self.F, p), p), p)
        v, rem = p_divmod(num, d, p)
        assert not rem
        v = p_mod(v, u, p)
        n = n1 + n2 + d0 - 1
        return self.reduce(u, v, n)

    def add(self, D1, D2):
        """Fast path for generic deg(u1)=deg(u2)=2, n1=n2=0, gcd(u1,u2)=1, k1 not in {1, -1}."""
        u1, v1, n1 = D1
        u2, v2, n2 = D2
        if len(u1) == 3 and len(u2) == 3 and n1 == 0 and n2 == 0:
            p = self.p
            p0, p1 = u1[0], u1[1]
            q0, q1 = u2[0], u2[1]
            d1 = (p1 - q1) % p
            d0 = (p0 - q0) % p
            res = (d0 * d0 - d1 * d0 * q1 + d1 * d1 * q0) % p
            if res != 0:
                inv_r = pow(res, -1, p)
                s1 = (-d1 * inv_r) % p
                s0 = ((d0 - d1 * q1) * inv_r) % p
                v10 = v1[0] if len(v1) > 0 else 0
                v11 = v1[1] if len(v1) > 1 else 0
                v20 = v2[0] if len(v2) > 0 else 0
                v21 = v2[1] if len(v2) > 1 else 0
                dv0 = (v20 - v10) % p
                dv1 = (v21 - v11) % p
                t2 = (dv1 * s1) % p
                k1 = (dv1 * s0 + dv0 * s1 - t2 * q1) % p
                k0 = (dv0 * s0 - t2 * q0) % p
                lead = (1 - k1 * k1) % p
                if lead != 0:
                    # F - V^2 = lead*x^6 + (f5 - 2*w3*w2)*x^5 + (f4 - w2^2 - 2*w3*w1)*x^4 + ...
                    # Divided by monic u_comp = x^4 + c3*x^3 + c2*x^2 + ... gives deg-2 u_new with n_new = -1 + 3 - 2 = 0!
                    w3 = k1
                    w2 = (k0 + k1 * p1) % p
                    w1 = (v11 + k0 * p1 + k1 * p0) % p
                    w0 = (v10 + k0 * p0) % p
                    c3 = (p1 + q1) % p
                    c2 = (p0 + q0 + p1 * q1) % p
                    inv_l = pow(lead, -1, p)
                    a5 = (self.f5 - 2 * w3 * w2) * inv_l % p
                    a4 = (self.f4 - w2 * w2 - 2 * w3 * w1) * inv_l % p
                    r1 = (a5 - c3) % p
                    r0 = (a4 - c2 - c3 * r1) % p
                    m1 = (w3 * (r1 * r1 - r0) - w2 * r1 + w1) % p
                    m0 = (w3 * r1 * r0 - w2 * r0 + w0) % p
                    nv1 = (-m1) % p
                    nv0 = (-m0) % p
                    if nv1:
                        return ((r0, r1, 1), (nv0, nv1), 0)
                    elif nv0:
                        return ((r0, r1, 1), (nv0,), 0)
                    else:
                        return ((r0, r1, 1), (), 0)
        return self.add_slow(D1, D2)

    def mul(self, k, D):
        if k < 0:
            return self.mul(-k, self.neg(D))
        R = self.id
        Q = D
        while k > 0:
            if k & 1:
                R = self.add(R, Q)
            Q = self.add(Q, Q)
            k >>= 1
        return R

