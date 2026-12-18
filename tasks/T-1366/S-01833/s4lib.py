# Semaev S_4 for y^2 = x^3 + b, factor-base quotient algebra C = F_p[x1..x4]/(g(x1),g(x2),g(x3),x4^3-c^3), Macaulay-row spans.
import random, itertools
def pmul(A, B, p):
    R = {}
    for ea, ca in A.items():
        for eb, cb in B.items():
            e = (ea[0]+eb[0], ea[1]+eb[1], ea[2]+eb[2], ea[3]+eb[3])
            R[e] = (R.get(e, 0) + ca*cb) % p
    return {e: c for e, c in R.items() if c}
def padd(A, B, p, s=1):
    R = dict(A)
    for e, c in B.items():
        R[e] = (R.get(e, 0) + s*c) % p
    return {e: c for e, c in R.items() if c}
def pscale(A, k, p): return {e: c*k % p for e, c in A.items() if c*k % p}
def var(i):
    e = [0,0,0,0]; e[i] = 1; return {tuple(e): 1}
def const(c, p): return {(0,0,0,0): c % p} if c % p else {}
def s3_coeffs(i, j, p, b):
    xi, xj = var(i), var(j)
    xixj = pmul(xi, xj, p)
    a2 = pmul(padd(xi, xj, p, -1), padd(xi, xj, p, -1), p)
    a1 = pscale(padd(pmul(padd(xi, xj, p), xixj, p), const(2*b, p), p), -2, p)
    a0 = padd(pmul(xixj, xixj, p), pscale(padd(xi, xj, p), 4*b, p), p, -1)
    return a2, a1, a0
def s4_poly(p, b):
    a2, a1, a0 = s3_coeffs(0, 1, p, b); c2, c1, c0 = s3_coeffs(2, 3, p, b)
    t1 = padd(pmul(a2, c0, p), pmul(a0, c2, p), p, -1)
    t2 = padd(pmul(a2, c1, p), pmul(a1, c2, p), p, -1)
    t3 = padd(pmul(a1, c0, p), pmul(a0, c1, p), p, -1)
    return padd(pmul(t1, t1, p), pmul(t2, t3, p), p, -1)
def peval(A, xs, p):
    s = 0
    for e, c in A.items():
        t = c
        for x, k in zip(xs, e):
            if k: t = t * pow(x, k, p) % p
        s = (s + t) % p
    return s
# ---- EC helpers
def ec_add(P, Q, p):
    if P is None: return Q
    if Q is None: return P
    if P[0] == Q[0]:
        if (P[1]+Q[1]) % p == 0: return None
        l = 3*P[0]*P[0]*pow(2*P[1], -1, p) % p
    else: l = (Q[1]-P[1])*pow(Q[0]-P[0], -1, p) % p
    x = (l*l-P[0]-Q[0]) % p
    return (x, (l*(P[0]-x)-P[1]) % p)
def sqrt_mod(a, p):
    a %= p
    if a == 0: return 0
    if pow(a, (p-1)//2, p) != 1: return None
    q = p-1; s = 0
    while q % 2 == 0: q //= 2; s += 1
    z = 2
    while pow(z, (p-1)//2, p) != p-1: z += 1
    m = s; c = pow(z, q, p); t = pow(a, q, p); r = pow(a, (q+1)//2, p)
    while t != 1:
        i = 0; tt = t
        while tt != 1: tt = tt*tt % p; i += 1
        bb = pow(c, 1 << (m-i-1), p); m = i; c = bb*bb % p; t = t*c % p; r = r*bb % p
    return r
def point_of_x(x, p, b):
    y = sqrt_mod((x**3 + b) % p, p)
    return None if y is None else (x % p, y)
# ---- quotient algebra C
class Alg:
    """C = F_p[x1,x2,x3,x4]/(g(x1),g(x2),g(x3),x4^3-c3); g monic of degree m given by its roots. Elements: dict {(e1,e2,e3,e4): coef} on standard monomials."""
    def __init__(self, p, roots, c3):
        self.p = p; self.m = len(roots); self.c3 = c3 % p
        g = [1]
        for r in roots:  # multiply by (x - r)
            ng = [0]*(len(g)+1)
            for i, co in enumerate(g):
                ng[i+1] = (ng[i+1] + co) % p; ng[i] = (ng[i] - r*co) % p
            g = ng
        self.g = g  # low->high, len m+1
        # reduction of x^k (k<=2m) into standard 1-var basis
        self.powred = [[1 if i == k else 0 for i in range(self.m)] for k in range(self.m)]
        for k in range(self.m, 6):
            prev = self.powred[k-1]; top = prev[-1]
            nv = [0] + prev[:-1]
            nv = [(nv[i] - top*g[i]) % p for i in range(self.m)]
            self.powred.append(nv)
        self.powred4 = [[1 if i == k else 0 for i in range(3)] for k in range(3)]
        for k in range(3, 6):
            self.powred4.append([(self.c3*self.powred4[k-3][i]) % p for i in range(3)])
    def red_mono(self, e, coef):
        """reduce coef * x^e into dict on standard monomials"""
        vs = [self.powred[e[0]], self.powred[e[1]], self.powred[e[2]], self.powred4[e[3]]]
        out = {}
        for i1, c1 in enumerate(vs[0]):
            if not c1: continue
            for i2, c2 in enumerate(vs[1]):
                if not c2: continue
                for i3, c3 in enumerate(vs[2]):
                    if not c3: continue
                    for i4, c4 in enumerate(vs[3]):
                        if c4: out[(i1,i2,i3,i4)] = (out.get((i1,i2,i3,i4), 0) + coef*c1*c2*c3*c4) % self.p
        return out
    def reduce_poly(self, A):
        out = {}
        for e, c in A.items():
            for k, v in self.red_mono(e, c).items():
                out[k] = (out.get(k, 0) + v) % self.p
        return {k: v for k, v in out.items() if v}
    def mulx(self, A, i):
        """multiply element A (dict) by x_{i}"""
        p = self.p; out = {}
        for e, c in A.items():
            if i < 3:
                if e[i] + 1 < self.m:
                    ne = list(e); ne[i] += 1; ne = tuple(ne); out[ne] = (out.get(ne, 0) + c) % p
                else:  # x^m = -sum_{k<m} g_k x^k
                    for k in range(self.m):
                        ne = list(e); ne[i] = k; ne = tuple(ne)
                        out[ne] = (out.get(ne, 0) - c*self.g[k]) % p
            else:
                if e[3] + 1 < 3:
                    ne = (e[0], e[1], e[2], e[3]+1); out[ne] = (out.get(ne, 0) + c) % p
                else:
                    ne = (e[0], e[1], e[2], 0); out[ne] = (out.get(ne, 0) + c*self.c3) % p
        return {k: v for k, v in out.items() if v}
    def std_monos(self):
        return list(itertools.product(range(self.m), range(self.m), range(self.m), range(3)))
def weight(e): return sum(e) % 3
def rows_by_degree(alg, S):
    """for every standard multiplier mon (grouped by total degree delta), the reduced vector of mon*S (dict). Returns dict delta -> list of (mon, vec dict)."""
    S4c = alg.reduce_poly(S)
    out = {}
    # nested DP over exponents with chains of mulx
    cache = {}
    for a1 in range(alg.m):
        t1 = S4c if a1 == 0 else alg.mulx(t1, 0)
        t2 = t1
        for a2 in range(alg.m):
            if a2: t2 = alg.mulx(t2, 1)
            t3 = t2
            for a3 in range(alg.m):
                if a3: t3 = alg.mulx(t3, 2)
                t4 = t3
                for a4 in range(3):
                    if a4: t4 = alg.mulx(t4, 3)
                    out.setdefault(a1+a2+a3+a4, []).append(((a1,a2,a3,a4), t4))
    return out
def ranks_py(batches, p):
    """cumulative ranks of dict-rows, batches grouped by degree (pure Python incremental elimination). Returns list of cumulative rank per batch"""
    piv = {}  # pivot col -> row dict (normalised, pivot 1), not fully reduced; reduce by repeated lookup
    ranks = []; r = 0
    for B in batches:
        for row in B:
            row = dict(row)
            while row:
                c = min(row)
                if c in piv:
                    f = row[c]
                    for k, v in piv[c].items():
                        nv = (row.get(k, 0) - f*v) % p
                        if nv: row[k] = nv
                        else: row.pop(k, None)
                else:
                    inv = pow(row[c], -1, p)
                    piv[c] = {k: v*inv % p for k, v in row.items()}; r += 1; break
        ranks.append(r)
    return ranks
