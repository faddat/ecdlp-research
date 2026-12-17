import json, math, random, time
from fractions import Fraction

# ---------- exact LLL ----------
def lll(B, delta=Fraction(99, 100)):
    B = [list(map(int, b)) for b in B]; n = len(B)
    def dot(u, v): return sum(a * b for a, b in zip(u, v))
    def gs():
        Bs = []; mu = [[Fraction(0)] * n for _ in range(n)]
        for i in range(n):
            v = [Fraction(x) for x in B[i]]
            for j in range(i):
                mu[i][j] = dot(B[i], Bs[j]) / dot(Bs[j], Bs[j]); v = [a - mu[i][j] * b for a, b in zip(v, Bs[j])]
            Bs.append(v)
        return Bs, mu
    Bs, mu = gs(); k = 1
    while k < n:
        for j in range(k - 1, -1, -1):
            q = round(mu[k][j])
            if q:
                B[k] = [a - q * b for a, b in zip(B[k], B[j])]; Bs, mu = gs()
        if dot(Bs[k], Bs[k]) >= (delta - mu[k][k - 1] ** 2) * dot(Bs[k - 1], Bs[k - 1]): k += 1
        else:
            B[k], B[k - 1] = B[k - 1], B[k]; Bs, mu = gs(); k = max(k - 1, 1)
    return B

def relation_lattice(g, r):
    """basis of {x in Z^d : sum x_i g_i = 0 mod r}, g_0 = 1 (rows)"""
    d = len(g); rows = [[r] + [0] * (d - 1)]
    for i in range(1, d):
        row = [0] * d; row[0] = -g[i] % r; row[i] = 1; rows.append(row)
    return rows

def generators(c, d):
    r, lam, k, cc, p = c['r'], c['lam'], c['bits'], c['c'], c['p']
    s = pow(2, k, r)
    base = [1, lam % r, s]
    if d == 4: base.append(s * s % r)
    return base[:d] if d != 2 else [1, lam % r]

def box_radii(B):
    d = len(B)
    return [sum(abs(B[j][i]) for j in range(d)) // 2 for i in range(d)]

def babai_decomp(B, n, g, r):
    """short a with sum a_i g_i = n mod r"""
    d = len(B); x0 = [n] + [0] * (d - 1)
    # coordinates of x0 in basis B (exact rational solve via Fractions)
    M = [[Fraction(B[j][i]) for j in range(d)] + [Fraction(x0[i])] for i in range(d)]
    for c_ in range(d):
        piv = next(i for i in range(c_, d) if M[i][c_] != 0); M[c_], M[piv] = M[piv], M[c_]
        M[c_] = [v / M[c_][c_] for v in M[c_]]
        for i in range(d):
            if i != c_: M[i] = [a - M[i][c_] * b for a, b in zip(M[i], M[c_])]
    coef = [M[i][d] for i in range(d)]
    a = [x0[i] - sum(round(coef[j]) * B[j][i] for j in range(d)) for i in range(d)]
    assert sum(ai * gi for ai, gi in zip(a, g)) % r == n % r
    return a

# ---------- EC arithmetic (affine, j=0: y^2 = x^3 + b) ----------
def ec_add(P, Q, p):
    if P is None: return Q
    if Q is None: return P
    if P[0] == Q[0]:
        if (P[1] + Q[1]) % p == 0: return None
        l = 3 * P[0] * P[0] * pow(2 * P[1], -1, p) % p
    else: l = (Q[1] - P[1]) * pow(Q[0] - P[0], -1, p) % p
    x = (l * l - P[0] - Q[0]) % p; return (x, (l * (P[0] - x) - P[1]) % p)
def ec_mul(k, P, p):
    R = None
    if k < 0: P = (P[0], -P[1] % p); k = -k
    while k:
        if k & 1: R = ec_add(R, P, p)
        P = ec_add(P, P, p); k >>= 1
    return R

class Ctr:
    def __init__(self): self.ops = 0; self.mem = 0

def box_iter(G, R, p, ctr, start):
    """yield (point, coeff tuple) over the box prod [-R_i,R_i] for the group elements G (len m), 1 EC add per element"""
    m = len(G)
    if m == 1:
        pt = start
        for a in range(-R[0], R[0] + 1):
            yield pt, (a,)
            pt = ec_add(pt, G[0], p); ctr.ops += 1
        return
    # recursive: inner dimension 0 fastest
    def rec(level, base):
        if level == 0:
            pt = base
            for a in range(-R[0], R[0] + 1):
                yield pt, (a,)
                pt = ec_add(pt, G[0], p); ctr.ops += 1
        else:
            pt = base
            for a in range(-R[level], R[level] + 1):
                for q, co in rec(level - 1, pt): yield q, co + (a,)
                pt = ec_add(pt, G[level], p); ctr.ops += 1
    yield from rec(m - 1, start)

def corner(G, R, p, ctr):
    pt = None
    for gi, Ri in zip(G, R):
        pt = ec_add(pt, ec_mul(-Ri, gi, p), p); ctr.ops += 2 * max(1, Ri.bit_length())
    return pt

def mitm_solve(c, Q, split, g, Rr, ctr):
    """split: list of coordinate-index groups [left, right]; stores the smaller side (right) in a dict, scans the left side."""
    p = c['p']; P = tuple(c['P']); r = c['r']
    G = []
    for gi in g:
        G.append(ec_mul(gi, P, p)); ctr.ops += 2 * gi.bit_length()
    L, Rg = split
    GL = [G[i] for i in L]; RL = [Rr[i] for i in L]; GR = [G[i] for i in Rg]; RR = [Rr[i] for i in Rg]
    table = {}
    for pt, co in box_iter(GR, RR, p, ctr, corner(GR, RR, p, ctr)):
        table.setdefault(pt, []).append(co)
    ctr.mem = len(table)
    negQ = (Q[0], -Q[1] % p)
    start = ec_add(corner(GL, RL, p, ctr), negQ, p)   # corner(L) - Q
    # point = Q - (right part)  <=>  left part = Q - right => look up -(left - Q)
    for pt, co in box_iter(GL, RL, p, ctr, start):
        key = None if pt is None else (pt[0], -pt[1] % p)
        if key in table or (key is None and None in table):
            for cr in table[key]:
                a = [0] * len(g)
                for i, v in zip(L, co): a[i] = v
                for i, v in zip(Rg, cr): a[i] = v
                if sum(ai * gi for ai, gi in zip(a, g)) % r is not None:
                    n = sum(ai * gi for ai, gi in zip(a, g)) % r
                    if ec_mul(n, P, p) == Q: return n, a
    return None, None
