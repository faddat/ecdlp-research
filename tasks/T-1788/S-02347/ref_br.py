#!/usr/bin/env python3
"""Independent reference for br.c: same algorithm, different code.  Plain Python integers,
a dict for the distinguished-point table, list arithmetic for the RREF.  Used only to check
the C engine field by field on small cases."""

M64 = (1 << 64) - 1

def splitmix(z):
    z = (z + 0x9E3779B97F4A7C15) & M64
    z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & M64
    z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & M64
    return z ^ (z >> 31)

class RNG:
    def __init__(self, s): self.s = s & M64
    def next(self):
        self.s = (self.s * 6364136223846793005 + 1442695040888963407) & M64
        return splitmix(self.s)

def run(p, a, b, r, Px, Py, m, J, DB, variant, seed, maxadds, targets):
    def add(P, Q):
        if P is None: return Q
        if Q is None: return P
        x1, y1 = P; x2, y2 = Q
        if x1 == x2:
            if (y1 + y2) % p == 0: return None
            lam = (3 * x1 * x1 + a) % p * pow(2 * y1 % p, -1, p) % p
        else:
            lam = (y2 - y1) * pow((x2 - x1) % p, -1, p) % p
        x3 = (lam * lam - x1 - x2) % p
        return (x3, (lam * (x1 - x3) - y1) % p)

    def mul(k, P):
        R = None; Q = P
        while k:
            if k & 1: R = add(R, Q)
            Q = add(Q, Q); k >>= 1
        return R

    G = (Px, Py)
    g = RNG(seed)
    jc = []; jd = []
    for _ in range(J):
        jc.append(g.next() % r)
        jd.append([g.next() % r for _ in range(m)])
    jp = []
    for i in range(J):
        s = mul(jc[i] if jc[i] else 1, G)
        if variant == 2:
            for t in range(m):
                if jd[i][t]: s = add(s, mul(jd[i][t], targets[t]))
        jp.append(s)

    n = 2 * m
    W = [None] * n; wa = [0] * n; wb = [[0] * m for _ in range(n)]
    wt = [0] * n; wk = [0] * n

    def spawn(w):
        wa[w] = g.next() % r
        s = mul(wa[w] if wa[w] else 1, G)
        if wa[w] == 0: wa[w] = 1
        for t in range(m): wb[w][t] = 0
        if wk[w] == 1:
            s = add(s, targets[wt[w]]); wb[w][wt[w]] = 1
        W[w] = s

    for t in range(m):
        for k in range(2):
            w = 2 * t + k; wt[w] = t; wk[w] = k
            spawn(w)

    table = {}
    rows = []; piv = []
    def relate(v, rhs):
        w = list(v) + [rhs % r]
        for i, pc in enumerate(piv):
            c = w[pc]
            if c:
                for j in range(m + 1): w[j] = (w[j] - c * rows[i][j]) % r
        lead = -1
        for j in range(m):
            if w[j]: lead = j; break
        if lead < 0: return False
        iv = pow(w[lead], -1, r)
        w = [x * iv % r for x in w]
        for i in range(len(rows)):
            c = rows[i][lead]
            if c:
                for j in range(m + 1): rows[i][j] = (rows[i][j] - c * w[j]) % r
        rows.append(w); piv.append(lead)
        return True

    mask = (1 << DB) - 1
    adds = rels = useless = hits = restarts = 0
    pend = set()
    while adds < maxadds and len(rows) < m:
        idx = []
        for w in range(n):
            x, y = W[w] if W[w] is not None else (0, 0)
            idx.append(splitmix((x ^ (y << 1)) & M64) % J)
        for w in range(n):
            W[w] = add(W[w], jp[idx[w]])
            wa[w] = (wa[w] + jc[idx[w]]) % r
            if variant == 2:
                for t in range(m): wb[w][t] = (wb[w][t] + jd[idx[w]][t]) % r
            adds += 1
            if W[w] is not None and (W[w][0] & mask) == 0:
                key = W[w]
                if key in table:
                    hits += 1
                    sa, sb, sw = table[key]
                    v = [(wb[w][t] - sb[t]) % r for t in range(m)]
                    rels += 1
                    if not relate(v, (sa - wa[w]) % r): useless += 1
                    if variant != 0:
                        pend.add(w); pend.add(sw)
                else:
                    table[key] = (wa[w], list(wb[w]), w)
            if len(rows) >= m: break
        for u in sorted(pend):
            spawn(u); restarts += 1
        pend.clear()

    sol = [0] * m
    solved = 0
    if len(rows) == m:
        solved = 1
        for i, pc in enumerate(piv): sol[pc] = rows[i][m]
    return [solved, adds, rels, useless, len(rows), len(table), hits, restarts] + sol
