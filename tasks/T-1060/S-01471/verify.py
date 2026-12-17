"""T-1060 verifier: (1) adjugate identity of Theorem A on random exact examples, (2) relation-search self-test,
(3) measured height growth of xedni images, (4) mini census over Q, (5) mod-p relation-lattice minima. Stdlib only."""
import json, random, statistics as st, time, itertools, sys
from fractions import Fraction as Fr
from math import gcd, sqrt
from xedni import lift_points, lift_xedni_info
from lift_verify import CURVES, certify, mul
from census import eadd, emul, eneg, relation
T0 = time.time()
HERMITE = {1: 1.0, 2: 4 / 3 ** 0.5 * 0.5 * 2 / 2 if False else (4 / 3) ** 0.5, 3: 2 ** (1 / 3), 4: 2 ** 0.5, 5: 8 ** 0.2, 6: (64 / 3) ** (1 / 6), 7: 64 ** (1 / 7), 8: 2.0}

def det(M):
    M = [[Fr(x) for x in r] for r in M]; n = len(M); d = Fr(1)
    for c in range(n):
        p = next((r for r in range(c, n) if M[r][c] != 0), None)
        if p is None: return Fr(0)
        if p != c: M[c], M[p] = M[p], M[c]; d = -d
        d *= M[c][c]
        for r in range(c + 1, n):
            f = M[r][c] / M[c][c]
            M[r] = [a - f * b for a, b in zip(M[r], M[c])]
    return d

def minor(M, i):
    return det([[M[r][c] for c in range(len(M)) if c != i] for r in range(len(M)) if r != i])

def theorem_a_check(rnd, trials=60):
    """G = W G' W^T (rank s-1 PSD, kernel Z c); verify adj(G)_ii = Reg(M) c_i^2 with Reg(M) = det(Gram of image lattice)."""
    ok = True
    for _ in range(trials):
        s = rnd.randint(2, 6); n = s - 1
        Z = [[rnd.randint(-3, 3) for _ in range(n)] for _ in range(n)]
        Gp = [[sum(Z[k][i] * Z[k][j] for k in range(n)) + (1 if i == j else 0) for j in range(n)] for i in range(n)]  # pos def, integer
        W = [[rnd.randint(-4, 4) for _ in range(n)] for _ in range(s)]          # s x n: phi(e_i) = row i
        G = [[sum(W[i][a] * Gp[a][b] * W[j][b] for a in range(n) for b in range(n)) for j in range(s)] for i in range(s)]
        # kernel of phi: integer c with c^T W = 0 ; rank of W must be n
        # image lattice M = row span of W (index d in Z^n via Smith: d = gcd of n x n minors)
        minors = [det([W[r] for r in rows]) for rows in itertools.combinations(range(s), n)]
        if all(m == 0 for m in minors): continue
        d = 0
        for m in minors: d = gcd(d, int(m))
        # kernel generator by Cramer: c_i = (-1)^i * minor deleting row i, divided by gcd (primitive)
        c = [int((-1) ** i * det([W[r] for r in range(s) if r != i])) for i in range(s)]
        g = 0
        for x in c: g = gcd(g, x)
        c = [x // g for x in c]
        reg = det(Gp) * d * d
        for i in range(s):
            if minor(G, i) != reg * c[i] ** 2: ok = False
    return ok

def relation_selftest():
    A, B = Fr(0), Fr(-2)   # y^2 = x^3 - 2, P = (3, 5)
    P = (Fr(3), Fr(5)); P2 = emul(2, P, A); P3 = emul(3, P, A)
    c = relation([P, P2, P3], A, 3)
    return c is not None and sum(ci * k for ci, k in zip(c, (1, 2, 3))) == 0

def hbits(f): return max(abs(f.numerator), f.denominator).bit_length()

def lam1_modp(p, A, B, pts, Kmax=400):
    """sup-norm shortest nonzero c with sum c_i P_i = O in E~(F_p) (pts reduced mod p); meet in the middle"""
    Ap = A % p
    def padd(P, Q):
        if P is None: return Q
        if Q is None: return P
        if P[0] == Q[0]:
            if (P[1] + Q[1]) % p == 0: return None
            l = (3 * P[0] * P[0] + Ap) * pow(2 * P[1], -1, p) % p
        else: l = (Q[1] - P[1]) * pow(Q[0] - P[0], -1, p) % p
        x = (l * l - P[0] - Q[0]) % p
        return (x, (l * (P[0] - x) - P[1]) % p)
    def pneg(P): return None if P is None else (P[0], (-P[1]) % p)
    def pmul(k, P):
        if k < 0: return pmul(-k, pneg(P))
        R = None
        while k:
            if k & 1: R = padd(R, P)
            P = padd(P, P); k >>= 1
        return R
    s = len(pts); h = s // 2
    for K in range(1, Kmax + 1):
        mult = [[pmul(c, P) for c in range(-K, K + 1)] for P in pts]
        left = {}
        for cs in itertools.product(range(-K, K + 1), repeat=h):
            R = None
            for i, c in enumerate(cs): R = padd(R, mult[i][c + K])
            left.setdefault(R, []).append(cs)
        for cs in itertools.product(range(-K, K + 1), repeat=s - h):
            R = None
            for i, c in enumerate(cs): R = padd(R, mult[h + i][c + K])
            for cl in left.get(pneg(R), []):
                c = tuple(cl) + tuple(cs)
                if any(c): return K
    return None

def main():
    rnd = random.Random(1060); out = {}
    out["theorem_a_identity"] = theorem_a_check(rnd)
    out["relation_selftest"] = relation_selftest()
    # (3) heights and height ratio, 3 trials per cell
    alpha = {}; ratio = {}
    for s in range(2, 10):
        xs = []; rs = []
        for (p, a, b, r) in CURVES[::2]:
            P = certify(p, a, b, r)
            for _ in range(3):
                ks = rnd.sample(range(1, r), s)
                L = lift_points((p, a, b), [mul(k, P, a, p) for k in ks], seed=rnd.randrange(10 ** 9))
                res = lift_xedni_info((p, a, b), L, seed=rnd.randrange(10 ** 9))
                hs = [hbits(im[0]) for im in res["images"] if im]
                xs.append((p.bit_length(), st.mean(hs))); rs.append(max(hs) / max(1, min(hs)))
        n = len(xs); mx = sum(x for x, _ in xs) / n; my = sum(y for _, y in xs) / n
        alpha[s] = round(sum((x - mx) * (y - my) for x, y in xs) / sum((x - mx) ** 2 for x, _ in xs), 2)
        ratio[s] = [round(st.mean(rs), 2), round(max(rs), 2)]
    out["alpha_slope_log2x_per_log2p"] = alpha; out["height_ratio_mean_max"] = ratio
    # (4) mini census, B = 4, and (5) lambda_1 mod p
    hits = 0; ntr = 0; lam = {}
    for (p, a, b, r) in (CURVES[0], CURVES[3], CURVES[6]):
        P = certify(p, a, b, r)
        for s in (2, 3):
            vals = []
            for _ in range(6):
                ks = rnd.sample(range(1, r), s + 1)
                L = lift_points((p, a, b), [mul(k, P, a, p) for k in ks], seed=rnd.randrange(10 ** 9))
                res = lift_xedni_info((p, a, b), L, seed=rnd.randrange(10 ** 9))
                imgs = [im for im in res["images"] if im][:s]
                ntr += 1
                if relation(imgs, res["A"], 4): hits += 1
                red = []
                for im in imgs:
                    red.append((im[0].numerator * pow(im[0].denominator, -1, p) % p, im[1].numerator * pow(im[1].denominator, -1, p) % p))
                A_p = res["A"].numerator * pow(res["A"].denominator, -1, p) % p
                k1 = lam1_modp(p, A_p, None, red)
                vals.append(k1 / p ** (1 / s))
            lam[f"p={p},s={s}"] = [round(min(vals), 2), round(st.mean(vals), 2)]
    out["census_trials"] = ntr; out["census_hits_B4"] = hits
    out["lambda1_over_p^(1/s)_min_mean"] = lam
    out["seconds"] = round(time.time() - T0, 1)
    out["ok"] = bool(out["theorem_a_identity"] and out["relation_selftest"] and hits == 0 and out["seconds"] < 60)
    print(json.dumps(out, sort_keys=True))
if __name__ == "__main__": main()
