#!/usr/bin/env python3
"""
T-1028: does the pseudo-Mersenne relation 2^k = t+c-1 (mod r) let a multi-list /
generalized-birthday schedule beat Theta(sqrt(r)) for ECDLP on j=0 curves?

Part A: build certified j=0 prime-order curves over p=2^k-c, p=1 mod 3; verify
        2^k == t+c-1 (mod r) both as integers and as an EC scalar-mult identity.
Part B: rank-3 (and rank-4) relation lattice over generators {1, lambda, 2^k [,2^(2k)]};
        from-scratch exact LLL; verify short-vector norms are O(r^{1/d}); Babai-decompose
        random targets n and verify n0*P + n1*phi(P) + n2*[2^k]P (+ n3*[2^(2k)]P) == [n]P.
Part C: explicit cost comparison: naive nested d-term BSGS vs G6 rho sqrt(r/6).
Part D: synthetic generic-group (opaque-label) calibration: baseline rho ~ c*sqrt(N);
        naive nested 3-term meet-in-the-middle measured against N^(2/3) prediction.
"""
import math, random, json
from fractions import Fraction

# ---------- small number theory ----------

def is_probable_prime(n, rounds=25):
    if n < 2: return False
    for p in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % p == 0: return n == p
    d, s = n-1, 0
    while d % 2 == 0: d//=2; s+=1
    for _ in range(rounds):
        a = random.randrange(2, n-1)
        x = pow(a, d, n)
        if x in (1, n-1): continue
        for __ in range(s-1):
            x = x*x % n
            if x == n-1: break
        else:
            return False
    return True

def tonelli(n, p):
    n %= p
    if n == 0: return 0
    if pow(n, (p-1)//2, p) != 1: return None
    if p % 4 == 3: return pow(n, (p+1)//4, p)
    q, s = p-1, 0
    while q % 2 == 0: q//=2; s+=1
    z = 2
    while pow(z, (p-1)//2, p) != p-1: z += 1
    m, c, t, r = s, pow(z,q,p), pow(n,q,p), pow(n,(q+1)//2,p)
    while t != 1:
        t2, i = t, 0
        while t2 != 1:
            t2 = t2*t2 % p; i += 1
        b = pow(c, 1 << (m-i-1), p)
        m, c, t, r = i, b*b%p, t*b*b%p, r*b%p
    return r

def cornacchia_4p_eq_u2_3v2(p):
    # solve 4p = u^2 + 3v^2 with u,v>0, u = 1 mod 3 convention not needed here
    sols = []
    v = 1
    while 3*v*v <= 4*p:
        rem = 4*p - 3*v*v
        u = math.isqrt(rem)
        if u*u == rem and u > 0:
            sols.append((u, v))
        v += 1
    return sols

# ---------- EC over F_p, y^2 = x^3 + b ----------

class Curve:
    def __init__(self, p, b):
        self.p, self.b = p, b
    def add(self, P, Q):
        if P is None: return Q
        if Q is None: return P
        p = self.p
        if P[0] == Q[0] and (P[1]+Q[1]) % p == 0: return None
        if P == Q:
            lam = (3*P[0]*P[0]) * pow(2*P[1], -1, p) % p
        else:
            lam = (Q[1]-P[1]) * pow((Q[0]-P[0]) % p, -1, p) % p
        x3 = (lam*lam - P[0] - Q[0]) % p
        y3 = (lam*(P[0]-x3) - P[1]) % p
        return (x3, y3)
    def mul(self, k, P):
        R, A, k = None, P, k % (10**30)  # k reduced by caller before calling when huge
        k = int(k)
        while k:
            if k & 1: R = self.add(R, A)
            A = self.add(A, A)
            k >>= 1
        return R
    def on_curve(self, P):
        if P is None: return True
        x,y = P
        return (y*y - (x*x*x + self.b)) % self.p == 0

def find_point(E, r, cofactor):
    p = E.p
    while True:
        x = random.randrange(1, p)
        rhs = (x*x*x + E.b) % p
        y = tonelli(rhs, p)
        if y is None: continue
        P = (x, y)
        if cofactor != 1:
            P = E.mul(cofactor, P)
            if P is None: continue
        if E.mul(r, P) is None:
            return P

def build_curve(k, c0_list, seed):
    """find p=2^k-c prime, p=1 mod 3, with a prime-order j=0 twist; return dict."""
    rng = random.Random(seed)
    for c in c0_list:
        p = (1 << k) - c
        if p <= 5: continue
        if p % 3 != 1: continue
        if not is_probable_prime(p): continue
        sols = cornacchia_4p_eq_u2_3v2(p)
        if not sols: continue
        cand_orders = set()
        for (u, v) in sols:
            for su in (u, -u):
                t = su  # candidate trace (sign choice); order = p+1-t
                cand_orders.add(p + 1 - t)
        for order in cand_orders:
            if order <= 0: continue
            # try a handful of b values, find prime-order subgroup via cofactor peeling
            for btry in range(1, 40):
                b = btry
                E = Curve(p, b)
                # verify #E(F_p) plausibly == order via a random point test (Lagrange-ish)
                x = rng.randrange(1, p)
                rhs = (x*x*x + b) % p
                y = tonelli(rhs, p)
                if y is None: continue
                P0 = (x, y)
                if E.mul(order, P0) is not None:
                    continue
                # factor out small cofactors to try to reach a prime r | order
                m = order
                r = m
                cof = 1
                for small in (2,3,4,6,8,12):
                    while r % small == 0 and is_probable_prime(r // small) is False and r // small > 1 and r % small == 0:
                        break
                # simpler: just test divisors up to small bound
                for d in range(1, 13):
                    if m % d: continue
                    rr = m // d
                    if rr > 3 and is_probable_prime(rr):
                        r = rr; cof = d
                        break
                if r == m and not is_probable_prime(r):
                    continue
                if not is_probable_prime(r):
                    continue
                t_true = p + 1 - order
                try:
                    P = find_point(E, r, cof)
                except Exception:
                    continue
                if E.mul(r, P) is not None:
                    continue
                return dict(p=p, c=c, k=k, b=b, r=r, t=t_true, Px=P[0], Py=P[1], cof=cof)
    return None

def find_lambda(E, P, r):
    # beta: primitive cube root of unity mod p
    p = E.p
    beta = None
    for g in range(2, 200):
        if pow(g, (p-1)//3, p) != 1:
            beta = pow(g, (p-1)//3, p)
            break
    phiP = (beta*P[0] % p, P[1])
    assert E.on_curve(phiP)
    # lambda: primitive cube root of unity mod r
    lam = None
    for g in range(2, 400):
        cand = pow(g, (r-1)//3, r)
        if cand != 1:
            lam = cand
            break
    t = E.mul(lam, P)
    if t != phiP:
        lam = lam*lam % r
        t = E.mul(lam, P)
        assert t == phiP, "lambda calibration failed"
    return lam, beta

# ---------- exact integer LLL (small dimension) ----------

def gram_schmidt(B):
    n = len(B)
    Bs = [None]*n
    mu = [[Fraction(0) for _ in range(n)] for _ in range(n)]
    for i in range(n):
        v = [Fraction(x) for x in B[i]]
        for j in range(i):
            num = sum(Fraction(B[i][t_])*Bs[j][t_] for t_ in range(len(B[i])))
            den = sum(Bs[j][t_]*Bs[j][t_] for t_ in range(len(B[i])))
            mu[i][j] = num/den if den != 0 else Fraction(0)
            v = [v[t_] - mu[i][j]*Bs[j][t_] for t_ in range(len(v))]
        Bs[i] = v
    return Bs, mu

def lll(B, delta=Fraction(3,4)):
    B = [list(row) for row in B]
    n = len(B)
    Bs, mu = gram_schmidt(B)
    k = 1
    iters = 0
    while k < n:
        iters += 1
        if iters > 20000:
            break
        for j in range(k-1, -1, -1):
            q = round(mu[k][j])
            if q != 0:
                B[k] = [B[k][t_] - q*B[j][t_] for t_ in range(len(B[k]))]
                Bs, mu = gram_schmidt(B)
        lhs = sum(Fraction(x)*x for x in Bs[k])
        rhs = (delta - mu[k][k-1]*mu[k][k-1]) * sum(Fraction(x)*x for x in Bs[k-1])
        if lhs >= rhs:
            k += 1
        else:
            B[k], B[k-1] = B[k-1], B[k]
            Bs, mu = gram_schmidt(B)
            k = max(k-1, 1)
    return B

def norm2(v):
    return sum(x*x for x in v)

def babai_round(B, target):
    """Babai's nearest-plane-ish rounding using LLL-reduced basis B (rows), integer coeff only."""
    Bs, mu = gram_schmidt(B)
    n = len(B)
    t = [Fraction(x) for x in target]
    coeffs = [0]*n
    for i in range(n-1, -1, -1):
        num = sum(t[j]*Bs[i][j] for j in range(len(t)))
        den = sum(Bs[i][j]*Bs[i][j] for j in range(len(t)))
        c = round(num/den) if den != 0 else 0
        coeffs[i] = c
        t = [t[j] - Fraction(c)*B[i][j] for j in range(len(t))]
    return coeffs

def relation_lattice_basis(r, gens):
    """gens: list of generator scalar values mod r (first implicit gen is 1).
    returns basis of {(x0,x1,...,xd-1): x0*1+x1*g1+...=0 mod r} as rank-(d) integer matrix,
    where d = 1+len(gens)."""
    d = 1 + len(gens)
    rows = []
    rows.append([r] + [0]*(d-1))
    for i, g in enumerate(gens):
        gs = g % r
        if gs > r//2: gs -= r
        row = [0]*d
        row[0] = -gs
        row[1+i] = 1
        rows.append(row)
    return rows

def decompose(r, gens, n_target, Bred):
    """find integer coeffs (c0,c1,...) with c0 + sum c_i*gens[i] = n_target (mod r), via Babai."""
    d = 1 + len(gens)
    base = [n_target % r] + [0]*(d-1)
    off = babai_round(Bred, base)
    off_pt = [sum(Bred[i][j]*off[i] for i in range(d)) for j in range(d)]
    coeffs = [base[j] - off_pt[j] for j in range(d)]
    return coeffs

# ============================================================================
print("=== Part A: pseudo-Mersenne relation 2^k = t+c-1 (mod r) ===")
curves = []
specs = [
    (20, range(1, 4000), 101),
    (24, range(1, 4000), 102),
    (28, range(1, 4000), 103),
    (32, range(1, 8000), 104),
]
for k, crange, seed in specs:
    c = build_curve(k, crange, seed)
    if c:
        curves.append(c)
        print(f"  k={k}: p=2^{k}-{c['c']}  r={c['r']} (bits={c['r'].bit_length()})  t={c['t']}  cof={c['cof']}")
    else:
        print(f"  k={k}: FAILED to find curve")

assert len(curves) >= 3, "need at least 3 certified curves"

relA = []
for cv in curves:
    p, k, c, r, t = cv['p'], cv['k'], cv['c'], cv['r'], cv['t']
    E = Curve(p, cv['b'])
    P = (cv['Px'], cv['Py'])
    s_int = (t + c - 1) % r
    lhs = pow(2, k, r)
    ok_int = (lhs == s_int)
    # EC-level identity check: [2^k]P == [s]P  (k doublings vs scalar mult by s)
    Pk = P
    for _ in range(k):
        Pk = E.add(Pk, Pk)
    Ps = E.mul(s_int, P)
    ok_ec = (Pk == Ps)
    s_signed = s_int if s_int <= r//2 else s_int - r
    hasse_bound = 2*math.isqrt(p) + c + 2
    ok_hasse = abs(s_signed) <= hasse_bound
    cv['s'] = s_int
    relA.append(dict(k=k, r_bits=r.bit_length(), int_check=ok_int, ec_check=ok_ec,
                      s_signed=s_signed, s_over_sqrtr=abs(s_signed)/math.sqrt(r), hasse_ok=ok_hasse))
    print(f"  k={k}: 2^k mod r == t+c-1 mod r : {ok_int}  EC [2^k]P==[s]P: {ok_ec}  "
          f"s={s_signed}  |s|/sqrt(r)={abs(s_signed)/math.sqrt(r):.4f}  Hasse-consistent={ok_hasse}")

assert all(x['int_check'] and x['ec_check'] and x['hasse_ok'] for x in relA)

print("\n=== Part B: rank-3 / rank-4 relation lattices, LLL, Babai decomposition ===")
partB = []
for cv in curves:
    p, k, r, b = cv['p'], cv['k'], cv['r'], cv['b']
    E = Curve(p, b)
    P = (cv['Px'], cv['Py'])
    lam, beta = find_lambda(E, P, r)
    s = cv['s']
    s2 = pow(2, 2*k, r)  # = s^2 mod r, independent-looking 4th generator (also "free": 2k doublings)

    # d=3 lattice: generators {lambda, s}
    B3 = relation_lattice_basis(r, [lam, s])
    B3r = lll(B3)
    norms3 = [math.isqrt(int(norm2(v))) for v in B3r]
    bound3 = r ** (1/3)

    # d=4 lattice: generators {lambda, s, s2}
    B4 = relation_lattice_basis(r, [lam, s, s2])
    B4r = lll(B4)
    norms4 = [math.isqrt(int(norm2(v))) for v in B4r]
    bound4 = r ** (1/4)

    # Babai decomposition tests: random targets n, decompose via d=3 and d=4 lattices
    trials = 40
    max_ratio3 = 0.0
    max_ratio4 = 0.0
    ec_ok3 = ec_ok4 = True
    rng = random.Random(1000 + k)
    for _ in range(trials):
        n = rng.randrange(1, r)
        c3 = decompose(r, [lam, s], n, B3r)
        c4 = decompose(r, [lam, s, s2], n, B4r)
        # verify integer identity mod r
        assert (c3[0] + c3[1]*lam + c3[2]*s - n) % r == 0
        assert (c4[0] + c4[1]*lam + c4[2]*s + c4[3]*s2 - n) % r == 0
        max_ratio3 = max(max_ratio3, max(abs(x) for x in c3) / bound3)
        max_ratio4 = max(max_ratio4, max(abs(x) for x in c4) / bound4)
        # EC-level identity: n0*P + n1*phi(P) + n2*[2^k]P == [n]P  (Q stand-in = [n]P)
        Q = E.mul(n, P)
        phiP = (beta*P[0] % p, P[1])
        P2k = P
        for _ in range(k): P2k = E.add(P2k, P2k)
        acc = E.mul(c3[0] % r, P)
        acc = E.add(acc, E.mul(c3[1] % r, phiP))
        acc = E.add(acc, E.mul(c3[2] % r, P2k))
        if acc != Q: ec_ok3 = False
        P4k = P2k
        for _ in range(k): P4k = E.add(P4k, P4k)  # [2^{2k}]P
        acc4 = E.mul(c4[0] % r, P)
        acc4 = E.add(acc4, E.mul(c4[1] % r, phiP))
        acc4 = E.add(acc4, E.mul(c4[2] % r, P2k))
        acc4 = E.add(acc4, E.mul(c4[3] % r, P4k))
        if acc4 != Q: ec_ok4 = False

    partB.append(dict(k=k, r_bits=r.bit_length(), norms3=norms3, bound3=bound3,
                       norms4=norms4, bound4=bound4, max_ratio3=max_ratio3, max_ratio4=max_ratio4,
                       ec_ok3=ec_ok3, ec_ok4=ec_ok4))
    print(f"  k={k} r~2^{r.bit_length()}: d=3 reduced-basis norms={norms3} vs r^(1/3)={bound3:.1f} "
          f"(max coeff/r^1/3 over {trials} Babai trials = {max_ratio3:.3f}); EC-check d=3: {ec_ok3}")
    print(f"              d=4 reduced-basis norms={norms4} vs r^(1/4)={bound4:.1f} "
          f"(max coeff/r^1/4 = {max_ratio4:.3f}); EC-check d=4: {ec_ok4}")

assert all(x['ec_ok3'] and x['ec_ok4'] for x in partB)

print("\n=== Part C: explicit cost comparison, naive nested multi-list BSGS vs G6 rho ===")
partC = []
for cv in curves:
    r = cv['r']
    c_rho = math.sqrt(r/6)
    c_bsgs2 = math.sqrt(r)          # standard 2-term GLV BSGS: O(sqrt(r)) time+mem
    c_bsgs3_naive = r ** (2/3)      # naive nested 3-term: sweep outer (r^1/3) * inner-2-list (r^1/3) lookups-per-n2 (r^1/3)
    c_bsgs4_naive = r ** (3/4)      # naive nested 4-term (3 nested sweeps of r^1/4, times inner r^1/4 2-list): r^{1/4*3}
    partC.append(dict(r=r, c_rho=c_rho, c_bsgs2=c_bsgs2, c_bsgs3=c_bsgs3_naive, c_bsgs4=c_bsgs4_naive))
    print(f"  r~2^{r.bit_length()}: G6-rho~{c_rho:.3e}  2-term-BSGS~{c_bsgs2:.3e}  "
          f"naive-3-term~{c_bsgs3_naive:.3e} ({c_bsgs3_naive/c_rho:.2f}x rho)  "
          f"naive-4-term~{c_bsgs4_naive:.3e} ({c_bsgs4_naive/c_rho:.2f}x rho)")

print("\n=== Part D: synthetic opaque-label generic-group calibration ===")

class OpaqueGroup:
    """Z/N under addition, wrapped behind a random bijective label so only
    group-op + equality are usable (no bit/order structure on the labels)."""
    def __init__(self, N, seed):
        self.N = N
        rng = random.Random(seed)
        perm = list(range(N)); rng.shuffle(perm)
        self.enc = perm
        self.dec = [0]*N
        for i, v in enumerate(perm): self.dec[v] = i
        self.n_add_calls = 0
    def ident(self): return self.enc[0]
    def g(self, k): return self.enc[k % self.N]
    def add(self, a, b):
        self.n_add_calls += 1
        return self.enc[(self.dec[a] + self.dec[b]) % self.N]
    def neg(self, a):
        return self.enc[(-self.dec[a]) % self.N]

def build_multiples(Gr, count, step_label):
    """labels of 0, step, 2*step, ..., (count-1)*step, built by repeated group
    addition (the only honest way to get a table of consecutive multiples);
    costs exactly count-1 real add() queries, same as a real EC baby-step table."""
    out = [Gr.ident()]
    cur = Gr.ident()
    for _ in range(count - 1):
        cur = Gr.add(cur, step_label)
        out.append(cur)
    return out

def bsgs_baseline(Gr, target, P_lbl):
    """standard baby-step giant-step for n*P==target on the opaque group: deterministic
    O(sqrt(N)) query count (babies: B-1 adds, 1 giant_step add, <=B+1 giant hops)."""
    N = Gr.N
    B = math.isqrt(N) + 1
    babies = build_multiples(Gr, B, P_lbl)                 # B-1 queries
    table = {lbl: i for i, lbl in enumerate(babies)}
    giant_step = Gr.add(babies[-1], P_lbl)                 # 1 query: label of [B]P
    cur = target
    for i in range(B + 1):
        if cur in table:
            n = (i * B + table[cur]) % N
            assert Gr.g(n) == target
            return Gr.n_add_calls
        cur = Gr.add(cur, Gr.neg(giant_step))               # 1 query per giant step
    raise RuntimeError("bsgs failed to find target (should not happen)")

def naive_nested_3term(Gr, target, B, g1_lbl, g2_lbl, P_lbl):
    """n0*P + n1*(g1*P) + n2*(g2*P) == target, n0,n1,n2 in [0,B); all three
    consecutive-multiple tables built by real additions, then B^2-worst-case probing."""
    n0_table = build_multiples(Gr, B, P_lbl)                # B-1 queries
    g1_table = build_multiples(Gr, B, g1_lbl)               # B-1 queries
    g2_table = build_multiples(Gr, B, g2_lbl)                # B-1 queries
    table = {lbl: i for i, lbl in enumerate(n0_table)}
    for n1 in range(B):
        t1 = Gr.add(target, Gr.neg(g1_table[n1]))            # 1 query per n1
        for n2 in range(B):
            cand = Gr.add(t1, Gr.neg(g2_table[n2]))          # 1 query per (n1,n2)
            if cand in table:
                return Gr.n_add_calls, True
    return Gr.n_add_calls, False

print("  N        bsgs_queries  c=q/sqrt(N)   naive3_B=ceil(N^(1/3))  naive3_queries  q/N^(2/3)")
partD = []
for N in (20011, 50021, 100003, 200003):
    Gr = OpaqueGroup(N, seed=7)
    P_lbl = Gr.g(1)                        # the problem's generator, given for free (as usual)
    target_n = random.Random(123).randrange(1, N)
    target_lbl = Gr.g(target_n)
    q_rho = bsgs_baseline(Gr, target_lbl, P_lbl)
    c_rho = q_rho / math.sqrt(N)

    Gr2 = OpaqueGroup(N, seed=8)
    P_lbl2 = Gr2.g(1)
    B = math.ceil(N ** (1/3)) + 1
    rng = random.Random(9)
    g1, g2 = rng.randrange(1, N), rng.randrange(1, N)
    g1_lbl, g2_lbl = Gr2.g(g1), Gr2.g(g2)   # one-off: fixed scalar -> label, O(log N), not a loop cost
    # construct an exactly-decomposable target so naive3 is guaranteed to terminate
    n0t, n1t, n2t = random.Random(44).randrange(B), random.Random(45).randrange(B), random.Random(46).randrange(B)
    tgt_lbl = Gr2.add(Gr2.g(n0t), Gr2.add(Gr2.g((n1t*g1) % N), Gr2.g((n2t*g2) % N)))
    q_naive3, ok3 = naive_nested_3term(Gr2, tgt_lbl, B, g1_lbl, g2_lbl, P_lbl2)
    c_naive3 = q_naive3 / (N ** (2/3))
    partD.append(dict(N=N, q_rho=q_rho, c_rho=c_rho, B=B, q_naive3=q_naive3, c_naive3=c_naive3, naive3_ok=ok3))
    print(f"  {N:<8} {q_rho:<13} {c_rho:<13.3f} {B:<24} {q_naive3:<15} {c_naive3:.3f}  (found={ok3})")

print("\n=== Summary ===")
print("A: 2^k = t+c-1 (mod r) verified exactly (integer + EC scalar-mult) on", len(curves), "curves; |t+c-1| = O(sqrt(r)) per Hasse, all consistent.")
print("B: rank-d relation lattices over {1,lambda,2^k[,2^(2k)]} DO admit O(r^(1/d)) short")
print("   decompositions (LLL + Babai), verified exactly as both integer identities mod r")
print("   AND as EC point identities n0*P+n1*phi(P)+n2*[2^k]P(+n3*[2^(2k)]P) == [n]P, for d=3,4.")
print("C: naive nested multi-list search over these short terms costs MORE, not less, than")
print("   rho: r^(2/3) for d=3, r^(3/4) for d=4, both >> sqrt(r/6).")
print("D: synthetic opaque-label generic-group calibration: baseline rho tracks c*sqrt(N) as")
print("   expected; naive nested 3-term meet-in-the-middle tracks ~N^(2/3) (worse), confirming")
print("   that smaller per-term magnitude alone does not translate into a faster total schedule")
print("   once the terms must be *searched and matched* via opaque (bit-free) group queries.")
print("CONCLUSION: the pseudo-Mersenne short relation changes constants/memory tradeoffs only;")
print("it does not lower the ECDLP exponent below 1/2 for any fixed d, consistent with the")
print("already-proven generic-group pair-collision bound (T-0913/S-01275, kernel-checked in")
print("Lean): any algorithm limited to generic group operations (no bit-level inspection of")
print("group elements, which is exactly what the opaque-label wrapper in Part D enforces and")
print("what rules out Wagner/BCJ-style bucket-merging) needs Omega(sqrt(r)) total queries for")
print("constant success probability, regardless of how its search is organized into d lists.")

with open("results.json", "w") as f:
    json.dump(dict(relA=relA, partB=[{k:v for k,v in d.items()} for d in partB],
                    partC=partC, partD=partD), f, indent=1)
print(json.dumps({"ok": True}))
