#!/usr/bin/env python3
"""T-0104 calibration benchmark: Pollard rho with distinguished points on
j=0 CM curves y^2=x^3+b, p=1 mod 3, prime order r. Folded (order-6
automorphism equivalence classes via true lower-x canonical rep with GLV
coefficient transport) vs unfolded. Deterministic seeds. Fresh code (g07)."""
import json, math, random, sys
from sympy import nextprime, factorint, sqrt_mod, isprime

def cornacchia_t(p):
    x = sqrt_mod(-3 % p, p)
    if x is None: return None
    x = int(x)
    r0, r1 = p, x
    while r1*r1 >= 4*p:
        r0, r1 = r1, r0 % r1
    for t in (r1, p-r1):
        s2 = 4*p - t*t
        if s2 >= 0 and s2 % 3 == 0:
            s = math.isqrt(s2//3)
            if s*s*3 == s2:
                return t
    return None

def add(P,Q,p):
    if P is None: return Q
    if Q is None: return P
    x1,y1=P; x2,y2=Q
    if x1==x2 and (y1+y2)%p==0: return None
    if x1==x2 and y1==y2:
        l=(3*x1*x1)*pow(2*y1,-1,p)%p
    else:
        l=(y2-y1)*pow(x2-x1,-1,p)%p
    x3=(l*l-x1-x2)%p
    return (x3,(l*(x1-x3)-y1)%p)

def mul(k,P,p):
    R=None; Q=P
    while k:
        if k&1: R=add(R,Q,p)
        Q=add(Q,Q,p); k>>=1
    return R

def find_instance(kbit, seed):
    """j=0 curve p=1 mod 3 with PRIME full order N=r (h=1)."""
    rnd = random.Random(seed)
    lo = 1 << (kbit-1)
    p = int(nextprime(lo + rnd.randrange(lo//4)))
    for _ in range(3000):
        if p % 3 == 1:
            t = cornacchia_t(p)
            if t is not None:
                N = p+1-t
                if isprime(N):
                    return p, N
        p = int(nextprime(p+1))
    return None

def setup_curve(p, r, seed):
    rnd = random.Random(seed ^ 0xBEEF)
    for _ in range(200):
        b = rnd.randrange(2, p)
        R = (rnd.randrange(p), rnd.randrange(1, p))
        if mul(r, R, p) is None:
            # generator of full group: find point with r*P = O and P != O
            for _ in range(50):
                P = (rnd.randrange(p), rnd.randrange(1, p))
                PP = mul(r, P, p)
                if PP is None and mul(2,P,p) is not None:
                    return b, P
    return None, None

def cube_root_nontrivial(p):
    for g in range(2, 100):
        b = pow(g, (p-1)//3, p)
        if b != 1:
            return b
    return None

def rho(Q, P, r, beta, lam, p, folded, theta_bits=None, maxsteps=4_000_000):
    if theta_bits is None:
        theta_bits = (max(4, r.bit_length()//2 - 7) if folded else max(6, r.bit_length()//2 - 3))
    nb = (p.bit_length()+7)//8
    rndj = random.Random(0xC0FFEE ^ r)
    JT = []
    for j in range(32):
        u = rndj.randrange(r); v = rndj.randrange(r)
        JT.append((u, v, add(mul(u, P, p), mul(v, Q, p), p)))
    def dist(X): return X[0] % (1 << theta_bits) == 0
    rnd = random.Random(20261219)
    table = {}
    steps = 0
    lam2 = (lam*lam) % r
    restarts = 0
    fruitless = 0
    def fresh_walk():
        a0, b0 = rnd.randrange(r), rnd.randrange(r)
        return add(mul(a0,P,p), mul(b0,Q,p), p), a0, b0
    X, a, b = fresh_walk()
    # Brent cycle detection (folded walks hit short fruitless cycles)
    tort, power, since = X, 1, 0
    def reset_cycle_state():
        nonlocal tort, power, since
        tort, power, since = X, 1, 0
    while steps < maxsteps:
        if fruitless >= 20:
            restarts += 1
            fruitless = 0
            X, a, b = fresh_walk()
            reset_cycle_state()
        if dist(X):
            key = X
            if key in table:
                a1,b1 = table[key]
                if (b - b1) % r != 0:
                    n = ((a1 - a) * pow((b - b1) % r, -1, r)) % r
                    return n, steps, restarts
                else:
                    fruitless += 1
                    del table[key]
            else:
                table[key] = (a, b)
        h = int.from_bytes(X[0].to_bytes(nb,'big'), 'big')
        j = (h >> 8) & 31
        u, v, Pt = JT[j]
        X = add(X, Pt, p); a = (a + u) % r; b = (b + v) % r
        steps += 1
        if folded:
            # canonical rep under <-1, phi, phi^2>, transport (a,b)
            best = None
            Xn = X
            for i in range(3):
                for s in (1, -1):
                    Xi = Xn if s == 1 else (Xn[0], (p - Xn[1]) % p)
                    if best is None or Xi < best[0]:
                        best = (Xi, i, s)
                Xn = ((beta * Xn[0]) % p, Xn[1])
            Xi, i, s = best
            m = pow(lam, i, r) if i else 1
            m = (m if s == 1 else (-m) % r)
            X, a, b = Xi, (m*a) % r, (m*b) % r
        # Brent cycle detection
        since += 1
        if X == tort:
            fruitless += 1
            X, a, b = fresh_walk()
            reset_cycle_state()
        elif power == since:
            tort = X
            since = 0
            power *= 2
    return None, steps, restarts

def run_trial(kbit, folded, seed):
    res = find_instance(kbit, seed)
    if res is None: return None
    p, r = res
    beta = cube_root_nontrivial(p)
    ls = sqrt_mod(-3 % r, r)
    if ls is None: return None
    b, P = setup_curve(p, r, seed)
    if P is None: return None
    # select the root of x^2+x+1=0 that phi actually realizes: phi(P)=[lam]P
    PhiP = ((beta*P[0]) % p, P[1])
    lam = None
    for cand in (int((ls - 1) * pow(2, -1, r) % r), int((-ls - 1) * pow(2, -1, r) % r)):
        if add(PhiP, mul((-cand) % r, P, p), p) is None:
            lam = cand % r
            break
    if lam is None: return None
    rnd = random.Random(seed ^ 0x51D)
    n = rnd.randrange(1, r)
    Q = mul(n, P, p)
    n2, steps, restarts = rho(Q, P, r, beta, lam, p, folded)
    ok = n2 is not None and mul(n2, P, p) == Q
    return {"kbit": kbit, "folded": folded, "r_bits": r.bit_length(),
            "steps": steps, "restarts": restarts, "ok": ok,
            "log2r": round(math.log2(r), 2),
            "norm": round(steps / math.sqrt(r), 4)}

if __name__ == "__main__":
    kbit = int(sys.argv[1]); folded = sys.argv[2] == "1"
    ntrials = int(sys.argv[3]); seed0 = int(sys.argv[4])
    for i in range(ntrials):
        rec = run_trial(kbit, folded, seed0 + i)
        if rec: print("ECDLP_RESULT_JSON:" + json.dumps(rec), flush=True)
