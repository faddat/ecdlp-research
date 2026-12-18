# Exact sparsity of polynomials agreeing with iota(log_P) on x-coordinates.
# Exponents range over 0..p-1 (complete set of degree < p representatives);
# the x^(p-1) term is NOT dropped: it differs from the constant term at x=0.
import itertools, json, sys, time

def add(P, Q, a, p):
    if P is None: return Q
    if Q is None: return P
    if P[0] == Q[0]:
        if (P[1] + Q[1]) % p == 0: return None
        lam = (3 * P[0] * P[0] + a) * pow(2 * P[1], -1, p) % p
    else:
        lam = (Q[1] - P[1]) * pow(Q[0] - P[0], -1, p) % p
    x = (lam * lam - P[0] - Q[0]) % p
    return (x, (lam * (P[0] - x) - P[1]) % p)

def curve_data(p, a, b, r):
    pts = [(x, y) for x in range(p) for y in range(p) if (y * y - (x**3 + a * x + b)) % p == 0]
    assert 1 + len(pts) == r, (p, a, b, r, len(pts))
    P = pts[0]
    # P has order r (r prime, P != O)
    R, xs = None, []
    for n in range(1, (r - 1) // 2 + 1):
        R = add(R, P, a, p)
        xs.append((R[0], n % p))
    assert len({x for x, _ in xs}) == len(xs)
    return xs

def solve_rows(PW, G, S, Rw, p, t):
    M = [[PW[i][s] for s in S] + [G[i]] for i in Rw]
    for c in range(t):
        piv = next((rr for rr in range(c, t) if M[rr][c]), None)
        if piv is None: return None
        M[c], M[piv] = M[piv], M[c]
        iv = pow(M[c][c], -1, p)
        M[c] = [v * iv % p for v in M[c]]
        for rr in range(t):
            if rr != c and M[rr][c]:
                f = M[rr][c]
                M[rr] = [(v - f * w) % p for v, w in zip(M[rr], M[c])]
    return [M[i][t] for i in range(t)]

def a_of_t(p, xs, t):
    """Exact max agreement of a polynomial with at most t nonzero coefficients
    (exponents 0..p-1), plus a certificate achieving it."""
    h = len(xs)
    PW = [[pow(x, s, p) for s in range(p)] for x, _ in xs]
    G = [g for _, g in xs]
    best, best_cert = 0, None
    for S in itertools.combinations(range(p), t):
        for Rw in itertools.combinations(range(h), t):
            co = solve_rows(PW, G, S, Rw, p, t)
            if co is None: continue
            ag = sum(1 for i in range(h)
                     if sum(co[k] * PW[i][S[k]] for k in range(t)) % p == G[i])
            if ag > best:
                best, best_cert = ag, [[S[k], co[k]] for k in range(t) if co[k] != 0]
                if best == h:
                    return best, best_cert
    return best, best_cert


import json, os
os.chdir(os.path.dirname(os.path.abspath(__file__)))
D=json.load(open("data.json"))
out={"ok":True,"curves":0,"exact_rows":0,"certificates":0}
for job in D:
    p,a,b,r,h=job["p"],job["a"],job["b"],job["r"],job["h"]
    xs=curve_data(p,a,b,r)
    assert len(xs)==h and (0 in [x for x,_ in xs])==job["zero_in_X"]
    assert (a==0)==(job["kind"]=="j0")
    prev=0
    for t,A,cert in job["rows"]:
        # certificate achieves A (at most t nonzero coefficients, exponents 0..p-1)
        assert cert is not None and len(cert)<=t
        assert all(0<=s<p and 0<c<p for s,c in cert)
        ag=sum(1 for x,g in xs if sum(c*pow(x,s,p) for s,c in cert)%p==g)
        assert ag==A,(job,t,ag,A)
        out["certificates"]+=1
        # exact recomputation of A(t)
        A2,_=a_of_t(p,xs,t)
        assert max(A2,prev)==A,(job,t,A2,A)
        prev=A; out["exact_rows"]+=1
    out["curves"]+=1
print(json.dumps(out))
