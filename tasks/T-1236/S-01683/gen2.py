import sys, json, random, time
from gen import *
rng = random.Random(7)
def sixth_roots(c, p):
    # all u with u^6 = c (mod p), p = 1 mod 6
    g = prim_root(p); 
    # discrete log of c via brute force over u is O(p); use generator powers instead
    out = []; x = 1; gp = pow(g, (p-1)//6, p)
    # find one root: c must be a 6th power; use u0 = c^e where e = inverse of 6/gcd... simple scan
    for u in range(1, p):
        if pow(u, 6, p) == c: return u
    return None
def horizontal_data(p, b, P, beta, lam, r, conj):
    be = beta*beta % p if conj else beta
    h = horizontal(p, b, P, be, lam)
    if len(h) != 4: return None
    km = KohelMap(h, 0, b, p, 7)
    if km.a2 != 0: return None
    c = b*pow(km.b2, -1, p) % p
    target = (3 + (lam*lam % r if conj else lam)) % r if False else ((3 + ((-1-lam) % r)) % r if conj else (3 + lam) % r)
    want = mul(target, P, 0, p)
    for u in range(1, p):
        if pow(u, 6, p) != c: continue
        Q = iso_scale(km.apply(P), u, p)
        if Q == want: return dict(h=h, u=u, mu=target)
    return None
def descending(p, a, b, P, r, l):
    d = (l-1)//2
    psi = pmonic(psi_odd(l, a, b, p), p)
    facs = factor_poly(psi, p, rng)
    degs = [len(f)-1 for f in facs]
    found = []
    # subsets of factors with total degree d
    idx = list(range(len(facs)))
    def rec(i, rem, chosen):
        if rem == 0: yield chosen; return
        if i == len(facs) or rem < 0: return
        yield from rec(i+1, rem-degs[i], chosen+[i])
        yield from rec(i+1, rem, chosen)
    for ch in rec(0, d, []):
        h = [1]
        for i in ch: h = pmul(h, facs[i], p)
        km = KohelMap(h, a, b, p, l)
        if (4*pow(km.a2, 3, p) + 27*km.b2*km.b2) % p == 0: continue
        ok = True
        pts = [mul(rng.randrange(1, r), P, a, p) for _ in range(3)]
        imgs = [km.apply(Q) for Q in pts]
        if any(im == "kernel" or not on_curve(im, km.a2, km.b2, p) for im in imgs): continue
        s = add(pts[0], pts[1], a, p); im_s = km.apply(s)
        if im_s == "kernel" or add(imgs[0], imgs[1], km.a2, p) != im_s: continue
        found.append((h, km))
    return found
def process(k, c, p, i, b, r):
    P = base_point(p, b); beta = cube_root_unity(p)
    lam = find_lambda(P, beta, r, p)
    rec = dict(k=k, c=c, p=p, b=b, r=r, P=P, beta=beta, lam=lam, twist=i)
    pi7 = horizontal_data(p, b, P, beta, lam, r, False); pib = horizontal_data(p, b, P, beta, lam, r, True)
    if not pi7 or not pib: return None
    rec["pi7"] = pi7; rec["pi7bar"] = pib
    rec["desc"] = {}
    for l in (5, 7):
        fnd = descending(p, 0, b, P, r, l)
        # for l = 7 exclude horizontal (codomain j = 0)
        fnd = [(h, km) for (h, km) in fnd if km.a2 != 0]
        if fnd:
            h, km = fnd[0]
            rec["desc"][str(l)] = dict(h=h, count=len(fnd), a2=km.a2, b2=km.b2)
    return rec
if __name__ == "__main__":
    ks = list(range(int(sys.argv[1]), int(sys.argv[2])+1)); maxc = int(sys.argv[3]); out = []
    for k in ks:
        got = 0; t0 = time.time()
        for c in range(1, 1200):
            p = 2**k - c
            if p % 3 != 1 or not is_prime(p): continue
            g = prim_root(p)
            for i in range(6):
                b = pow(g, i, p); n = count_points(p, 0, b)
                if not is_prime(n) or n == p: continue
                rec = process(k, c, p, i, b, n)
                if rec: out.append(rec); got += 1; print(k, c, p, i, b, n, sorted(rec["desc"].keys()), round(time.time()-t0, 1), flush=True)
            if got >= maxc: break
    json.dump(out, open(f"curves2_{ks[0]}_{ks[-1]}.json", "w"))
