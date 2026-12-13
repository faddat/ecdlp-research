"""Pollard rho (r-adding walk, Brent cycle detection) on synthetic toy curves.
Measures iterations / sqrt(r) for growing bit sizes. Experimental baseline only."""
import random, math, json, sys
random.seed(20261213)

def is_prime(n):
    if n < 2: return False
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % q == 0: return n == q
    d, s = n-1, 0
    while d % 2 == 0: d//=2; s+=1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x = pow(a,d,n)
        if x in (1,n-1): continue
        for _ in range(s-1):
            x = x*x % n
            if x == n-1: break
        else: return False
    return True

def rand_prime(bits):
    while True:
        p = random.getrandbits(bits) | (1<<(bits-1)) | 1
        if is_prime(p) and p % 4 == 3: return p

def count_points(p,a,b):
    sq = [0]*p
    for y in range(p): sq[y*y % p] += 1
    t = 1
    for x in range(p):
        t += sq[(x*x*x + a*x + b) % p]
    return t

def add(P,Q,a,p):
    if P is None: return Q
    if Q is None: return P
    x1,y1 = P; x2,y2 = Q
    if x1 == x2:
        if (y1+y2) % p == 0: return None
        l = (3*x1*x1 + a) * pow(2*y1,-1,p) % p
    else:
        l = (y2-y1) * pow(x2-x1,-1,p) % p
    x3 = (l*l - x1 - x2) % p
    return (x3, (l*(x1-x3) - y1) % p)

def mul(k,P,a,p):
    R = None
    while k:
        if k & 1: R = add(R,P,a,p)
        P = add(P,P,a,p); k >>= 1
    return R

def make_instance(bits):
    while True:
        p = rand_prime(bits)
        a, b = random.randrange(p), random.randrange(p)
        if (4*a**3 + 27*b*b) % p == 0: continue
        N = count_points(p,a,b)
        # largest prime factor
        r, m, f = N, N, 2
        big = 1
        while f*f <= m:
            while m % f == 0: big = max(big,f); m//=f
            f += 1
        if m > 1: big = max(big,m)
        if big < N//8 or not is_prime(big): continue
        h = N // big
        while True:
            x = random.randrange(p)
            rhs = (x**3 + a*x + b) % p
            if pow(rhs,(p-1)//2,p) != 1: continue
            y = pow(rhs,(p+1)//4,p)
            P = mul(h,(x,y),a,p)
            if P is not None: break
        return p,a,b,big,P

def rho(p,a,r,P,Q,L=16):
    ws = []
    for _ in range(L):
        u,v = random.randrange(r), random.randrange(r)
        ws.append((u,v,add(mul(u,P,a,p),mul(v,Q,a,p),a,p)))
    def step(S):
        X,c,d = S
        j = (X[0] if X else 0) % L
        u,v,W = ws[j]
        return add(X,W,a,p),(c+u)%r,(d+v)%r
    c0,d0 = random.randrange(r), random.randrange(r)
    S0 = (add(mul(c0,P,a,p),mul(d0,Q,a,p),a,p),c0,d0)
    tort, hare, power, lam, it = S0, step(S0), 1, 1, 1
    while tort[0] != hare[0]:
        if power == lam: tort, power, lam = hare, power*2, 0
        hare = step(hare); lam += 1; it += 1
    dc = (tort[1]-hare[1]) % r; dd = (hare[2]-tort[2]) % r
    if dd % r == 0: return None, it
    return dc*pow(dd,-1,r) % r, it

def main():
    out = {}
    for bits in (14,16,18,20):
        its = []; ok = 0; tr = 0; rr = None
        for _ in range(6):
            p,a,b,r,P = make_instance(bits)
            n = random.randrange(1,r); Q = mul(n,P,a,p)
            for _ in range(10):
                found, it = rho(p,a,r,P,Q)
                tr += 1
                if found is not None and mul(found,P,a,p) == Q:
                    ok += 1; its.append(it/math.sqrt(r))
        out[bits] = {"trials":tr,"verified":ok,"mean_iters_over_sqrt_r":round(sum(its)/len(its),3)}
    print("ECDLP_RESULT_JSON: " + json.dumps({"ok": all(v["verified"]>0 for v in out.values()), "table": out}))
main()
