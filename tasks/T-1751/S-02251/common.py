import math, random
def is_prime(n):
    if n < 2: return False
    for p in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % p == 0: return n == p
    d = n-1; s = 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x = pow(a, d, n)
        if x in (1, n-1): continue
        for _ in range(s-1):
            x = x*x % n
            if x == n-1: break
        else: return False
    return True
def factor_small(n, lim=1000):
    f = {}
    p = 2
    while p*p <= n and p < lim:
        while n % p == 0: f[p] = f.get(p,0)+1; n //= p
        p += 1 if p == 2 else 2
    return f, n
def rho(n):
    if n % 2 == 0: return 2
    while True:
        c = random.randrange(1, n); x = y = random.randrange(0, n); d = 1
        while d == 1:
            x = (x*x+c) % n; y = (y*y+c) % n; y = (y*y+c) % n
            d = math.gcd(abs(x-y), n)
        if d != n: return d
def factor(n, budget=None):
    f, m = factor_small(n)
    st = [m] if m > 1 else []
    out = dict(f); rest = []
    while st:
        x = st.pop()
        if x == 1: continue
        if is_prime(x): out[x] = out.get(x,0)+1; continue
        if x.bit_length() > 90: rest.append(x); continue
        d = rho(x); st += [d, x//d]
    return out, rest
# Z[w], w^2+w+1=0, element (a,b)=a+b w
def emul(x, y):
    a,b = x; c,d = y
    return (a*c - b*d, a*d + b*c - b*d)
def enorm(x): a,b = x; return a*a - a*b + b*b
def epow(x, e):
    r = (1,0)
    for _ in range(e): r = emul(r, x)
    return r
# Z[i], element (a,b)=a+b i
def gmul(x, y): a,b = x; c,d = y; return (a*c-b*d, a*d+b*c)
def gnorm(x): return x[0]**2 + x[1]**2
def gpow(x, e):
    r = (1,0)
    for _ in range(e): r = gmul(r, x)
    return r
