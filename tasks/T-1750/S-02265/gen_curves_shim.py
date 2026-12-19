"""Shim exposing the helpers xcheck.py needs: general-curve search plus the primitives."""
import importlib.util, os, random
_d = os.path.dirname(os.path.abspath(__file__))
_s = importlib.util.spec_from_file_location('gc', os.path.join(_d, 'gen_curves.py'))
gc = importlib.util.module_from_spec(_s); _s.loader.exec_module(gc)
is_prime = gc.is_prime; tonelli = gc.tonelli; isqrt = gc.isqrt
def mk(p, a, b):
    def add(P, Q):
        if P is None: return Q
        if Q is None: return P
        x1,y1 = P; x2,y2 = Q
        if x1 == x2:
            if (y1+y2) % p == 0: return None
            lam = (3*x1*x1 + a) % p * pow(2*y1 % p, -1, p) % p
        else:
            lam = (y2-y1) % p * pow((x2-x1) % p, -1, p) % p
        x3 = (lam*lam - x1 - x2) % p
        return (x3, (lam*(x1-x3) - y1) % p)
    def mul(k, P):
        R = None
        neg = k < 0; k = abs(k)
        while k:
            if k & 1: R = add(R, P)
            P = add(P, P); k >>= 1
        return (R[0], (-R[1]) % p) if (neg and R) else R
    return add, mul
def point_on(p, a, b, rng):
    for _ in range(200):
        x = rng.randrange(p); w = (x*x % p * x + a*x + b) % p
        if pow(w, (p-1)//2, p) != 1: continue
        y = tonelli(w, p)
        if y: return (x, y)
    return None
def trace(p, a, b, P):
    add, mul = mk(p, a, b)
    lim = 2*isqrt(p) + 2; B = isqrt(2*lim) + 1
    tbl = {}; cur = None
    for j in range(B+1):
        key = cur if cur else 'O'
        if key not in tbl: tbl[key] = j
        cur = add(cur, P)
    base = mul(p+1, P); step = mul(-B, P); T = base
    for i in range(0, lim//B + 3):
        key = T if T else 'O'
        if key in tbl:
            t = i*B + tbl[key]
            if abs(t) <= lim and mul(p+1-t, P) is None: return t
        T = add(T, step)
    step2 = mul(B, P); T = add(base, step2)
    for i in range(1, lim//B + 3):
        key = T if T else 'O'
        if key in tbl:
            t = -i*B + tbl[key]
            if abs(t) <= lim and mul(p+1-t, P) is None: return t
        T = add(T, step2)
    return None
def find(bits, count, ntarget, seed):
    rng = random.Random(seed); out = []
    while len(out) < count:
        p = rng.randrange(1 << (bits-1), 1 << bits) | 1
        if not is_prime(p): continue
        for _ in range(8):
            a = rng.randrange(1, p); b = rng.randrange(1, p)
            if (4*a**3 + 27*b*b) % p == 0: continue
            P0 = point_on(p, a, b, rng)
            if P0 is None: continue
            t = trace(p, a, b, P0)
            if t is None: continue
            n = p + 1 - t
            if not is_prime(n) or n <= 4*isqrt(p) or n.bit_length() != bits: continue
            add, mul = mk(p, a, b)
            Pp = point_on(p, a, b, rng)
            if Pp is None or mul(n, Pp) is not None: continue
            tg = []
            for _ in range(ntarget):
                k = rng.randrange(1, n); Q = mul(k, Pp)
                tg.append({'Qx': Q[0], 'Qy': Q[1], 'n': k})
            out.append({'p': p, 'a': a, 'b': b, 'r': n, 'Px': Pp[0], 'Py': Pp[1], 'targets': tg})
            break
    return out, 0
