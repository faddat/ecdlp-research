# certified supersingular curves y^2 = x^3 + 1 over F_p with p = 6r - 1, r prime (30 / 34 bits): #E = p+1 = 6r, P = [6]R0 has prime order r
import random, sys, json

from gen_lib import is_prime, add, mul
def sqrt_mod(n, p):
    # p = 2 mod 3 is not enough; use Tonelli-Shanks
    if pow(n, (p-1)//2, p) != 1: return None
    q = p-1; s = 0
    while q % 2 == 0: q //= 2; s += 1
    z = 2
    while pow(z, (p-1)//2, p) != p-1: z += 1
    M, c, t, R = s, pow(z, q, p), pow(n, q, p), pow(n, (q+1)//2, p)
    while t != 1:
        i = 0; tt = t
        while tt != 1: tt = tt*tt % p; i += 1
        b = pow(c, 1 << (M-i-1), p); M = i; c = b*b % p; t = t*c % p; R = R*b % p
    return R
def curve(bits, rng):
    while True:
        r = rng.randrange(1 << (bits-1), 1 << bits) | 1
        if not is_prime(r): continue
        p = 6*r - 1
        if not is_prime(p): continue
        while True:
            x = rng.randrange(p); y = sqrt_mod((x**3 + 1) % p, p)
            if y is None or y == 0: continue
            P = mul(6, (x, y), 0, p)
            if P is None: continue
            assert mul(r, P, 0, p) is None
            return dict(p=p, r=r, P=P)
if __name__ == "__main__":
    out = []
    for bits in (36,40):
        rng = random.Random(1831000 + bits)
        for ci in range(10):
            c = curve(bits, rng); c["bits"] = bits; c["ci"] = ci; out.append(c)
    with open("curves.txt", "w") as f:
        for i, c in enumerate(out):
            f.write("%d %d %d %d %d %d %d\n" % (i, c["bits"], c["p"], c["r"], c["P"][0], c["P"][1], 1))
    print(len(out))
