import sys, json, random, math
from ec import *
def make(seed, ptarget_ratio, rbits=32):
    rng = random.Random(seed)
    while True:
        lo = int(ptarget_ratio * 2**rbits * 0.8); hi = int(ptarget_ratio * 2**rbits * 1.25)
        p = rng.randrange(lo, hi) | 1
        if not is_prime(p) or p < 1000: continue
        for _ in range(60):
            a = rng.randrange(p); b = rng.randrange(p)
            if (4*a**3 + 27*b*b) % p == 0: continue
            P0 = rand_point(p, a, b, rng)
            cand = order_candidates(P0, p, a)
            if len(cand) != 1: continue
            N = cand[0]; fs = factor(N)
            if not fs: continue
            r = max(fs)
            if fs[r] != 1 or not (2**(rbits-0.5) <= r < 2**(rbits+0.5)): continue
            h = N // r
            P = mul(h, P0, p, a)
            if P is None: continue
            return dict(p=p, a=a, b=b, N=N, r=r, h=h, P=P, ratio=p/r)
if __name__ == "__main__":
    print(json.dumps(make(int(sys.argv[1]), float(sys.argv[2]))))
