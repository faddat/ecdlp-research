import json, math, random, time
from multiprocessing import Pool
import hnp, escape
def isp(n):
    if n < 2: return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0: return n == p
    d, s = n - 1, 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        x = pow(a, d, n)
        if x in (1, n - 1): continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1: break
        else: return False
    return True
def setup():
    rng = random.Random(961); out = {}
    p, a, b, r32, P = escape.make_general(32, rng)
    out[32] = dict(r=r32, curve=dict(p=p, a=a, b=b, P=list(P)))
    for bits in (48, 64):
        n = (1 << (bits - 1)) + rng.randrange(1 << (bits - 2)) | 1
        while not isp(n): n += 2
        out[bits] = dict(r=n, curve=None)
    return out
FS = (0.6, 0.8, 0.9, 1.0, 1.1, 1.2, 1.35, 1.6); NINST = 30
def job(t):
    bits, l, m, r, seed, cv = t
    rng = random.Random(seed); ok = 0; ver = 0; t0 = time.time()
    for _ in range(NINST):
        d, ts, a = hnp.instance(r, l, m, rng); got = hnp.attack(r, l, ts, a)
        if got == d:
            ok += 1
            if cv:
                P = tuple(cv['P']); Q = escape.mul_a(d, P, cv['a'], cv['p'])
                assert escape.mul_a(got, P, cv['a'], cv['p']) == Q; ver += 1
    return dict(bits=bits, l=l, m=m, ok=ok, n=NINST, curve_verified=ver, sec=round(time.time() - t0, 1))
def main():
    S = setup(); jobs = []
    for bits in (32, 48, 64):
        for l in (2, 3, 4, 6, 8):
            if bits == 64 and l == 2: continue
            ms = sorted({max(3, math.ceil(f * bits / l)) for f in FS})
            for m in ms: jobs.append((bits, l, m, S[bits]['r'], 961000 + 1000 * bits + 100 * l + m, S[bits]['curve']))
    jobs.sort(key=lambda t: -t[2])
    t0 = time.time()
    with Pool(8) as P: res = P.map(job, jobs, chunksize=1)
    json.dump(dict(setup={str(k): v for k, v in S.items()}, results=res, seconds=round(time.time() - t0, 1)), open("results.json", "w"), separators=(",", ":"))
    print("done", time.time() - t0)
if __name__ == "__main__": main()
