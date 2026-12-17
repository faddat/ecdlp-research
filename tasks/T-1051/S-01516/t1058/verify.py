"""End-to-end verifier for xedni.py (stdlib only). Prints one JSON line."""
import json, random, time, sys
from fractions import Fraction as Fr
from xedni import lift_points, lift_xedni_info

CURVES = [(293, 216, 180, 317), (541, 539, 249, 523), (1039, 21, 360, 1063), (2081, 485, 2018, 2137),
          (6079, 213, 3983, 6043), (9643, 3212, 8334, 9677), (16921, 13501, 6566, 17047),
          (33391, 11398, 23018, 33587), (66853, 10246, 1029, 66467), (131561, 109126, 91065, 131501),
          (263201, 224774, 201391, 263273), (525457, 273152, 107346, 526681), (1048573, 972430, 972533, 1049471)]


def isprime(n):
    if n < 2: return False
    for q in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % q == 0: return n == q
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


def add(P, Q, a, p):
    if P is None: return Q
    if Q is None: return P
    if P[0] == Q[0]:
        if (P[1] + Q[1]) % p == 0: return None
        l = (3 * P[0] * P[0] + a) * pow(2 * P[1], -1, p) % p
    else:
        l = (Q[1] - P[1]) * pow(Q[0] - P[0], -1, p) % p
    x = (l * l - P[0] - Q[0]) % p
    return (x, (l * (P[0] - x) - P[1]) % p)


def mul(k, P, a, p):
    R = None
    while k:
        if k & 1: R = add(R, P, a, p)
        P = add(P, P, a, p); k >>= 1
    return R


def certify(p, a, b, r):
    """prime r in the Hasse interval, a point of order dividing r => #E = r (2r > p+1+2sqrt p)"""
    assert isprime(p) and isprime(r) and (4 * a ** 3 + 27 * b * b) % p
    assert abs(p + 1 - r) <= 2 * p ** 0.5 + 1 and 2 * r > p + 1 + 2 * p ** 0.5
    rnd = random.Random(p)
    while True:
        x = rnd.randrange(p); f = (x ** 3 + a * x + b) % p
        if f and pow(f, (p - 1) // 2, p) == 1:
            y = next(y for y in range(p) if y * y % p == f) if p < 3000 else sqrt_mod(f, p)
            P = (x, y); break
    assert mul(r, P, a, p) is None
    return P


def sqrt_mod(f, p):
    # Tonelli-Shanks
    q, s = p - 1, 0
    while q % 2 == 0: q //= 2; s += 1
    z = next(z for z in range(2, p) if pow(z, (p - 1) // 2, p) == p - 1)
    m, c, t, rr = s, pow(z, q, p), pow(f, q, p), pow(f, (q + 1) // 2, p)
    while t != 1:
        i, t2 = 0, t
        while t2 != 1: t2 = t2 * t2 % p; i += 1
        bb = pow(c, 1 << (m - i - 1), p); m, c, t, rr = i, bb * bb % p, t * bb * bb % p, rr * bb % p
    return rr


def main():
    t_start = time.time(); rnd = random.Random(20260101)
    trials = fails = 0; degen = {}; per = []
    for (p, a, b, r) in CURVES:
        P = certify(p, a, b, r)
        for s in range(2, 10):
            ks = rnd.sample(range(1, r), s)
            pts = [mul(k, P, a, p) for k in ks]
            lifted = lift_points((p, a, b), pts, seed=rnd.randrange(10 ** 9))
            try:
                res = lift_xedni_info((p, a, b), lifted, seed=rnd.randrange(10 ** 9))
            except Exception as e:
                fails += 1; per.append((p, s, "FAIL " + repr(e)[:80])); trials += 1; continue
            trials += 1
            for k, v in res["degenerate"].items(): degen[k] = degen.get(k, 0) + v
            A, B = res["A"], res["B"]
            assert 4 * A ** 3 + 27 * B ** 2 != 0
            assert sum(1 for im in res["images"] if im is None) == 1
            for (x, y), im in zip(lifted, res["images"]):
                if im is None: continue
                assert im[1] ** 2 == im[0] ** 3 + A * im[0] + B
            assert all(isinstance(v, Fr) for im in res["images"] if im for v in im)
            per.append((p, s, res["attempts"]))
    el = time.time() - t_start
    print(json.dumps({"ok": fails == 0 and el < 30, "trials": trials, "genuine_failures": fails,
                      "degenerate_resamples": sum(degen.values()), "degenerate_by_kind": degen,
                      "p_range": [CURVES[0][0], CURVES[-1][0]], "s_range": [2, 9]}, sort_keys=True))
    if "-v" in sys.argv: print(per, "time %.1f" % el, file=sys.stderr)


if __name__ == "__main__":
    main()
