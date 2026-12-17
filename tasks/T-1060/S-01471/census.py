"""Own mini census: exact relation search sum c_i P_i = O over Q for |c|_inf <= B on xedni images (stdlib + xedni.py)."""
import itertools, json, random, sys, time
from fractions import Fraction as Fr
from xedni import lift_points, lift_xedni_info
from lift_verify import CURVES, certify, mul

def eadd(P, Q, A):
    if P is None: return Q
    if Q is None: return P
    if P[0] == Q[0]:
        if P[1] + Q[1] == 0: return None
        l = (3 * P[0] ** 2 + A) / (2 * P[1])
    else:
        l = (Q[1] - P[1]) / (Q[0] - P[0])
    x = l * l - P[0] - Q[0]
    return (x, l * (P[0] - x) - P[1])

def eneg(P): return None if P is None else (P[0], -P[1])

def emul(k, P, A):
    if k < 0: return emul(-k, eneg(P), A)
    R = None
    while k:
        if k & 1: R = eadd(R, P, A)
        P = eadd(P, P, A); k >>= 1
    return R

def relation(points, A, B):
    """smallest-norm nonzero c with |c|_inf <= B and sum c_i P_i = O, or None. points exclude the base point."""
    s = len(points)
    mult = [[emul(c, P, A) for c in range(-B, B + 1)] for P in points]   # index c+B
    # meet in the middle on first half / second half of coordinates
    h = s // 2
    left = {}
    for cs in itertools.product(range(-B, B + 1), repeat=h):
        R = None
        for i, c in enumerate(cs): R = eadd(R, mult[i][c + B], A)
        key = None if R is None else R
        left.setdefault(key, []).append(cs)
    best = None
    for cs in itertools.product(range(-B, B + 1), repeat=s - h):
        R = None
        for i, c in enumerate(cs): R = eadd(R, mult[h + i][c + B], A)
        target = eneg(R)
        for cl in left.get(target, []):
            c = tuple(cl) + tuple(cs)
            if any(c) and (best is None or max(map(abs, c)) < max(map(abs, best))): best = c
    return best

def main(trials=12, Bmax=4):
    rnd = random.Random(1060); out = []; t0 = time.time()
    for (p, a, b, r) in CURVES[::3]:
        P = certify(p, a, b, r)
        for s in (2, 3, 4):
            hits = 0
            for _ in range(trials):
                ks = rnd.sample(range(1, r), s + 1)
                pts = [mul(k, P, a, p) for k in ks]
                L = lift_points((p, a, b), pts, seed=rnd.randrange(10 ** 9))
                res = lift_xedni_info((p, a, b), L, seed=rnd.randrange(10 ** 9))
                imgs = [im for im in res["images"] if im]
                # relation among the s images (the base point is the origin, so a relation among s+1 points
                # is a relation among the s images: use all but one image when s+1 images exist)
                imgs = imgs[:s]
                if relation(imgs, res["A"], Bmax): hits += 1
            out.append((p, s, trials, hits))
    print(json.dumps({"census": out, "B": Bmax, "seconds": round(time.time() - t0, 1)}))
if __name__ == "__main__": main()
