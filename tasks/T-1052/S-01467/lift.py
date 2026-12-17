from fractions import Fraction as Fr
import math
# E: y^2 + y = x^3 + x^2 - 2x   (389a1, rank 2, regulator 0.152460...)
def on(P): x, y = P; return y*y + y == x**3 + x**2 - 2*x
def add(P, Q):
    if P is None: return Q
    if Q is None: return P
    x1, y1 = P; x2, y2 = Q
    if x1 == x2:
        if y1 + y2 + 1 == 0: return None
        l = (3*x1*x1 + 2*x1 - 2) / (2*y1 + 1)
    else: l = (y2 - y1) / (x2 - x1)
    x3 = l*l - 1 - x1 - x2; nu = y1 - l*x1
    return (x3, -l*x3 - nu - 1)
def neg(P): return None if P is None else (P[0], -P[1] - 1)
def mul(k, P):
    if k < 0: return mul(-k, neg(P))
    R = None
    while k:
        if k & 1: R = add(R, P)
        P = add(P, P); k >>= 1
    return R
def hx(P):
    if P is None: return 0.0
    x = Fr(P[0]); a, b = abs(x.numerator), x.denominator
    return math.log(max(a, b, 1)) if (a or b) else 0.0
def hhat(P, m=7):  # h_x normalisation: hhat(2P)=4 hhat(P)
    Q = P
    for _ in range(m): Q = add(Q, Q)
    return hx(Q) / 4**m
if __name__ == "__main__":
    P1 = (Fr(-1), Fr(1)); P2 = (Fr(0), Fr(0)); assert on(P1) and on(P2)
    a = hhat(P1); b = hhat(P2); c = hhat(add(P1, P2)); d = hhat(add(P1, neg(P2)))
    G = [[a, (c - a - b) / 2], [(c - a - b) / 2, b]]
    det = G[0][0]*G[1][1] - G[0][1]**2
    print("h_x:", a, b, "pairing", G[0][1], "check via P1-P2:", -(d - a - b)/2, "reg(Silverman = det/4):", det/4)
