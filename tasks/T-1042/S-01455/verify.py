# Fresh brute force: seven-point sets {0,1,inf,a,b,c,d} on P1(F_p) (conic (x,x^2)).
# For each deleted point, count perfect matchings of the other six whose three secants are concurrent
# (3x3 determinant of line coefficient rows == 0). M7 = sets with >=1 matching for all 7 deletions;
# Mu = sets with exactly 1 matching for all 7 deletions.  Frame-set counts convert to orbit counts:
# N_Fp = M * p(p-1)(p-6)/210 (M = frame sets / ... see REPORT).
import itertools, json, sys
def matchings(l):
    if not l: yield (); return
    a = l[0]
    for k in range(1, len(l)):
        for m in matchings(l[1:k] + l[k+1:]): yield ((a, l[k]),) + m
MATCH = list(matchings(list(range(6))))
def row(P, Q, p):
    (X1, Z1), (X2, Z2) = P, Q
    return (Z1*Z2 % p, -(X1*Z2 + X2*Z1) % p, X1*X2 % p)
def det3(r, s, t, p):
    return (r[0]*(s[1]*t[2]-s[2]*t[1]) - r[1]*(s[0]*t[2]-s[2]*t[0]) + r[2]*(s[0]*t[1]-s[1]*t[0])) % p
def run(p):
    pts_all = [(0, 1), (1, 1), (1, 0)] + [(x, 1) for x in range(2, p)]
    rows = {}
    def R(i, j):
        k = (i, j)
        if k not in rows: rows[k] = row(pts_all[i], pts_all[j], p)
        return rows[k]
    M7 = Mu = 0
    for four in itertools.combinations(range(3, p + 1), 4):
        idx = (0, 1, 2) + four
        ok = uniq = True
        for o in range(7):
            rest = [idx[i] for i in range(7) if i != o]
            n = 0
            for m in MATCH:
                if det3(R(rest[m[0][0]], rest[m[0][1]]), R(rest[m[1][0]], rest[m[1][1]]), R(rest[m[2][0]], rest[m[2][1]]), p) == 0:
                    n += 1
                    if n > 1: break
            if n == 0: ok = uniq = False; break
            if n > 1: uniq = False
        if ok:
            M7 += 1
            if uniq: Mu += 1
    return M7, Mu
if __name__ == '__main__':
    # expected frame-set counts from the orbit census in REPORT (M7 = sets, 210/|Stab| per orbit)
    exp = {11: (0, 0), 13: (330, 15), 17: (210, 105), 19: (140, 0), 23: (105, 0), 29: (330, 330), 31: (245, 0), 37: (140, 0), 41: (435, 330), 43: (540, 330)}
    res = {}; ok = True
    for p in exp:
        res[p] = run(p)
        if res[p] != exp[p]: ok = False
    print(json.dumps({'ok': ok, 'counts': {str(k): list(v) for k, v in res.items()}}))
