import json, math, random, sys
GRID = (0.5, 0.7071, 1.0, 1.4142, 2.0)
def counts(walks, L):
    return [sum(1 for st, h in walks if h and st <= f * L) for f in GRID]
def fit_c(nB, N, S, r, L):
    def nll(c):
        t = 0.0
        for f, k in zip(GRID, nB):
            B = f * L
            q = 1 - math.exp(-c * S * B * B / r)
            q = min(max(q, 1e-12), 1 - 1e-12)
            t -= k * math.log(q) + (N - k) * math.log(1 - q)
        return t
    lo, hi = 1e-4, 20.0
    for _ in range(50):
        m1 = lo + (hi - lo) / 3; m2 = hi - (hi - lo) / 3
        if nll(m1) < nll(m2): hi = m2
        else: lo = m1
    c = (lo + hi) / 2
    return c, nll(c)
def ols(X, y):
    # y = a + b x1 + c x2
    n = len(y)
    import itertools
    A = [[1.0, x[0], x[1]] for x in X]
    ATA = [[sum(A[k][i] * A[k][j] for k in range(n)) for j in range(3)] for i in range(3)]
    ATy = [sum(A[k][i] * y[k] for k in range(n)) for i in range(3)]
    # solve 3x3
    M = [ATA[i][:] + [ATy[i]] for i in range(3)]
    for i in range(3):
        piv = max(range(i, 3), key=lambda r_: abs(M[r_][i])); M[i], M[piv] = M[piv], M[i]
        for r_ in range(3):
            if r_ != i:
                f = M[r_][i] / M[i][i]
                M[r_] = [a - f * b for a, b in zip(M[r_], M[i])]
    return [M[i][3] / M[i][i] for i in range(3)]
def analyze(cells, boots=1000, seed=5):
    rng = random.Random(seed)
    out = {"cells": []}
    pts = []
    for cl in cells:
        w = cl["walks"]; N = len(w); S = cl["S"]; r = cl["r"]; L = cl["L_pred"]
        nB = counts(w, L)
        c, nl = fit_c(nB, N, S, r, L)
        # goodness of fit: deviance chi-square on 5 grid points (pseudo, nested data)
        chi = 0.0
        for f, k in zip(GRID, nB):
            q = 1 - math.exp(-c * S * (f * L) ** 2 / r)
            exp_ = N * q
            chi += (k - exp_) ** 2 / max(N * q * (1 - q), 1e-9)
        t50 = math.sqrt(r * math.log(2) / (c * S))
        out["cells"].append({"bits": cl["bits"], "S": S, "r": r, "N": N, "theta": cl["theta"], "L_pred": L,
                             "table_size": cl["table_size"], "build_ops": cl["build_ops"], "succ_by_grid": nB,
                             "c_fit": round(c, 4), "T50": round(t50, 1), "T50_over_Lpred": round(t50 / L, 3), "chi2_5pts": round(chi, 2),
                             "ok_walks": sum(1 for st, h in w if st < 10 ** 9)})
        pts.append((math.log(S), math.log(r), math.log(t50)))
    a = ols([(p[0], p[1]) for p in pts], [p[2] for p in pts])
    out["point"] = {"b_S": round(a[1], 3), "c_r": round(a[2], 3)}
    bs, cs, c_all = [], [], []
    for _ in range(boots):
        pts2 = []
        for cl in cells:
            w = cl["walks"]; N = len(w)
            res = [w[rng.randrange(N)] for _ in range(N)]
            nB = counts(res, cl["L_pred"])
            c, _ = fit_c(nB, N, cl["S"], cl["r"], cl["L_pred"])
            pts2.append((math.log(cl["S"]), math.log(cl["r"]), math.log(math.sqrt(cl["r"] * math.log(2) / (c * cl["S"])))))
            c_all.append(c)
        aa = ols([(p[0], p[1]) for p in pts2], [p[2] for p in pts2])
        bs.append(aa[1]); cs.append(aa[2])
    bs.sort(); cs.sort()
    q = lambda v, f: v[int(f * (len(v) - 1))]
    out["exponent_S"] = {"est": round(a[1], 3), "ci95": [round(q(bs, .025), 3), round(q(bs, .975), 3)], "predicted": -0.5}
    out["exponent_r"] = {"est": round(a[2], 3), "ci95": [round(q(cs, .025), 3), round(q(cs, .975), 3)], "predicted": 0.5}
    cvals = [c["c_fit"] for c in out["cells"]]
    out["c_fit_range"] = [min(cvals), max(cvals)]
    return out
def load(path):
    cells = json.load(open(path))
    for cl in cells:
        cl["walks"] = [(10 ** 9, False) if s < 0 else (s, True) for s in cl["walks"]]
    return cells
if __name__ == "__main__":
    cells = load(sys.argv[1] if len(sys.argv) > 1 else "cells_adaptive.json")
    print(json.dumps(analyze(cells), indent=1))
