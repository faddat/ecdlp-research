import sys,time,random,json,itertools
import numpy as np
sys.path.insert(0,'.')
from s4lib import *
from exp1 import valid_x, closed_fb, plant, nsol
from gen_curves import make, lam_omega
DEG_S = 12
def tensor_of(alg, A):
    T = np.zeros((alg.m, alg.m, alg.m, 3), dtype=np.int64)
    for e, c in A.items(): T[e] = c
    return T
def mulx_t(alg, T, i):
    p = alg.p; m = alg.m
    S = np.moveaxis(T, i, 0); new = np.zeros_like(S)
    if i < 3:
        new[1:] = S[:-1]; top = S[m-1]
        gl = np.array(alg.g[:m], dtype=np.int64)
        new = (new - gl.reshape((m,)+(1,)*3) * top[None]) % p
    else:
        new[1:] = S[:-1]; new[0] = (S[2] * alg.c3) % p
    return np.moveaxis(new, 0, i)
def gen_rows(alg, S, sector_split):
    m = alg.m; p = alg.p
    S4t = tensor_of(alg, alg.reduce_poly(S))
    colw = np.fromfunction(lambda a,b,c,d: (a+b+c+d) % 3, (m,m,m,3), dtype=np.int64).ravel()
    cols = [np.nonzero(colw == w)[0] for w in range(3)]
    groups = {}   # key -> {delta: [vectors]}
    t1 = S4t
    for a1 in range(m):
        if a1: t1 = mulx_t(alg, t1, 0)
        t2 = t1
        for a2 in range(m):
            if a2: t2 = mulx_t(alg, t2, 1)
            t3 = t2
            for a3 in range(m):
                if a3: t3 = mulx_t(alg, t3, 2)
                t4 = t3
                for a4 in range(3):
                    if a4: t4 = mulx_t(alg, t4, 3)
                    d = a1+a2+a3+a4; w = d % 3; v = t4.ravel()
                    if sector_split:
                        groups.setdefault(w, {}).setdefault(d, []).append(v[cols[w]])
                    else:
                        groups.setdefault('full', {}).setdefault(d, []).append(v)
    return groups, cols, colw
def mulmod(A, B, p):
    # exact (A @ B) mod p using float64 BLAS in chunks (p < 2^21)
    out = np.zeros((A.shape[0], B.shape[1]), dtype=np.float64)
    k = A.shape[1]; ch = 400
    for s in range(0, k, ch):
        out = np.fmod(out + A[:, s:s+ch].astype(np.float64) @ B[s:s+ch].astype(np.float64), p)
    return out.astype(np.int64)
def ranks_np(batches, ncols, p):
    R = np.zeros((0, ncols), dtype=np.int64); pc = []; ranks = []
    for B in batches:
        if len(B) == 0: ranks.append(len(pc)); continue
        B = np.array(B, dtype=np.int64) % p
        if len(pc): B = (B - mulmod(B[:, pc], R, p)) % p
        newp = []; newr = []
        for i in range(B.shape[0]):
            row = B[i]
            nz = np.nonzero(row)[0]
            if nz.size == 0: continue
            c = nz[0]; row = row * pow(int(row[c]), -1, p) % p
            if i+1 < B.shape[0]:
                B[i+1:] = (B[i+1:] - np.outer(B[i+1:, c], row)) % p
            newp.append(c); newr.append(row)
        if newp:
            Rn = np.array(newr, dtype=np.int64)
            # back-substitute among new rows
            for j in range(len(newp)-1, -1, -1):
                col = newp[j]
                for k in range(j):
                    if Rn[k, col]: Rn[k] = (Rn[k] - Rn[k, col]*Rn[j]) % p
            if len(pc): R = (R - mulmod(R[:, newp], Rn, p)) % p
            R = np.vstack([R, Rn]); pc += newp
        ranks.append(len(pc))
    return ranks
def analyse(alg, S, closed, p):
    groups, cols, colw = gen_rows(alg, S, closed)
    out = {}
    dmax = 3*(alg.m-1)+2
    for key, byd in groups.items():
        ncols = len(next(iter(byd[0]))) if False else (len(cols[key]) if closed else alg.m**3*3)
        batches = [byd.get(d, []) for d in range(dmax+1)]
        rows = [len(b) for b in batches]
        cum_rows = list(itertools.accumulate(rows))
        rk = ranks_np(batches, ncols, p)
        out[str(key)] = dict(dim=ncols, rows=rows, ranks=rk)
    return out
def make_systems(seed, bits_list, ms, nplant=3, nnull=1):
    res = []
    for ci, bits in enumerate(bits_list):
        cv = make(bits, 100+ci); cv['lam'], cv['omega'] = lam_omega(cv)
        res.append(cv)
    return res
if __name__ == "__main__":
    # smoke test: compare numpy vs python
    c = make(12, 5); p, b = c['p'], c['b']; c['lam'], c['omega'] = lam_omega(c); om = c['omega']
    rnd = random.Random(3); S = s4_poly(p, b); m = 6
    fb = closed_fb(rnd, p, b, om, m); cc = plant(rnd, fb, p, b)
    alg = Alg(p, fb, pow(cc, 3, p))
    t = time.time(); r = analyse(alg, S, True, p); print(time.time()-t)
    for k, v in r.items(): print(k, v['dim'], v['ranks'])
    t = time.time(); r2 = analyse(alg, S, False, p); print(time.time()-t); print(r2['full']['dim'], r2['full']['ranks'])
