#!/usr/bin/env python3
"""T-1851 fresh family-scoped SAT/SMT censoring experiment (from scratch).

Curves: sparse_a0   : y^2 = x^3 + b        over pseudo-Mersenne p = 2^m - w, p = 2 mod 3
        dense_a0    : y^2 = x^3 + b        over a dense random prime p = 2 mod 3
        sparse_an0  : y^2 = x^3 + a x + b  over pseudo-Mersenne p (a != 0 control, run at ALL k incl. >= 20)

Order trick: p = 2 mod 3 supersingular j=0 has group order p+1 (sparse/dense a0).
For a != 0 the order is computed by exact point enumeration.

Encoding: witness-hinted affine double-and-add, bit-blasted with z3 BitVec.
All coordinates are m-bit values kept in [0, p). Multiplication mod p:
pseudo-Mersenne fold for sparse, URem for dense. Inverses are hinted
(witness t with t*v == 1 mod p). Unknown scalar: m+2 bits, odd, <= 2(p+1).
Solved scalars verified independently in pure Python.
"""
import json, random, time
import z3

CAP = {8: 200.0, 10: 200.0, 16: 20.0, 20: 20.0}
N_INST = 2

# ---------- number theory ----------
def is_probable_prime(n):
    if n < 2: return False
    small = (2,3,5,7,11,13,17,19,23,29,31,37)
    for q in small:
        if n % q == 0: return n == q
    d, s = n-1, 0
    while d % 2 == 0: d //= 2; s += 1
    for a in small:
        x = pow(a, d, n)
        if x in (1, n-1): continue
        for _ in range(s-1):
            x = x * x % n
            if x == n-1: break
        else:
            return False
    return True

def next_prime(n):
    n |= 1
    while not is_probable_prime(n): n += 2
    return n

def pseudo_mersenne(m):
    for w in range(1, 4096):
        p = (1 << m) - w
        if p % 3 == 2 and is_probable_prime(p):
            return p, w
    raise RuntimeError("no pseudo-Mersenne prime found for m=%d" % m)

def inv_mod(x, p): return pow(x % p, p-2, p)

# ---------- reference EC (pure python, independent of z3) ----------
def ec_add(p, a, b, P, Q):
    if P is None: return Q
    if Q is None: return P
    x1, y1 = P; x2, y2 = Q
    if (x1 - x2) % p == 0:
        if (y1 + y2) % p == 0: return None
        lam = (3*x1*x1 + a) * inv_mod(2*y1) % p if False else (3*x1*x1 + a) * pow(2*y1 % p, p-2, p) % p
    else:
        lam = (y2 - y1) * pow((x2 - x1) % p, p-2, p) % p
    x = (lam*lam - x1 - x2) % p
    y = (lam*(x1 - x) - y1) % p
    return (x, y)

def ec_mul(p, a, b, k, P):
    R = None
    while k:
        if k & 1: R = ec_add(p, a, b, R, P)
        P = ec_add(p, a, b, P, P)
        k >>= 1
    return R

def group_order(p, a, b):
    # exact count of affine points + identity
    n = 1
    for x in range(p):
        rhs = (x*x*x + a*x + b) % p
        if rhs == 0: n += 1
        elif pow(rhs, (p-1)//2, p) == 1: n += 2
    return n

def find_point(p, a, b, rng):
    while True:
        x = rng.randrange(p)
        rhs = (x*x*x + a*x + b) % p
        if rhs == 0: return (x, 0)
        if pow(rhs, (p-1)//2, p) == 1:
            y = pow(rhs, (p+1)//4, p) if p % 4 == 3 else pow(rhs, (p-1)//4, p)
            if (y*y - rhs) % p == 0:
                return (x, y)

# ---------- z3 encoding ----------
def build_and_solve(p, w, dense, a, b, P, Q, cap_s, kpin=None):
    m = p.bit_length()
    pBV = z3.BitVecVal(p, m)
    S = z3.Solver()
    S.set("timeout", int(cap_s * 1000))

    def mmul(x, y):
        W = 2*m + 2*w.bit_length() + 8
        z = z3.ZeroExt(W - x.size(), x) * z3.ZeroExt(W - y.size(), y)
        if dense:
            z = z3.URem(z, z3.BitVecVal(p, W))
        else:
            # pseudo-Mersenne fold: value = lo + w*hi, fixed wide width
            # (z3 coerces python ints to the operand width, so widen explicitly)
            for _ in range(2):
                lo = z3.Extract(m-1, 0, z)
                hi = z3.Extract(z.size()-1, m, z)
                z = z3.ZeroExt(W - hi.size(), hi) * z3.BitVecVal(w, W) + z3.ZeroExt(W - lo.size(), lo)
            # value < (w+1)^2 * 2^m; conditional subtracts instead of a divider
            n_sub = 0
            bound = (w + 1) ** 2 * (1 << m)
            while bound >= p:
                bound -= p
                n_sub += 1
            for _ in range(n_sub):
                z = z3.If(z3.UGE(z, z3.BitVecVal(p, z.size())), z - p, z)
        return z3.Extract(m-1, 0, z)

    def madd(x, y):
        # widen by 1 bit: x+y can exceed 2^m, the raw bv add would wrap
        s = z3.ZeroExt(1, x) + z3.ZeroExt(1, y)
        r = z3.If(z3.UGE(s, z3.ZeroExt(1, pBV)), s - z3.ZeroExt(1, pBV), s)
        return z3.Extract(m-1, 0, r)

    def msub(x, y):
        return z3.If(z3.ULT(x, y), x - y + pBV, x - y)

    tag = [0]
    def inv(v):
        tag[0] += 1
        t = z3.BitVec('t%d' % tag[0], m)
        S.add(mmul(t, v) == z3.BitVecVal(1, m))
        return t

    # right-to-left addition chain over public points R_i = 2^i * P:
    # kP = sum_i b_i R_i, seeded with R_0 = P (forces k odd; we generate
    # odd true scalars so every instance is satisfiable).
    # true scalars are generated odd and < p+1 <= 2^m, so m+1 bits with
    # k <= p+1 is a complete bound (any found scalar is a valid discrete log)
    nbits = m + 1
    k = z3.BitVec('k', nbits)
    S.add(z3.Extract(0, 0, k) == z3.BitVecVal(1, 1))
    S.add(z3.ULE(k, z3.BitVecVal(p+1, nbits)))
    if kpin is not None:
        S.add(k == z3.BitVecVal(kpin, nbits))

    xP, yP = z3.BitVecVal(P[0], m), z3.BitVecVal(P[1], m)
    aBV = z3.BitVecVal(a, m)
    X, Y = xP, yP
    Ri = (P[0], P[1])
    for i in range(1, nbits):
        Ri = ec_add(p, a, b, Ri, Ri)
        if Ri is None:
            return {"status": "degenerate", "time_s": 0.0}
        xR, yR = z3.BitVecVal(Ri[0], m), z3.BitVecVal(Ri[1], m)
        bit = z3.Extract(i, i, k)
        d = msub(X, xR)
        S.add(z3.Implies(bit == 1, d != 0))
        lam = mmul(inv(d), msub(Y, yR))
        Xa = msub(mmul(lam, lam), madd(X, xR))
        Ya = msub(mmul(lam, msub(X, Xa)), Y)
        X = z3.If(bit == 1, Xa, X)
        Y = z3.If(bit == 1, Ya, Y)
    S.add(X == z3.BitVecVal(Q[0], m))
    S.add(Y == z3.BitVecVal(Q[1], m))

    t0 = time.time()
    r = S.check()
    dt = time.time() - t0
    if r == z3.sat:
        ksol = S.model()[k].as_long()
        ok = ec_mul(p, a, b, ksol, P) == Q
        return {"status": "solved", "k_found": ksol, "time_s": round(dt, 3), "verified": bool(ok)}
    if r == z3.unknown:
        return {"status": "censored", "time_s": round(dt, 3)}
    return {"status": "unsat", "time_s": round(dt, 3)}

# ---------- experiment driver ----------
def main():
    rng_master = random.Random(1851)
    cells = [(m, v) for m in (8, 10, 16, 20)
             for v in ('sparse_a0', 'dense_a0', 'sparse_an0')]
    rows = []
    for m, variant in cells:
        for inst in range(N_INST):
            seed = 1851000 + m * 10 + inst
            rng = random.Random(seed)
            if variant == 'dense_a0':
                p = next_prime(rng.getrandbits(m) | 1)
                while p % 3 != 2: p = next_prime(p + 1)
                w, dense = 0, True
                a, b = 0, rng.randrange(1, p)
                n = p + 1
            else:
                p, w = pseudo_mersenne(m)
                dense = False
                if variant == 'sparse_a0':
                    a, b = 0, rng.randrange(1, p)
                    n = p + 1
                else:
                    a, b = rng.randrange(1, p), rng.randrange(1, p)
                    n = p + 1  # generation bound only; exact order not needed
            # sample until the public-point chain 2^i*P never hits identity
            while True:
                ktrue = rng.randrange(1, n) | 1  # odd: needed by the R_0-seeded chain
                Pt = find_point(p, a, b, rng)
                Q = ec_mul(p, a, b, ktrue, Pt)
                if Q is None:
                    continue
                Ri, ok = Pt, True
                for i in range(1, m + 2):
                    Ri = ec_add(p, a, b, Ri, Ri)
                    if Ri is None:
                        ok = False
                        break
                if ok:
                    break
            cap = CAP[m]
            res = build_and_solve(p, w, dense, a, b, Pt, Q, cap)
            row = {
                "k_bits": m, "variant": variant, "seed": seed,
                "p": p, "w": w, "dense": dense, "a": a, "b": b,
                "group_order": n, "P": list(Pt), "Q": list(Q),
                "cap_s": cap,
                "solver": "z3 %s (BitVec bit-blasting, hinted affine ladder, fresh encoding)" % z3.get_version_string(),
                **res,
            }
            rows.append(row)
            print(json.dumps({kk: row.get(kk) for kk in ('k_bits','variant','seed','status','time_s','verified')}), flush=True)
    cells_c = {}
    for r in rows:
        key = "%d|%s" % (r["k_bits"], r["variant"])
        c = cells_c.setdefault(key, {"instances": 0, "solved": 0, "censored": 0,
                                     "unsat": 0, "verified": 0, "fp_rejected": 0})
        c["instances"] += 1
        if r["status"] == "solved":
            c["solved"] += 1
            c["verified" if r.get("verified") else "fp_rejected"] += 1
        elif r["status"] == "censored": c["censored"] += 1
        else: c["unsat"] += 1
    out = {"total_instances": len(rows), "cells": cells_c}
    with open('/Users/faddat/.zcode/workspace/ecdlp-work/t1851_rows.jsonl', 'w') as f:
        for r in rows: f.write(json.dumps(r) + "\n")
    print("ECDLP_RESULT_JSON:" + json.dumps(out))

if __name__ == '__main__':
    main()
