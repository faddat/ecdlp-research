#!/usr/bin/env python3
"""T-1895: exact finite-J deficit rho(k,J) of lag-2k negation-walk cycle coefficients in the iid sequence model.
Model: n=2k steps, jump indices j_i iid uniform on [0,J), signs s_i iid uniform +-1 (s_i = product of the later canonicalization signs).
The window closes iff for every index value the signed sum of the s_i is 0. 'Clean' = no proper contiguous window (even length) closes.
Rate = N_k * 2^-k * J^-k * rho(k,J) with N_k the number of connected chord diagrams (1,1,4,27,248,2830)."""
import itertools, math, json, random
from fractions import Fraction

K6 = None  # filled below from a one-off run of table(6) (precomputed, ~12 min in pure Python)

def even_partitions(n):
    res = []; lab = [0] * n
    def rec(i, m, cnt):
        if i == n:
            if all(c % 2 == 0 for c in cnt): res.append(tuple(lab))
            return
        if sum(c % 2 for c in cnt) > n - i: return
        for b in range(m + 1):
            lab[i] = b
            if b == m: cnt.append(1)
            else: cnt[b] += 1
            rec(i + 1, m + (b == m), cnt)
            if b == m: cnt.pop()
            else: cnt[b] -= 1
    rec(0, 0, [])
    return res

def clean_signs(lab):
    n = len(lab); nb = max(lab) + 1
    blocks = [[i for i in range(n) if lab[i] == b] for b in range(nb)]
    per = [list(itertools.combinations(bl, len(bl) // 2)) for bl in blocks]
    cnt = 0; sg = [0] * n
    for choice in itertools.product(*per):
        for b, plus in enumerate(choice):
            ps = set(plus)
            for i in blocks[b]: sg[i] = 1 if i in ps else -1
        ok = True
        for a in range(n):
            if not ok: break
            sums = [0] * nb
            for e in range(a, n):
                sums[lab[e]] += sg[e]
                if (a, e) != (0, n - 1) and (e - a) % 2 == 1 and not any(sums):
                    ok = False; break
        if ok: cnt += 1
    return cnt

def table(k):
    agg = {}
    for lab in even_partitions(2 * k):
        c = clean_signs(lab)
        if c: agg[max(lab) + 1] = agg.get(max(lab) + 1, 0) + c
    return agg

def falling(J, b):
    r = 1
    for i in range(b): r *= (J - i)
    return r

def rho(k, J, agg):
    N = agg[k] // 2 ** k
    return sum(Fraction(c * falling(J, b), J ** (2 * k)) for b, c in agg.items()) * Fraction((2 * J) ** k, 2 ** (2 * k) * N)

def L(k, J, agg):  # -J ln rho
    r = rho(k, J, agg)
    return -J * math.log1p(-float(1 - r))

def mc(k, J, nsamp, seed):
    rng = random.Random(seed); n = 2 * k; hits = 0
    for _ in range(nsamp):
        j = [rng.randrange(J) for _ in range(n)]; s = [rng.choice((-1, 1)) for _ in range(n)]
        full = None; ok = True
        for a in range(n):
            sums = {}
            for e in range(a, n):
                sums[j[e]] = sums.get(j[e], 0) + s[e]
                if (e - a) % 2 == 1 and not any(sums.values()):
                    if (a, e) == (0, n - 1): full = True
                    else: ok = False; break
            if not ok: break
        if ok and full: hits += 1
    return hits

def ols(xs, ys):
    n = len(xs); mx = sum(xs) / n; my = sum(ys) / n
    b = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs)
    return my - b * mx, b

def main():
    aggs = {k: table(k) for k in range(2, 6)}
    if K6: aggs[6] = {int(a): c for a, c in K6}
    N = {k: aggs[k][k] // 2 ** k for k in aggs}
    assert [N[k] for k in range(2, 6)] == [1, 4, 27, 248] and (6 not in N or N[6] == 2830), N
    print("N_k (connected chord diagrams)", N)
    # monte carlo cross-check of the exact counting
    for (k, J, ns) in ((2, 8, 600000), (3, 8, 1500000)):
        h = mc(k, J, ns, 1895 + k)
        pred = float(rho(k, J, aggs[k]) * N[k] / (2 * J) ** k)
        print(f"MC k={k} J={J}: rate {h / ns:.6f} +- {math.sqrt(h) / ns:.6f}  exact {pred:.6f}  z={(h - pred * ns) / math.sqrt(h):+.2f}")
        assert abs(h - pred * ns) < 4 * math.sqrt(h)
    Js = (8, 16, 24, 32, 64, 128, 10 ** 6)
    print("exact rho(k,J) and -J ln rho")
    res = {}
    for k in sorted(aggs):
        row = []
        for J in Js:
            r = float(rho(k, J, aggs[k])); row.append((J, r, L(k, J, aggs[k])))
        res[k] = row
        print(" k=%d" % k, " ".join("J=%d:%.4f/%.3f" % (J, r, l) for J, r, l in row))
    ks = sorted(aggs)
    print("J-drift of -J ln rho (max/min over J=8..64):", {k: round(max(l for J, r, l in res[k] if J <= 64) / min(l for J, r, l in res[k] if J <= 64), 3) for k in ks})
    print("fit -J ln rho = alpha*k(k-1)+beta per J (k=2..%d):" % ks[-1])
    fits = {}
    for i, J in enumerate(Js):
        be, al = ols([k * (k - 1) for k in ks], [res[k][i][2] for k in ks])
        fits[J] = (al, be)
        resid = max(abs(res[k][i][2] - al * k * (k - 1) - be) for k in ks)
        print("  J=%-8d alpha=%.4f beta=%+.3f max resid %.3f" % (J, al, be, resid))
    H = lambda k, J: math.exp(-(0.2468 * k * (k - 1) - 0.251) / J)
    print("pre-registered predictions vs exact:")
    preds = []
    for (k, J) in ((4, 8), (4, 16), (4, 24), (5, 64), (6, 64), (6, 16)):
        if k in aggs:
            ex = float(rho(k, J, aggs[k])); preds.append((k, J, round(H(k, J), 3), round(ex, 3)))
            print("  rho(%d,%d): H %.3f exact %.4f ratio of -J ln rho %.2f" % (k, J, H(k, J), ex, (-J * math.log(ex)) / (-J * math.log(H(k, J)))))
    print("S-02401 J=32 data (rho k=2..6 = .984 .966 .925 .866 .796) vs exact at J=32 and J=64:")
    for k, m in zip(range(2, 7), (.984, .966, .925, .866, .796)):
        if k in aggs: print("  k=%d meas %.3f exact(J=32) %.4f exact(J=64) %.4f" % (k, m, float(rho(k, 32, aggs[k])), float(rho(k, 64, aggs[k]))))
    Linf = {k: res[k][-1][2] for k in ks}
    print("limit J->inf of -J ln rho:", {k: round(v, 4) for k, v in Linf.items()}, " ratio to k(k-1)/2:", {k: round(Linf[k] / (k * (k - 1) / 2), 3) for k in ks}, " ratio to k:", {k: round(Linf[k] / k, 3) for k in ks})
    out = {"N": [N[k] for k in ks], "rho_4_8": round(float(rho(4, 8, aggs[4])), 4), "rho_4_16": round(float(rho(4, 16, aggs[4])), 4),
           "rho_5_64": round(float(rho(5, 64, aggs[5])), 4), "alpha_J64": round(fits[64][0], 3), "alpha_inf": round(fits[10 ** 6][0], 3), "beta_inf": round(fits[10 ** 6][1], 3)}
    if 6 in aggs: out["rho_6_64"] = round(float(rho(6, 64, aggs[6])), 4)
    print(json.dumps(out))
main()
