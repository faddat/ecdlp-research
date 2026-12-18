"""Spectral optimisation of an s-element step set on Z/rZ for large r (active-set coordinate descent). Uses numpy."""
import numpy as np

def full_F(S, r):
    ind = np.zeros(r); ind[list(S)] = 1.0
    return np.fft.rfft(ind)[1:(r - 1) // 2 + 1]  # xi = 1..(r-1)/2, |F_{-xi}| = |F_xi|

def lam_of(S, r): return float(np.abs(full_F(S, r)).max()) / len(S)

def optimize_active(rng, r, s, S0, rounds=60, cand=600, frac=0.75, tries=3):
    h = (r - 1) // 2
    xi = np.arange(1, h + 1, dtype=np.int64)
    S = list(S0); F = full_F(S, r); m = float(np.abs(F).max())
    def e_full(x): return np.exp(-2j * np.pi * (((x * xi) % r) / r))
    hist = [m / s]
    for rd in range(rounds):
        A = np.nonzero(np.abs(F) >= frac * m)[0]
        xiA = xi[A]; FA = F[A]
        improved = False
        for i in rng.permutation(s):
            a = S[i]
            FaA = FA - np.exp(-2j * np.pi * (((a * xiA) % r) / r))
            bs = rng.integers(1, r, size=cand)
            bs = np.array([int(b) for b in bs if int(b) not in S], dtype=np.int64)
            val = np.empty(len(bs))
            for c0 in range(0, len(bs), 200):
                cb = bs[c0:c0 + 200]
                M = FaA[None, :] + np.exp(-2j * np.pi * (((cb[:, None] * xiA[None, :]) % r) / r))
                val[c0:c0 + 200] = np.abs(M).max(axis=1)
            order = np.argsort(val)[:tries]
            for k in order:
                if val[k] >= m * 0.999: break
                b = int(bs[k]); Fn = F - e_full(a) + e_full(b); mn = float(np.abs(Fn).max())
                if mn < m - 1e-9:
                    S[i] = b; F = Fn; m = mn; improved = True
                    A = np.nonzero(np.abs(F) >= frac * m)[0]; xiA = xi[A]; FA = F[A]
                    break
        hist.append(m / s)
        if not improved: break
    # exact recompute for the final set to avoid drift
    return sorted(S), lam_of(S, r)
