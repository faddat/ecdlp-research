"""Exact classical simulation of the Shor-type measurement for the discrete log on the abstract cyclic group Z/r.
Model: registers a,b in [0,q); state sum_{a,b}|a,b>|aP+bQ>, Q=[n]P, so the third register holds (a+n*b) mod r.
Measuring it gives c; the (a,b) state is uniform on S_c={a+n b=c mod r}; then QFT_q on both registers.
Exact distribution: P_n(j,k)=sum_c |sum_{S_c} w^(ja+kb)|^2 / q^4, w=exp(2 pi i/q).
Character-sum closed form (Parseval over c, indicator of S_c expanded in characters mod r):
  P_n(j,k) = 1/(r q^4) * sum_{s=0}^{r-1} Fej(j/q+s/r) * Fej(k/q+n s/r),  Fej(t)=|sum_{a<q} e^{2 pi i a t}|^2 = sin^2(pi q t)/sin^2(pi t).
This is a classical simulation of the quantum query model on toy groups; no claim about hardware or classical algorithms."""
import os
for _v in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS","NUMEXPR_NUM_THREADS"): os.environ[_v] = "1"
import json, math, sys, time
import numpy as np
def fej(q, theta):
    th = np.mod(theta, 1.0); den = np.sin(np.pi * th) ** 2; num = np.sin(np.pi * q * th) ** 2
    out = np.full(th.shape, float(q) * q); m = den > 1e-18; out[m] = num[m] / den[m]; return out
def fej_table(q, r):  # F[j,s] = Fej(j/q + s/r), exact integer arithmetic for the argument: (j*r + s*q)/(q*r)
    j = np.arange(q)[:, None]; s = np.arange(r)[None, :]; t = ((j * r + s * q) % (q * r)) / (q * r)
    return fej(q, t)
def dist_n(F, q, r, n):  # P_n as q x q array
    perm = (n * np.arange(r)) % r
    return (F @ F[:, perm].T) / (r * float(q) ** 4)
def statevec_dist(q, r, n):  # independent: literal 2D FFT of each S_c indicator
    a = np.arange(q)[:, None]; b = np.arange(q)[None, :]; cc = (a + n * b) % r; P = np.zeros((q, q))
    for c in range(r):
        X = np.fft.fft2((cc == c).astype(np.complex128)); P += np.abs(X) ** 2
    return P / float(q) ** 4
def decoder_table(q, r):  # n_hat(j,k) by rounding j r/q, k r/q to the nearest integers mod r; -1 if l_j = 0
    inv = np.zeros(r, dtype=np.int64)
    for x in range(1, r): inv[x] = pow(x, -1, r)
    l = np.floor(np.arange(q) * r / q + 0.5).astype(np.int64) % r
    lj = l[:, None]; lk = l[None, :]
    nh = (lk * inv[lj]) % r; nh = np.where(lj == 0, -1, nh); return nh, l
TIE_TOL = 1e-13
def prime_q(r):
    q = 1
    while q <= r * r: q *= 2
    assert r * r < q <= 4 * r * r; return q
def run_r(r, q, check_sv, topk=3):
    t0 = time.time(); F = fej_table(q, r); nh, l = decoder_table(q, r)
    res = []; tot_err = 0.0; sv_err = 0.0
    best = np.full((q, q), -1.0); ml = np.zeros((q, q), dtype=np.int16)
    for n in range(r):
        P = dist_n(F, q, r, n); tot_err = max(tot_err, abs(P.sum() - 1.0))
        if check_sv: sv_err = max(sv_err, float(np.abs(P - statevec_dist(q, r, n)).max()))
        best = np.maximum(best, P)
    # maximum-likelihood decoder (uniform prior over n): n_ml(j,k) = smallest n with P_n(j,k) >= max_n' P_n'(j,k) - TIE_TOL
    # (explicit absolute tolerance TIE_TOL = 1e-13 so that floating-point noise cannot decide ties); pass 2 runs n downwards.
    for n in range(r - 1, -1, -1):
        P = dist_n(F, q, r, n); ml[P >= best - TIE_TOL] = n
    del best
    out = []
    for n in range(r):
        Pn = dist_n(F, q, r, n)
        ok = (nh == n); s_round = float(Pn[ok].sum()); undefined = float(Pn[nh == -1].sum()); wrong = 1.0 - s_round - undefined
        s_ml = float(Pn[ml == n].sum())
        bad = ~ok; M = np.where(bad, Pn, 0.0).ravel(); idx = np.argpartition(-M, topk)[:topk]; idx = idx[np.argsort(-M[idx])]
        fails = [dict(j=int(i // q), k=int(i % q), p=float(M[i]), nhat=int(nh.ravel()[i])) for i in idx]
        out.append(dict(n=n, success_round=s_round, success_ml=s_ml, mass_undefined=undefined, mass_wrong=wrong, top_failures=fails,
                        n_outcomes_correct=int(ok.sum()), n_outcomes_wrong=int((bad & (nh != -1)).sum()), n_outcomes_undefined=int((nh == -1).sum())))
    return dict(r=r, q=q, rows=out, max_norm_err=tot_err, max_statevec_err=sv_err if check_sv else None, seconds=round(time.time() - t0, 2))
def run_exact_q_eq_r(r):  # q = r: enumerate the exact distribution; outcome (j,k) uniform on k = n j mod r
    rows = []
    for n in range(r):
        P = np.zeros((r, r))
        for c in range(r):
            S = np.zeros((r, r), dtype=complex)
            for b in range(r): S[(c - n * b) % r, b] = 1
            P += np.abs(np.fft.fft2(S)) ** 2
        P /= float(r) ** 4 * 1.0
        ok = 0.0; fails = []
        for j in range(r):
            for k in range(r):
                if P[j, k] > 1e-14:
                    nhat = -1 if j == 0 else (k * pow(j, -1, r)) % r
                    if nhat == n: ok += P[j, k]
                    else: fails.append((j, k, float(P[j, k])))
        rows.append(dict(n=n, success=float(ok), total=float(P.sum()), failing_outcomes=fails, support=int((P > 1e-14).sum())))
    return dict(r=r, q=r, rows=rows)
def main():
    primes = [5, 7, 11, 13, 17, 19, 23, 29, 31]; t0 = time.time(); R = dict(big=[], eq=[])
    for r in primes:
        R['big'].append(run_r(r, prime_q(r), check_sv=(r <= 13)))
        R['eq'].append(run_exact_q_eq_r(r))
    R['seconds'] = round(time.time() - t0, 1); return R
if __name__ == "__main__":
    R = main(); json.dump(R, open("results.json", "w"), separators=(",", ":"))
    for B, E in zip(R['big'], R['eq']):
        sr = [w['success_round'] for w in B['rows']]; sm = [w['success_ml'] for w in B['rows']]
        print(B['r'], B['q'], 'round min/mean', round(min(sr), 6), round(sum(sr) / len(sr), 6), 'ml min/mean', round(min(sm), 6), round(sum(sm) / len(sm), 6), 'q=r', round(min(w['success'] for w in E['rows']), 6), 1 - 1 / B['r'], 'err', B['max_norm_err'], B['max_statevec_err'], B['seconds'])
    print(R['seconds'])
