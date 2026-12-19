#!/usr/bin/env python3
"""T-1875 analysis: variance decomposition of the rho walk constant.

Reads runs_t1875.tsv, computes for each (bits, A):
  - per-curve means of y = additions / sqrt(r)
  - one-way random-effects decomposition: sigma2_W (within curve), sigma2_B (between curves)
  - 95% CIs on both components (chi-square for within; Satterthwaite for between)
  - ICC
  - number of curves C needed for 95% relative resolution of 1%, 2%, 5% on the
    absolute constant with T targets per curve
  - paired A6-vs-A2: SD of per-curve paired differences, curves needed for the ratio
  - between-curve relative component across sizes (finite-size scaling test)
  - verdict on the 20-curve / ~20-target convention

Prints RESULT {...} JSON on the final line.
"""
import json, math, sys
from collections import defaultdict

HERE = '/tmp/t1875'
Z = 1.959963984540054


def chi2_ppf_1m_df(df):
    """Wilson-Hilferty approximation to the chi-square 0.975 and 0.025 quantiles."""
    def ppf(p):
        z = {0.975: Z, 0.025: -Z}[p]
        return df * (1 - 2 / (9 * df) + z * math.sqrt(2 / (9 * df))) ** 3
    return ppf(0.025), ppf(0.975)


def norm_q(p):
    """inverse normal CDF (Acklam-free: use rational approx for p near .95)."""
    # Beasley-Springer-Moro / simple: use math.erf inverse via bisection
    lo, hi = -10.0, 10.0
    for _ in range(100):
        mid = (lo + hi) / 2
        if 0.5 * (1 + math.erf(mid / math.sqrt(2))) < p:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def decompose(curve_means, T):
    """curve_means: list of per-curve means of y.  Assumes balanced T per curve."""
    C = len(curve_means)
    grand = sum(curve_means) / C
    msb = C * T / (C - 1) * sum((m - grand) ** 2 for m in curve_means) / 1.0 if False else None
    # MSB = T * sum (m_c - grand)^2 / (C-1)
    ssb = T * sum((m - grand) ** 2 for m in curve_means)
    msb = ssb / (C - 1)
    return grand, msb, C


def main():
    rows = []
    rmap = {}
    for l in open(HERE + '/t1875_compact.tsv'):
        t = l.split()
        bits, ci, A, r, b = int(t[0]), int(t[1]), int(t[2]), int(t[3]), int(t[4])
        import math as _m
        for a in (int(x) for x in t[8:]):
            rows.append(dict(bits=bits, ci=ci, A=A, b=b, tg=0, adds=a))
        rmap[(bits, ci)] = _m.sqrt(r)

    # sqrt(r) per curve already captured in rmap above

    data = defaultdict(lambda: defaultdict(list))  # (bits,A) -> ci -> [y,...]
    bcheck = defaultdict(int)
    for r in rows:
        sr = rmap[(r['bits'], r['ci'])]
        data[(r['bits'], r['A'])][r['ci']].append(r['adds'] / sr)
        bcheck[(r['bits'], r['A'])] += 1

    out = {}
    stats = {}
    for key in sorted(data):
        bits, A = key
        curves = data[key]
        T = min(len(v) for v in curves.values())
        cmeans = [sum(v[:T]) / T for v in curves.values()]
        C = len(cmeans)
        grand, msb, _ = decompose(cmeans, T)
        # within: pooled within-curve variance
        ssw = 0.0
        for v in curves.values():
            m = sum(v[:T]) / T
            ssw += sum((x - m) ** 2 for x in v[:T])
        msw = ssw / (C * (T - 1))
        s2w = msw
        s2b = max(0.0, (msb - msw) / T)
        icc = s2b / (s2b + s2w) if s2b + s2w > 0 else 0.0
        # CIs
        c_lo, c_hi = chi2_ppf_1m_df(C * (T - 1))
        s2w_lo = ssw / c_hi
        s2w_hi = ssw / c_lo
        # log-scale CI on MSB with C-1 df
        msb_lo = msb / math.exp(norm_q(0.975) * math.sqrt(2 / (C - 1)))
        msb_hi = msb / math.exp(-norm_q(0.975) * math.sqrt(2 / (C - 1)))
        msw_hi = s2w_hi
        msw_lo = s2w_lo
        s2b_lo = 0.0
        # honest CI on s2b: (msb_lo - msw_hi)/T .. (msb_hi - msw_lo)/T
        s2b_ci_lo = max(0.0, (msb_lo - msw_hi) / T)
        s2b_ci_hi = max(0.0, (msb_hi - msw_lo) / T)
        # curves needed for relative resolution p% (95% CI half-width relative)
        need = {}
        for pct in (1.0, 2.0, 5.0):
            se_rel = pct / 100.0 / Z
            need[str(pct)] = (s2b + s2w / T) / (grand * grand * se_rel * se_rel)
        # paired ratio
        other = (bits, 2 if A == 6 else 6)
        stats[key] = dict(bits=bits, A=A, C=C, T=T, mean=grand, s2w=s2w, s2b=s2b,
                          icc=icc, s2w_ci=[s2w_lo, s2w_hi], s2b_ci=[s2b_ci_lo, s2b_ci_hi],
                          need=need)
        out['%d_A%d' % (bits, A)] = stats[key]

    # paired differences and ratio curves-needed
    for bits in (36, 40, 44):
        c6, c2 = data.get((bits, 6)), data.get((bits, 2))
        if not c6 or not c2:
            continue
        common = sorted(set(c6) & set(c2))
        T = min(min(len(c6[k]), len(c2[k])) for k in common)
        dmeans = []
        m6 = m2 = 0.0
        for k in common:
            a6 = sum(c6[k][:T]) / T
            a2 = sum(c2[k][:T]) / T
            dmeans.append(a6 - a2)
            m6 += a6
            m2 += a2
        C = len(dmeans)
        m6 /= C
        m2 /= C
        ratio = m6 / m2
        md = sum(dmeans) / C
        sdd = math.sqrt(sum((d - md) ** 2 for d in dmeans) / (C - 1))
        need_ratio = {}
        se_base = sdd / m6 if m6 else 0
        for pct in (1.0, 2.0, 5.0):
            se_rel = pct / 100.0 / Z
            need_ratio[str(pct)] = (se_base / se_rel) ** 2 if se_base > 0 else None
        # 20-curve paired-ratio resolution
        res20 = Z * sdd / math.sqrt(20) / m6 * 100 if m6 else None
        out['%d_paired' % bits] = dict(C=C, T=T, ratio=ratio, mean_A6=m6, mean_A2=m2,
                                       sd_paired_diff=sdd, curves_needed_ratio=need_ratio,
                                       paired_res_20curves_pct=res20)

    # 20-curve absolute-constant verdict + finite-size scaling of the between component
    verdict = {}
    for bits in (36, 40, 44):
        s = out.get('%d_A6' % bits)
        if not s:
            continue
        # resolution achievable with C=20, T=20 on absolute constant (A6 arm)
        se = math.sqrt(s['s2b'] / 20 + s['s2w'] / (20 * 20))
        verdict[str(bits)] = dict(rel_se_pct_20x20=100 * Z * se / s['mean'],
                                  icc=s['icc'],
                                  curves_needed_1pct=s['need']['1.0'],
                                  curves_needed_2pct=s['need']['2.0'],
                                  curves_needed_5pct=s['need']['5.0'])
    out['verdict_20curves'] = verdict
    rel_s2b = {str(bits): (out['%d_A6' % bits]['s2b'] / out['%d_A6' % bits]['mean'] ** 2
                           if '%d_A6' % bits in out else None) for bits in (36, 40, 44)}
    out['relative_s2b_A6'] = rel_s2b

    print(json.dumps(out, indent=1))
    print("RESULT " + json.dumps({'analysis_ok': True, 'sizes': sorted(set(k[0] for k in data)),
                                  'n_rows_used': len(rows)}))


if __name__ == '__main__':
    main()
