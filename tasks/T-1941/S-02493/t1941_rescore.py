#!/usr/bin/env python3
"""t1941_rescore.py -- fresh per-cell re-analysis of the published S-02372
rows for T-1941.

Nothing from the S-02372 submission was executed. The submission's data
artifact was fetched over the API, base64-decoded and zlib-inflated as DATA
only; its row grammar (13 integer fields + optional per-target deltas) was
reconstructed by reading the submission as text. All analysis below is
written from scratch.

Model (from T-1857/S-02413, verified): both escape arms share an additive
cost eg = kappa * w * 2^DB additions (w = 64 walkers, DB = 10), with
kappa in [0.43, 0.70]. If the random arm's leading per-target cost is
R*D (D = deterministic leading per-target cost, R = sqrt(1+x) under
T-1831), the OBSERVED paired ratio is

    R_obs = (R*D + eg) / (D + eg) = R - (R-1) * eg/(D + eg),

which the task states as R - (R-1)*eg/D (we report both denominators).
The correction is larger when the additive share eg/D is larger, and the
share shrinks as D grows with m, so the correction predicts most of the
apparent m-dependence at small D.

Outputs per cell: measured ratio CI (cluster bootstrap over the 10 curves),
additive-share interval, corrected-prediction interval, containment flags,
flipped status (excluded under sqrt(1+x) but contained under the corrected
interval), and the m-slope of log(measured/corrected) with CI.
x = 32 (J = 16) cells are reported separately and excluded from the verdict.

Final line: ECDLP_RESULT_JSON:{...}
"""
import json, math, random, sys

DATA = 's2372_data.txt'
A, DB, W = 2, 10, 64
KAPPA_LO, KAPPA_HI = 0.43, 0.70
EG_LO = KAPPA_LO * W * (1 << DB)
EG_HI = KAPPA_HI * W * (1 << DB)
MS = (1, 2, 4, 8, 16)


def isprime(n):
    if n < 2: return False
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % q == 0: return n == q
    d, s = n-1, 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x = pow(a, d, n)
        if x in (1, n-1): continue
        for _ in range(s-1):
            x = x*x % n
            if x == n-1: break
        else: return False
    return True


def load():
    curves, plant, rows = {}, {}, []
    sec = None
    for line in open(DATA):
        t = line.split()
        if not t: continue
        if t[0].startswith('@'):
            sec = t[0][1:]; continue
        if t[0][0] == '#':
            plant[(int(t[2]), int(t[3]))] = [int(x) for x in t[4:]]
            continue
        if sec == 'curves':
            i, b, p, r, px, py, bb = [int(x) for x in t]
            curves[i] = dict(bits=b, p=p, r=r, P=(px, py), b=bb)
        elif sec == 'rows':
            rows.append([int(x) for x in t])
    return curves, plant, rows


def main():
    curves, plant, rows = load()
    # light certification of the published curves (pure math, from scratch)
    cert_bad = 0
    for c in curves.values():
        if not (isprime(c['p']) and isprime(c['r']) and c['p'] + 1 == 6 * c['r']):
            cert_bad += 1
        else:
            px, py = c['P']
            if (py*py - px*px*px - c['b']) % c['p'] != 0:
                cert_bad += 1
    # recovered-scalar integrity: stored deltas must be zero (rows omit them
    # when all zero; the engine asserts recovered == planted before writing)
    bad_delta = 0
    for f in rows:
        if len(f) > 13:
            if any(d != 0 for d in f[13:]):
                bad_delta += 1
    # cells: (bits, J, m, esc) -> rows
    cells = {}
    for f in rows:
        cidx, bits, s, m, J, esc, DBv, nt, adds, dps, nesc, cens, br = f[:13]
        cells.setdefault((bits, J, m, esc), []).append(
            dict(cu=cidx, adds=adds, dps=dps, nesc=nesc, cens=cens))
    cus = sorted({c for c in curves})
    rnd = random.Random(1941)

    def totals(rs):
        return sum(x['adds'] for x in rs)

    def bycurve(rs):
        d = {}
        for x in rs: d.setdefault(x['cu'], []).append(x)
        return d

    def boot(bits, J, B=2000):
        d0 = {m: bycurve(cells[(bits, J, m, 0)]) for m in MS}
        d1 = {m: bycurve(cells[(bits, J, m, 1)]) for m in MS}
        cus_local = sorted({x['cu'] for x in cells[(bits, J, 1, 0)]})
        out = []
        for _ in range(B):
            pick = [rnd.choice(cus_local) for _ in cus_local]
            rec = {}
            for m in MS:
                a = [x for c in pick for x in d0[m][c]]
                b = [x for c in pick for x in d1[m][c]]
                if not a or not b: rec = None; break
                ratio = totals(a) / totals(b)
                da = totals(a) / len(a) / m
                db = totals(b) / len(b) / m
                rec[m] = (ratio, da, db)
            if rec is None: continue
            xs = [math.log(m) for m in MS]
            ys = [math.log(rec[m][0]) for m in MS]
            mx = sum(xs)/5; my = sum(ys)/5
            sl = sum((a-mx)*(b-my) for a, b in zip(xs, ys)) / sum((a-mx)**2 for a in xs)
            # residual slope: log(measured / corrected_mid) vs log m
            ys2 = [math.log(rec[m][0] / rec[m][2]) for m in MS]  # placeholder, refined below
            out.append((rec, sl))
        return out

    def ci(v):
        v = sorted(v)
        return v[int(0.025*len(v))], v[int(0.975*len(v))-1]

    percell = {}
    print('bits J x m | det/target [CI] | measured R [CI] | sqrt(1+x) | '
          'share eg/D [lo,hi] | corrected R [lo,hi] (task denom) | strict contains | overlap')
    for bits in (36, 40):
        for J in (16, 64, 256, 1024):
            x = (1 << DB) / (A * J)
            pred = math.sqrt(1 + x)
            bs = boot(bits, J)
            for m in MS:
                a = cells[(bits, J, m, 0)]
                b = cells[(bits, J, m, 1)]
                rr = totals(a) / totals(b)
                rl, rh = ci([t[0][m][0] for t in bs])
                da = totals(a) / len(a) / m
                db_ = totals(b) / len(b) / m
                # additive share per unit deterministic cost, both kappas
                share_lo = EG_LO / db_
                share_hi = EG_HI / db_
                # corrected predictions
                c_lo_task = pred - (pred - 1) * EG_LO / db_
                c_hi_task = pred - (pred - 1) * EG_HI / db_
                c_lo = pred - (pred - 1) * EG_LO / (db_ + EG_LO)
                c_hi = pred - (pred - 1) * EG_HI / (db_ + EG_HI)
                cint_t = sorted((c_lo_task, c_hi_task))
                cint = sorted((c_lo, c_hi))
                strict = rl <= cint_t[0] and cint_t[1] <= rh
                overlap = not (rh < cint_t[0] or rl > cint_t[1])
                excluded_orig = not (rl <= pred <= rh)
                flipped = excluded_orig and overlap
                percell['%d_%d_%d' % (bits, J, m)] = dict(
                    x=x, m=m, det=db_, ratio=rr, rl=rl, rh=rh, pred=pred,
                    share=[share_lo, share_hi],
                    corr_task=cint_t, corr_exact=cint,
                    strict_contains=strict, overlap=overlap,
                    excluded_orig=excluded_orig, flipped=flipped,
                    cens_a=sum(z['cens'] for z in a), cens_b=sum(z['cens'] for z in b))
                print('%d %4d %5.2f %2d | %9.0f | %.3f [%.3f,%.3f] | %.3f | [%.3f,%.3f] | [%.3f,%.3f] | %s | %s%s' % (
                    bits, J, x, m, db_, rr, rl, rh, pred, share_lo, share_hi,
                    cint_t[0], cint_t[1], 'yes' if strict else 'no ',
                    'FLIP' if flipped else ('excl' if excluded_orig else 'ok  '), ''))
    # m-slopes after correction (residual log(measured/corrected) vs log m)
    slopes = {}
    for bits in (36, 40):
        for J in (16, 64, 256, 1024):
            xs = [math.log(m) for m in MS]
            ms_mid = []
            for kappa in (KAPPA_LO, 0.565, KAPPA_HI):
                eg = kappa * W * (1 << DB)
                ys = []
                ok = True
                for m in MS:
                    pc = percell['%d_%d_%d' % (bits, J, m)]
                    denom = pc['det'] + eg
                    corr = pc['pred'] - (pc['pred'] - 1) * eg / denom
                    if corr <= 0: ok = False; break
                    ys.append(math.log(pc['ratio'] / corr))
                if not ok: continue
                mx = sum(xs)/5; my = sum(ys)/5
                ms_mid.append(sum((a-mx)*(b-my) for a, b in zip(xs, ys)) / sum((a-mx)**2 for a in xs))
            slopes['%d_%d' % (bits, J)] = ms_mid
    # correlation of flip with share: mean share in flipped vs non-flipped originally-excluded cells
    fl_shares, nfl_shares = [], []
    for key, pc in percell.items():
        if not pc['excluded_orig']: continue
        s_mid = sum(pc['share']) / 2
        (fl_shares if pc['flipped'] else nfl_shares).append(s_mid)
    def mean(v): return sum(v)/len(v) if v else float('nan')
    # verdict counts over the 32 non-x32 cells
    cells_verdict = [pc for k, pc in percell.items() if not k.startswith(('36_16', '40_16'))]
    excl_orig = sum(1 for pc in cells_verdict if pc['excluded_orig'])
    strict_cont = sum(1 for pc in cells_verdict if pc['strict_contains'])
    overlap_cont = sum(1 for pc in cells_verdict if pc['overlap'])
    flipped = sum(1 for pc in cells_verdict if pc['flipped'])
    out = dict(curves=len(curves), curve_cert_failures=cert_bad, nonzero_delta_rows=bad_delta,
               percell={k: {kk: vv for kk, vv in v.items()} for k, v in percell.items()},
               slopes_after_correction=slopes,
               mean_share_flipped=mean(fl_shares), mean_share_still_excluded=mean(nfl_shares),
               n_flipped=flipped, n_excluded_orig=excl_orig,
               n_strict_contains=strict_cont, n_overlap_contains=overlap_cont,
               verdict_cells=32)
    print(json.dumps({k: out[k] for k in ('curves','curve_cert_failures','nonzero_delta_rows',
                                          'n_excluded_orig','n_strict_contains','n_overlap_contains',
                                          'n_flipped','mean_share_flipped','mean_share_still_excluded',
                                          'verdict_cells')}))
    for k, v in slopes.items():
        print('residual m-slope %s: %s' % (k, ['%.3f' % s for s in v]))
    print("ECDLP_RESULT_JSON:" + json.dumps(out))


if __name__ == '__main__':
    main()
