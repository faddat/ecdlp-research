#!/usr/bin/env python3
"""T-1618 verifier. Stdlib only, deterministic, no network.

Re-certifies the 44- and 48-bit j=0 instance sets, re-checks every recovered scalar by an
independent [k]P == Q multiplication, and recomputes every cell statistic from the raw run
records:
  cost        = additions / sqrt(r), pooled as a ratio of sums over the cell's instances
  DB ratio    = cost(DB) / cost(baseline DB) within one J, on identical instances
  interaction = (DB ratio at J=256) / (DB ratio at J=1024)
  cap ratio   = cost(trail cap 64*2^DB) / cost(trail cap 8*2^DB), near 1 means cap-free
  end-game    = w*2^DB/sqrt(r), the parameter-free prediction for the DP-density term: the
                w walkers each carry an unfinished trail of mean length 2^DB when the useful
                collision is found, so cost(DB) - cost(DB') = w*(2^DB - 2^DB')/sqrt(r)
Ratios are reported under three estimators (ratio of sums, mean of per-instance ratios,
median of per-instance ratios) so that no conclusion rests on the choice of estimator.
Confidence intervals are paired cluster bootstraps: curves are resampled jointly for the
numerator and the denominator, so the pairing is preserved. ok is computed, never stored.
"""
import json, math, base64, zlib, os, sys, random

NF_HEAD, NLAG = 10, 15
BASE_DB = {44: 10, 48: 12}
JS = (256, 1024)
A = 6
BOOT = 4000
WALKERS = {'main': 16, 'capctl': 16, 'capctl2': 16, 'w64': 64}
SEED_MATCHED = {'main': True, 'capctl': False, 'capctl2': True, 'w64': True}

def is_prime(n):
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

def isqrt(n):
    x = int(n ** 0.5) + 2
    while x*x > n: x -= 1
    return x

def ops(p):
    def add(P, Q):
        if P is None: return Q
        if Q is None: return P
        x1, y1 = P; x2, y2 = Q
        if x1 == x2:
            if (y1 + y2) % p == 0: return None
            lam = 3*x1*x1 % p * pow(2*y1 % p, -1, p) % p
        else:
            lam = (y2 - y1) % p * pow((x2 - x1) % p, -1, p) % p
        x3 = (lam*lam - x1 - x2) % p
        return (x3, (lam*(x1 - x3) - y1) % p)
    def mul(k, P):
        R = None
        while k:
            if k & 1: R = add(R, P)
            P = add(P, P); k >>= 1
        return R
    return add, mul

def certify(inst, bits, checks):
    p, b, r, beta, lam = inst['p'], inst['b'], inst['r'], inst['beta'], inst['lam']
    add, mul = ops(p)
    P = (inst['Px'], inst['Py']); Q = (inst['Qx'], inst['Qy'])
    checks.append(is_prime(p) and p % 3 == 1)
    checks.append(is_prime(r))
    checks.append((27*b*b) % p != 0)
    checks.append((P[1]*P[1] - P[0]**3 - b) % p == 0)
    checks.append((Q[1]*Q[1] - Q[0]**3 - b) % p == 0)
    checks.append(mul(r, P) is None)
    checks.append(abs(r - (p+1)) <= 2*isqrt(p) + 1 and r > 4*isqrt(p))
    checks.append(p.bit_length() == bits and r.bit_length() == bits)
    checks.append(pow(beta, 3, p) == 1 and beta != 1)
    checks.append((lam*lam + lam + 1) % r == 0)
    checks.append(mul(lam, P) == (beta * P[0] % p, P[1]))

def ratio_estimators(num, den):
    """num, den: {instance -> cost} on the same instance keys."""
    keys = sorted(set(num) & set(den))
    ros = sum(num[k] for k in keys) / sum(den[k] for k in keys)
    per = sorted(num[k] / den[k] for k in keys)
    mean = sum(per) / len(per)
    mid = len(per) // 2
    med = per[mid] if len(per) % 2 else 0.5*(per[mid-1] + per[mid])
    return ros, mean, med, len(keys)

def boot_ratio(num, den, curve_of, seed, B=BOOT):
    """Paired cluster bootstrap of the ratio of sums: resample curves, keep the pairing."""
    keys = sorted(set(num) & set(den))
    by_curve = {}
    for k in keys:
        by_curve.setdefault(curve_of[k], []).append(k)
    cs = sorted(by_curve)
    rng = random.Random(seed)
    out = []
    for _ in range(B):
        sn = sd = 0.0
        for _ in range(len(cs)):
            c = cs[rng.randrange(len(cs))]
            for k in by_curve[c]:
                sn += num[k]; sd += den[k]
        out.append(sn / sd)
    out.sort()
    return out[int(0.025*B)], out[int(0.975*B)]

def boot_mean_cost(cost, curve_of, seed, B=BOOT):
    by_curve = {}
    for k in cost: by_curve.setdefault(curve_of[k], []).append(k)
    cs = sorted(by_curve); rng = random.Random(seed)
    out = []
    for _ in range(B):
        s = 0.0; n = 0
        for _ in range(len(cs)):
            c = cs[rng.randrange(len(cs))]
            for k in by_curve[c]: s += cost[k]; n += 1
        out.append(s / n)
    out.sort()
    return out[int(0.025*B)], out[int(0.975*B)]

def boot_excess(n1, d1, n2, d2, curve_of, seed, B=BOOT):
    """CI for ((sum n2/sum d2) - 1) / ((sum n1/sum d1) - 1), the ratio of the two excesses."""
    keys = sorted(set(n1) & set(d1) & set(n2) & set(d2))
    by_curve = {}
    for k in keys: by_curve.setdefault(curve_of[k], []).append(k)
    cs = sorted(by_curve); rng = random.Random(seed)
    out = []
    for _ in range(B):
        a = b = c = d = 0.0
        for _ in range(len(cs)):
            cc = cs[rng.randrange(len(cs))]
            for k in by_curve[cc]:
                a += n1[k]; b += d1[k]; c += n2[k]; d += d2[k]
        e1 = a/b - 1.0; e2 = c/d - 1.0
        if e1 != 0: out.append(e2/e1)
    out.sort()
    return out[int(0.025*len(out))], out[int(0.975*len(out))]

def boot_interaction(n1, d1, n2, d2, curve_of, seed, B=BOOT):
    """CI for (sum n1/sum d1) / (sum n2/sum d2); curves resampled once for all four cells."""
    keys = sorted(set(n1) & set(d1) & set(n2) & set(d2))
    by_curve = {}
    for k in keys: by_curve.setdefault(curve_of[k], []).append(k)
    cs = sorted(by_curve); rng = random.Random(seed)
    out = []
    for _ in range(B):
        a = b = c = d = 0.0
        for _ in range(len(cs)):
            cc = cs[rng.randrange(len(cs))]
            for k in by_curve[cc]:
                a += n1[k]; b += d1[k]; c += n2[k]; d += d2[k]
        out.append((a/b) / (c/d))
    out.sort()
    return out[int(0.025*B)], out[int(0.975*B)]

def load(paths=None):
    here = os.path.dirname(os.path.abspath(__file__))
    blob = os.path.join(here, 'data.b64')
    if paths is None and os.path.exists(blob):
        d = json.loads(zlib.decompress(base64.b64decode(open(blob,'rb').read())))
        runs = [list(t) for t in zip(*d['cols'])]      # columns back into rows
        return {44: d['inst44'], 48: d['inst48']}, runs
    s = {44: json.load(open(paths[0]))['instances'], 48: json.load(open(paths[1]))['instances']}
    return s, [l.rstrip('\n').split('\t') for l in open(paths[2])]

def main(paths=None):
    SETS, runs = load(paths)
    checks = [len(SETS[44]) >= 200, len(SETS[48]) >= 200]
    for bits in (44, 48):
        for inst in SETS[bits]: certify(inst, bits, checks)

    cells = {}; bad = 0; cens = 0; nrows = 0
    for t in runs:
        tag = t[0]; bits = int(t[1]); J = int(t[2]); DB = int(t[3]); capm = int(t[4])
        idx = int(t[5]); curve = int(t[6]); okflag = int(t[7]); r = int(t[8])
        f = [int(v) for v in t[NF_HEAD:]]
        solved, k, adds, dps, entries, useless, esc, capped, restarts, degen = f[:10]
        lagc = f[10:10+NLAG]; lage = f[10+NLAG:10+2*NLAG]
        inst = SETS[bits][idx]
        _, mul = ops(inst['p'])
        good = (solved == 1 and mul(k, (inst['Px'], inst['Py'])) == (inst['Qx'], inst['Qy'])
                and k == inst['n'])
        checks.append(good == bool(okflag))
        if not good: bad += 1
        if solved != 1: cens += 1
        nrows += 1
        key = (tag, bits, J, DB, capm)
        C = cells.setdefault(key, {'cost': {}, 'curve_of': {}, 'adds': 0, 'entries': 0,
                                   'useless': 0, 'esc': 0, 'capped': 0, 'restarts': 0,
                                   'degen': 0, 'dps': 0, 'cens': 0, 'n': 0,
                                   'lagc': [0]*NLAG, 'lage': [0]*NLAG})
        C['cost'][idx] = adds / math.sqrt(r); C['curve_of'][idx] = curve
        C['invsqrtr'] = C.get('invsqrtr', 0.0) + 1.0/math.sqrt(r)
        C['adds'] += adds; C['entries'] += entries; C['useless'] += useless
        C['esc'] += esc; C['capped'] += capped; C['restarts'] += restarts
        C['degen'] += degen; C['dps'] += dps; C['n'] += 1
        if solved != 1: C['cens'] += 1
        for i in range(NLAG): C['lagc'][i] += lagc[i]; C['lage'][i] += lage[i]

    cellrows = []
    for key in sorted(cells):
        tag, bits, J, DB, capm = key
        C = cells[key]
        cost = sum(C['cost'].values()) / C['n']
        w = WALKERS[tag]
        endgame = w * (1 << DB) * C['invsqrtr'] / C['n']
        dwell_num = sum(C['lagc'][i] for i in range(NLAG) if i + 2 > 4)
        dwell_den = sum(C['lage'][i] for i in range(NLAG) if i + 2 > 4)
        lo, hi = boot_mean_cost(C['cost'], C['curve_of'], 1618 + bits*7 + J + DB*3 + capm)
        per1e5 = lambda v: round(v * 1e5 / C['adds'], 3)
        cellrows.append({
            'tag': tag, 'bits': bits, 'J': J, 'DB': DB, 'capmult': capm, 'walkers': w,
            'x_escapes_per_trail': round((1 << DB)/float(A*J), 4), 'runs': C['n'],
            'endgame_cost_term': round(endgame, 5),
            'unescaped_dwell_per_entry': (round(dwell_num/dwell_den, 1) if dwell_den else None),
            'trail_cap': capm << DB,
            'cap_waste_fraction': round(C['capped'] * (capm << DB) / C['adds'], 5),
            'unescaped_entries_per_run': round(dwell_den / C['n'], 4),
            'unescaped_waste_fraction': round(dwell_num / C['adds'], 6),
            'solves': C['n'] - C['cens'], 'censored': C['cens'],
            'cost': round(cost, 4), 'cost_ci': [round(lo, 4), round(hi, 4)],
            'overhead_vs_sqrt_pi_2A': round(cost / math.sqrt(math.pi/(2*A)), 4),
            'mean_dp_table_size': round(C['entries'] / C['n'], 1),
            'mean_dps_per_run': round(C['dps'] / C['n'], 1),
            'useless_collisions': C['useless'],
            'capped_per_run': round(C['capped'] / C['n'], 3),
            'restarts_per_run': round(C['restarts'] / C['n'], 3),
            'degenerate_adds': C['degen'],
            'escapes_per_1e5': per1e5(C['esc']),
            'cycle_detections_per_1e5_by_lag': {str(i+2): per1e5(C['lagc'][i])
                                                for i in range(NLAG) if C['lagc'][i]},
            'cycle_entries_per_1e5_by_lag': {str(i+2): per1e5(C['lage'][i])
                                             for i in range(NLAG) if C['lage'][i]},
            'additions_total': C['adds']})

    def cell(tag, bits, J, DB, capm=8): return cells.get((tag, bits, J, DB, capm))

    dbratios = []
    for bits in (44, 48):
        base = BASE_DB[bits]
        for J in JS:
            Cb = cell('main', bits, J, base)
            if not Cb: continue
            for DB in (base-2, base, base+2):
                Cn = cell('main', bits, J, DB)
                if not Cn: continue
                ros, mean, med, npair = ratio_estimators(Cn['cost'], Cb['cost'])
                lo, hi = boot_ratio(Cn['cost'], Cb['cost'], Cb['curve_of'],
                                    5000 + bits*11 + J + DB)
                dbratios.append({'bits': bits, 'J': J, 'DB': DB, 'baseline_DB': base,
                                 'paired_instances': npair,
                                 'ratio_of_sums': round(ros, 4),
                                 'ratio_ci': [round(lo, 4), round(hi, 4)],
                                 'mean_of_ratios': round(mean, 4),
                                 'median_of_ratios': round(med, 4),
                                 'max_estimator_spread': round(max(ros, mean, med) -
                                                               min(ros, mean, med), 4)})
    jratios = []
    for bits in (44, 48):
        for DB in (BASE_DB[bits]-2, BASE_DB[bits], BASE_DB[bits]+2):
            Ca, Cb = cell('main', bits, 1024, DB), cell('main', bits, 256, DB)
            if not (Ca and Cb): continue
            ros, mean, med, npair = ratio_estimators(Ca['cost'], Cb['cost'])
            lo, hi = boot_ratio(Ca['cost'], Cb['cost'], Cb['curve_of'], 15000 + bits*17 + DB)
            jratios.append({'bits': bits, 'DB': DB, 'paired_instances': npair,
                            'cost_J1024_over_J256': round(ros, 4),
                            'ci': [round(lo, 4), round(hi, 4)],
                            'mean_of_ratios': round(mean, 4), 'median_of_ratios': round(med, 4),
                            'J1024_cheaper': hi < 1.0, 'J256_cheaper': lo > 1.0})

    inter = []
    for bits in (44, 48):
        base = BASE_DB[bits]
        for DB in (base-2, base+2):
            c = [cell('main', bits, J, d) for J in JS for d in (DB, base)]
            if any(x is None for x in c): continue
            n1, d1, n2, d2 = c[0]['cost'], c[1]['cost'], c[2]['cost'], c[3]['cost']
            r1 = sum(n1.values())/sum(d1.values()); r2 = sum(n2.values())/sum(d2.values())
            lo, hi = boot_interaction(n1, d1, n2, d2, c[1]['curve_of'], 7000 + bits*13 + DB)
            inter.append({'bits': bits, 'DB': DB, 'baseline_DB': base,
                          'ratio_J256': round(r1, 4), 'ratio_J1024': round(r2, 4),
                          'interaction': round(r1/r2, 4),
                          'interaction_ci': [round(lo, 4), round(hi, 4)],
                          'significant': not (lo <= 1.0 <= hi)})
    capctl = []
    for tag in ('capctl', 'capctl2'):
      for J in JS:
        Cl, Ch = cell('main', 48, J, 14), cell(tag, 48, J, 14, 64)
        if not (Cl and Ch): continue
        ros, mean, med, npair = ratio_estimators(Ch['cost'], Cl['cost'])
        lo, hi = boot_ratio(Ch['cost'], Cl['cost'], Cl['curve_of'], 9000 + J + (0 if tag == 'capctl' else 3))
        capctl.append({'bits': 48, 'J': J, 'DB': 14, 'arm': tag,
                       'seed_matched_to_baseline': SEED_MATCHED[tag],
                       'paired_instances': npair,
                       'cap64_over_cap8': round(ros, 4),
                       'ci': [round(lo, 4), round(hi, 4)],
                       'mean_of_ratios': round(mean, 4), 'median_of_ratios': round(med, 4),
                       'cap_free': lo <= 1.0 <= hi})

    endgame = []
    for bits in (44, 48):
        base = BASE_DB[bits]
        for J in JS:
            Cb = cell('main', bits, J, base)
            if not Cb: continue
            cb = sum(Cb['cost'].values())/Cb['n']
            eb = 16 * (1 << base) * Cb['invsqrtr'] / Cb['n']
            for DB in (base-2, base+2):
                Cn = cell('main', bits, J, DB)
                if not Cn: continue
                en = 16 * (1 << DB) * Cn['invsqrtr'] / Cn['n']
                meas = sum(Cn['cost'].values())/Cn['n'] / cb
                pred = 1.0 + (en - eb)/cb
                endgame.append({'bits': bits, 'J': J, 'DB': DB, 'baseline_DB': base,
                                'measured_ratio': round(meas, 4),
                                'predicted_ratio': round(pred, 4),
                                'residual': round(meas - pred, 4)})
    flat_block = []
    for bits in (44, 48):
        cs = [c for c in cellrows if c['tag'] == 'main' and c['bits'] == bits]
        if not cs: continue
        xs = [c['x_escapes_per_trail'] for c in cs]
        co = [c['cost'] for c in cs]
        flat_block.append({'bits': bits, 'cells': len(cs),
                           'x_range': [min(xs), max(xs)],
                           'x_span_factor': round(max(xs)/min(xs), 1),
                           'cost_min': min(co), 'cost_max': max(co),
                           'cost_spread_factor': round(max(co)/min(co), 4),
                           'overhead_min': min(c['overhead_vs_sqrt_pi_2A'] for c in cs),
                           'overhead_max': max(c['overhead_vs_sqrt_pi_2A'] for c in cs)})
    wtest = []
    C16b, C16n = cell('main', 48, 256, 12), cell('main', 48, 256, 14)
    C64b, C64n = cell('w64', 48, 256, 12), cell('w64', 48, 256, 14)
    if all(x is not None for x in (C16b, C16n, C64b, C64n)):
        for tag, Cb, Cn, w in (('main', C16b, C16n, 16), ('w64', C64b, C64n, 64)):
            ros, mean, med, npair = ratio_estimators(Cn['cost'], Cb['cost'])
            lo, hi = boot_ratio(Cn['cost'], Cb['cost'], Cb['curve_of'], 11000 + w)
            cb = sum(Cb['cost'].values())/Cb['n']
            pred = 1.0 + w*((1 << 14) - (1 << 12))*Cb['invsqrtr']/Cb['n']/cb
            wtest.append({'walkers': w, 'bits': 48, 'J': 256, 'DB': 14, 'baseline_DB': 12,
                          'paired_instances': npair,
                          'ratio_of_sums': round(ros, 4), 'ratio_ci': [round(lo, 4), round(hi, 4)],
                          'mean_of_ratios': round(mean, 4), 'median_of_ratios': round(med, 4),
                          'predicted_ratio': round(pred, 4),
                          'cost_baseline': round(cb, 4),
                          'cost_DB14': round(sum(Cn['cost'].values())/Cn['n'], 4)})
        if len(wtest) == 2:
            e16, e64 = wtest[0]['ratio_of_sums'] - 1, wtest[1]['ratio_of_sums'] - 1
            elo, ehi = boot_excess(C16n['cost'], C16b['cost'], C64n['cost'], C64b['cost'],
                                   C16b['curve_of'], 13000)
            wtest.append({'excess_ratio_w64_over_w16': (round(e64/e16, 3) if e16 else None),
                          'excess_ratio_ci': [round(elo, 3), round(ehi, 3)],
                          'predicted_excess_ratio': 4.0,
                          'prediction_in_ci': elo <= 4.0 <= ehi})

    cells_ok = [c for c in cellrows if c['tag'] == 'main']
    checks.append(len(cells_ok) == 12)
    checks.append(all(c['solves'] >= 200 for c in cellrows))
    checks.append(bad == 0 and cens == 0)
    ok = all(checks)

    out = {'task': 'T-1618', 'walk': 'G6 mu6 class walk, j=0 curves, hash index, '
           'one-off hash-reseed escape on repeats at lag <= 4, trail cap 8*2^DB',
           'walkers': 16, 'escape_window_lags': 4, 'A': A,
           'theory_sqrt_pi_over_2A': round(math.sqrt(math.pi/(2*A)), 4),
           'instances_44': len(SETS[44]), 'instances_48': len(SETS[48]),
           'runs_total': nrows, 'scalar_mismatches': bad, 'censored_runs': cens,
           'checks_run': len(checks), 'ok': ok,
           'cells': cellrows, 'db_ratios': dbratios, 'interaction': inter,
           'cap_control': capctl, 'j_ratios': jratios,
           'endgame_model': endgame, 'flatness': flat_block,
           'walker_count_test': wtest}

    flat = {'ok': ok, 'checks_run': len(checks), 'runs_total': nrows,
            'scalar_mismatches': bad, 'censored_runs': cens,
            'instances_44': len(SETS[44]), 'instances_48': len(SETS[48]),
            'min_solves_per_cell': min(c['solves'] for c in cellrows),
            'max_estimator_spread_over_all_ratios':
                round(max((d['max_estimator_spread'] for d in dbratios), default=0.0), 4)}
    for c in cellrows:
        k = '%s_%db_J%d_DB%d_cap%d' % (c['tag'], c['bits'], c['J'], c['DB'], c['capmult'])
        flat['cost_' + k] = c['cost']
        flat['dptable_' + k] = c['mean_dp_table_size']
        flat['capped_' + k] = c['capped_per_run']
    for d in dbratios:
        flat['ratio_%db_J%d_DB%d' % (d['bits'], d['J'], d['DB'])] = d['ratio_of_sums']
    for i in inter:
        flat['interaction_%db_DB%d' % (i['bits'], i['DB'])] = i['interaction']
    for c in capctl:
        flat['%s_48b_J%d' % (c['arm'], c['J'])] = c['cap64_over_cap8']
    for j in jratios:
        flat['J_ratio_%db_DB%d' % (j['bits'], j['DB'])] = j['cost_J1024_over_J256']
    for e in endgame:
        flat['endgame_pred_%db_J%d_DB%d' % (e['bits'], e['J'], e['DB'])] = e['predicted_ratio']
    for f in flat_block:
        flat['cost_spread_%db' % f['bits']] = f['cost_spread_factor']
        flat['x_span_%db' % f['bits']] = f['x_span_factor']
    for q in wtest:
        if 'walkers' in q:
            flat['w%d_ratio_DB14_over_DB12' % q['walkers']] = q['ratio_of_sums']
            flat['w%d_predicted' % q['walkers']] = q['predicted_ratio']
    out['headline'] = flat
    print(json.dumps(out, indent=1))
    print('ECDLP_RESULT_JSON: ' + json.dumps(flat))
    if not ok: raise SystemExit(1)

if __name__ == '__main__':
    main(sys.argv[1:] if len(sys.argv) > 1 else None)
