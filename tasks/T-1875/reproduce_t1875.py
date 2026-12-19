#!/usr/bin/env python3
"""T-1875 reproduce script (stdlib only, deterministic, < 120 s).

Reads the compact archived dataset t1875_compact.tsv (one line per curve/arm:
bits ci A r b  n0:kout0 n1:kout1 n2:kout2  adds_t0 ... adds_t19) and the curve
manifests cm_curves{36,40,44}.json. Recomputes the variance decomposition and
the curves-needed table from the archived per-solve additions, independently
re-verifies 3600 recovered scalars by the [k]P == Q check, and prints
ECDLP_RESULT_JSON {...} with reproduce_ok on the final line.
"""
import json, math, sys
from collections import defaultdict

HERE = '/tmp/t1875'
Z = 1.959963984540054


def eadd(P, Q, p):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        l = 3 * x1 * x1 % p * pow(2 * y1, -1, p) % p
    else:
        l = (y2 - y1) % p * pow((x2 - x1) % p, -1, p) % p
    x3 = (l * l - x1 - x2) % p
    return (x3, (l * (x1 - x3) - y1) % p)


def emul(k, P, p):
    if k == 0:
        return None
    R = None
    A = P
    while k:
        if k & 1:
            R = eadd(R, A, p)
        A = eadd(A, A, p)
        k >>= 1
    return R


def main():
    curves_all = {}
    for bits in (36, 40, 44):
        curves_all[bits] = json.load(open('%s/cm_curves%d.json' % (HERE, bits)))['curves']

    # scalar re-verification: 3 per curve-arm, 1200 lines -> 3600 checks
    spot = 0
    spot_bad = 0
    bbad = 0
    data = defaultdict(lambda: defaultdict(list))
    for l in open(HERE + '/t1875_compact.tsv'):
        t = l.split()
        bits, ci, A, r, b = int(t[0]), int(t[1]), int(t[2]), int(t[3]), int(t[4])
        pairs = [v.split(':') for v in t[5:8]]
        adds = [int(x) for x in t[8:]]
        c = curves_all[bits][ci]
        if c['r'] != r or c['b'] != b:
            bbad += 1
            continue
        P = tuple(c['P'])
        p = c['p']
        ok = True
        for ns, ks in pairs:
            n, k = int(ns), int(ks)
            Q = emul(n, P, p)
            if Q is None or emul(k, P, p) != Q:
                ok = False
        if ok:
            spot += 1
        else:
            spot_bad += 1
        data[(bits, A)][ci] = [a / math.sqrt(r) for a in adds]

    summary = {}
    for bits in (36, 40, 44):
        res = {}
        for A in (6, 2):
            s = data[(bits, A)]
            T = min(len(v) for v in s.values())
            C = len(s)
            cmeans = [sum(v[:T]) / T for v in s.values()]
            grand = sum(cmeans) / C
            msb = T * sum((m - grand) ** 2 for m in cmeans) / (C - 1)
            ssw = 0.0
            for v in s.values():
                m = sum(v[:T]) / T
                ssw += sum((x - m) ** 2 for x in v[:T])
            msw = ssw / (C * (T - 1))
            s2b = max(0.0, (msb - msw) / T)
            s2w = msw
            icc = s2b / (s2b + s2w) if s2b + s2w > 0 else 0.0
            need = {}
            for pct in (1.0, 2.0, 5.0):
                se_rel = pct / 100.0 / Z
                need['%spct' % pct] = round((s2b + s2w / T) / (grand * grand * se_rel * se_rel), 1)
            se20 = math.sqrt(s2b / 20 + s2w / 400)
            res['A%d' % A] = dict(C=C, T=T, mean=round(grand, 4), icc=round(icc, 5),
                                  s2b=round(s2b, 6), s2w=round(s2w, 6), curves_needed=need,
                                  res20_curves_pct=round(100 * Z * se20 / grand, 2))
        c6, c2 = data[(bits, 6)], data[(bits, 2)]
        common = sorted(set(c6) & set(c2))
        T = min(min(len(c6[k]), len(c2[k])) for k in common)
        dmeans = [sum(c6[k][:T]) / T - sum(c2[k][:T]) / T for k in common]
        m6 = sum(sum(c6[k][:T]) / T for k in common) / len(common)
        m2 = sum(sum(c2[k][:T]) / T for k in common) / len(common)
        md = sum(dmeans) / len(dmeans)
        sdd = math.sqrt(sum((d - md) ** 2 for d in dmeans) / (len(dmeans) - 1))
        res['paired'] = dict(ratio=round(m6 / m2, 4), sd_paired_diff=round(sdd, 4),
                             paired_res_20curves_pct=round(100 * Z * sdd / math.sqrt(20) / m6, 2))
        summary[str(bits)] = res

    rel_s2b = {str(bits): round(summary[str(bits)]['A6']['s2b'] / summary[str(bits)]['A6']['mean'] ** 2, 8)
               for bits in (36, 40, 44)}
    n_solves = sum(len(v) for s in data.values() for v in s.values())
    out = {
        'task': 'T-1875',
        'design': {'sizes': [36, 40, 44], 'curves_per_size': 200, 'targets_per_curve': 20,
                   'arms': [2, 6], 'escape': 'deterministic index+1 (emode 2)',
                   'J': 256, 'walkers': 16, 'escw': 4, 'capmult': 8,
                   'DB_rule': 'round(log2(sqrt(r/6)/3200))'},
        'solves_total': n_solves,
        'scalar_spot_checks': {'checked': spot, 'failed': spot_bad, 'manifest_mismatch': bbad},
        'summary': summary,
        'relative_s2b_A6': rel_s2b,
    }
    ok = (spot_bad == 0 and bbad == 0 and spot == 1200 and n_solves == 24000)
    out['reproduce_ok'] = ok
    print("ECDLP_RESULT_JSON: " + json.dumps(out))
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
