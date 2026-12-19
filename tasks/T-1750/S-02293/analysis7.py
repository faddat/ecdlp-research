#!/usr/bin/env python3
"""g07 analysis: costs, overheads, cap audit, cluster bootstrap CIs, paired A-ratio,
and the like-for-like (J,DB)-matched size trend. Reads runs_g07.tsv (fresh records)
plus prior raw records from S-02241/S-02265 data blobs (data only, re-audited here)."""
import json, math, random, sys
from collections import defaultdict

HERE = '/Users/faddat/ecdlp-g07'
B = 4000
SEED = 20261219

def load_runs(path, sep=None):
    rows = []
    for l in open(path):
        t = l.rstrip('\n').split('\t') if sep is None else l.rstrip('\n').split(sep)
        if len(t) < 23: continue
        rows.append(t)
    return rows

def to_rec(t, off):
    # off: index where 'solved' starts; columns before: tag,bits,A,J,DB,capmult,idx,curve,okflag,r
    return dict(tag=t[off+0], bits=int(t[off+1]), A=int(t[off+2]), J=int(t[off+3]), DB=int(t[off+4]),
                capmult=int(t[off+5]), idx=int(t[off+6]), curve=int(t[off+7]), ok=int(t[off+8]),
                r=float(t[off+9]), solved=int(t[off+10]), k=t[off+11], adds=float(t[off+12]),
                dps=float(t[off+13]), escapes=float(t[off+14]), capped=float(t[off+15]),
                restarts=float(t[off+16]), degen=float(t[off+17]))

def cell_stats(recs, A):
    """ratio-of-sums cost = sum(adds)/sum(sqrt(r)) with cluster bootstrap over curves."""
    by_curve = defaultdict(list)
    for x in recs:
        if not x['ok'] or x['solved'] != 1: continue
        by_curve[x['idx']].append(x)
    curves = sorted(by_curve)
    def stat(curve_list):
        sa = sum(x['adds'] for c in curve_list for x in by_curve[c])
        sr = sum(math.sqrt(x['r']) for c in curve_list for x in by_curve[c])
        return sa / sr
    point = stat(curves)
    rng = random.Random(SEED * 1000 + A)
    boots = []
    n = len(curves)
    for _ in range(B):
        boots.append(stat([curves[rng.randrange(n)] for _ in range(n)]))
    boots.sort()
    lo, hi = boots[int(0.025*B)], boots[int(0.975*B)]
    const = math.sqrt(math.pi / (2*A))
    return dict(cost=point, lo=lo, hi=hi, overhead=point/const,
                ov_lo=lo/const, ov_hi=hi/const, nruns=len(recs), ncurves=n, const=const)

def main():
    mine = [to_rec(t, 0) for t in load_runs(HERE + '/runs_g07.tsv')]
    # prior raw records (data): S-02241 (44-bit, columns tag,A,emode,J,DB,...), S-02265 (48/52)
    s41 = json.load(open(HERE + '/s2241_data.json'))
    prior44 = [to_rec(t, 1) for t in s41['runs'] if t[2] == '0' and t[0] == 'main']
    s65 = json.loads(__import__('base64').b64decode(
        __import__('zlib').decompress(
        __import__('base64').b64decode(
        json.load(open('/tmp/s2265.json'))['submission'] and
        {a['path']: a['content'] for a in json.load(open('/tmp/s2265.json'))['submission']['artifacts']}['data.b64']
        ))).decode()) if False else None
    # simpler: reuse decoded file
    d65 = json.load(open('/tmp/inst_4852.json'))
    import zlib, base64
    d65full = json.loads(zlib.decompress(base64.b64decode(
        {a['path']: a['content'] for a in json.load(open('/tmp/s2265.json'))['submission']['artifacts']}['data.b64'])))
    prior4752 = [to_rec(t, 0) for t in d65full['runs']]

    # ---- audit caps ----
    cells = defaultdict(list)
    for x in mine: cells[(x['tag'], x['bits'], x['A'], x['J'], x['DB'], x['capmult'])].append(x)
    print('== cap audit (fresh runs) ==')
    for k in sorted(cells):
        v = cells[k]
        capped = sum(r['capped'] for r in v)
        degen = sum(r['degen'] for r in v)
        okn = sum(r['ok'] for r in v)
        print(k, 'runs', len(v), 'ok', okn, 'cap_events', capped, 'degen', degen,
              'restarts', sum(r['restarts'] for r in v))

    # ---- main cells ----
    print('\n== cells (fresh + prior recompute), point-functional, cap-free ==')
    allrecs = {}
    for k in sorted(cells):
        if k[0] != 'main' or k[5] != 4000: continue
        st = cell_stats(cells[k], k[2])
        allrecs[('mine',)+k[1:]] = (st, cells[k])
        print(('44' if k[1]==44 else k[1]), 'A=%d J=%d DB=%d' % k[2:5],
              'cost %.4f [%.4f, %.4f]' % (st['cost'], st['lo'], st['hi']),
              'ovr %.4f [%.4f, %.4f]' % (st['overhead'], st['ov_lo'], st['ov_hi']),
              'runs', st['nruns'])
    for x in prior44 + prior4752:
        key = ('prior', x['bits'], x['A'], x['J'], x['DB'], x['capmult'])
        allrecs.setdefault(key, ([], []))[1].append(x)
    print('\n== prior cells recomputed ==')
    for k in sorted(allrecs):
        if k[0] != 'prior' or k[5] != 4000: continue
        st, recs = allrecs[k]
        st = cell_stats(recs, k[2])
        allrecs[k] = (st, recs)
        print(k[1], 'A=%d J=%d DB=%d' % k[2:5],
              'cost %.4f [%.4f, %.4f]' % (st['cost'], st['lo'], st['hi']),
              'ovr %.4f' % st['overhead'], 'runs', st['nruns'])

    # ---- paired A-ratio on same instances at matched cells (mine) ----
    print('\n== paired A-ratio cost(A=2)/cost(A=6) ==')
    mine_by = defaultdict(dict)
    for k, (st, recs) in allrecs.items():
        if k[0] == 'mine' and k[5] == 4000:
            mine_by[(k[1], k[3], k[4])][k[2]] = recs
    for cell, arms in sorted(mine_by.items()):
        if 2 not in arms or 6 not in arms: continue
        r2, r6 = arms[2], arms[6]
        m2 = {x['idx']: x for x in r2}; m6 = {x['idx']: x for x in r6}
        common = sorted(set(m2) & set(m6))
        rng = random.Random(SEED)
        stats = []
        for _ in range(B):
            sel = [common[rng.randrange(len(common))] for _ in range(len(common))]
            a2 = sum(m2[i]['adds'] for i in sel); s2 = sum(math.sqrt(m2[i]['r']) for i in sel)
            a6 = sum(m6[i]['adds'] for i in sel); s6 = sum(math.sqrt(m6[i]['r']) for i in sel)
            stats.append((a2/s2) / (a6/s6))
        stats.sort()
        p = (sum(m2[i]['adds'] for i in common)/sum(math.sqrt(m2[i]['r']) for i in common)) / \
            (sum(m6[i]['adds'] for i in common)/sum(math.sqrt(m6[i]['r']) for i in common))
        print('bits=%d J=%d DB=%d' % cell, 'ratio %.4f [%.4f, %.4f]' % (p, stats[int(0.025*B)], stats[int(0.975*B)]),
              'vs sqrt(3)=1.7321, n_curves', len(common))

    # ---- like-for-like size trend at matched (A,J,DB) ----
    print('\n== size trend of overhead at matched (A,J,DB), cluster-bootstrap diff ==')
    def get(bits, A, J, DB):
        for k, (st, recs) in allrecs.items():
            if k[0] == 'mine' and k[1] == bits and k[2] == A and k[3] == J and k[4] == DB and k[5] == 4000:
                return st, recs
        return None, None
    import itertools
    for A, J, DB in [(2, 1024, 14), (6, 1024, 14), (2, 256, 12), (6, 256, 12)]:
        pts = {}
        for bits in (44, 48, 52):
            st, recs = get(bits, A, J, DB)
            if st is None:
                for k, (s2, recs2) in allrecs.items():
                    if k[0] == 'prior' and k[1] == bits and k[2] == A and k[3] == J and k[4] == DB and k[5] == 4000:
                        st = cell_stats(recs2, A); pts[bits] = (st, recs2)
            else:
                pts[bits] = (st, recs)
        bits_sorted = sorted(pts)
        print('A=%d J=%d DB=%d:' % (A, J, DB),
              ' '.join('%d:%.4f' % (b, pts[b][0]['overhead']) for b in bits_sorted))
        for b1, b2 in itertools.combinations(bits_sorted, 2):
            # bootstrap difference: resample each set independently, difference of statistic
            _, recs1 = pts[b1]; _, recs2 = pts[b2]
            const = math.sqrt(math.pi/(2*A))
            rng = random.Random(SEED + b1*97 + b2)
            by1 = defaultdict(list); by2 = defaultdict(list)
            for x in recs1: by1[x['idx']].append(x)
            for x in recs2: by2[x['idx']].append(x)
            c1 = sorted(by1); c2 = sorted(by2)
            diffs = []
            for _ in range(B):
                s1 = [c1[rng.randrange(len(c1))] for _ in range(len(c1))]
                s2l = [c2[rng.randrange(len(c2))] for _ in range(len(c2))]
                d1 = sum(x['adds'] for i in s1 for x in by1[i]) / sum(math.sqrt(x['r']) for i in s1 for x in by1[i])
                d2 = sum(x['adds'] for i in s2l for x in by2[i]) / sum(math.sqrt(x['r']) for i in s2l for x in by2[i])
                diffs.append(d1/const - d2/const)
            diffs.sort()
            print('  %d vs %d: diff %+.4f [%+.4f, %+.4f]' % (b1, b2,
                  pts[b1][0]['overhead'] - pts[b2][0]['overhead'], diffs[int(0.025*B)], diffs[int(0.975*B)]))

if __name__ == '__main__':
    main()
