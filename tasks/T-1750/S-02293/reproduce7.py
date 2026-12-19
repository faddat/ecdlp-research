#!/usr/bin/env python3
"""Reproduce the T-1750 (g07 revision) headline numbers from the packed raw records.
Reads data7.b64 (instances + raw run records). Prints one line of compact JSON at end."""
import json, zlib, base64, math, random
from collections import defaultdict

B = 1000
SEED = 20261219

def main():
    blob = json.loads(zlib.decompress(base64.b64decode(open('data7.b64').read())).decode())
    runs = blob['runs']
    recs = []
    for t in runs:
        recs.append(dict(tag=t[0], bits=int(t[1]), A=int(t[2]), J=int(t[3]), DB=int(t[4]),
                         capmult=int(t[5]), idx=int(t[6]), ok=int(t[8]), r=float(t[9]),
                         solved=int(t[10]), adds=float(t[12]), capped=float(t[15])))
    total = len(recs)
    mism = sum(1 for x in recs if x['ok'] != 1 or x['solved'] != 1)
    cap_events = sum(x['capped'] for x in recs if x['capmult'] == 4000)

    cells = defaultdict(list)
    for x in recs:
        if x['tag'] == 'main' and x['capmult'] == 4000:
            cells[(x['bits'], x['A'], x['J'], x['DB'])].append(x)

    out = {}
    for k in sorted(cells):
        v = [x for x in cells[k] if x['ok'] == 1]
        by = defaultdict(list)
        for x in v: by[x['idx']].append(x)
        cs = sorted(by)
        A = k[1]
        def stat(sel):
            return (sum(x['adds'] for i in sel for x in by[i]) /
                    sum(math.sqrt(x['r']) for i in sel for x in by[i]))
        p = stat(cs)
        rng = random.Random(SEED + k[0]*7 + A*13 + k[2])
        bs = sorted(stat([cs[rng.randrange(len(cs))] for _ in range(len(cs))]) for _ in range(B))
        const = math.sqrt(math.pi / (2*A))
        out['%d_%d_%d_%d' % k] = [round(p, 4), round(p/const, 4),
                                  round(bs[int(0.025*B)]/const, 4), round(bs[int(0.975*B)]/const, 4)]
    print(json.dumps({'runs': total, 'mismatches': mism, 'cap_events_main': cap_events,
                      'cells': out}, separators=(',', ':')))

if __name__ == '__main__':
    main()
