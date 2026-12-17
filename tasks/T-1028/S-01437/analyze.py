import json, math, random
cs = json.load(open('curves_src.json'))
G6C = {24: 0.535, 28: 0.595, 32: 0.711, 36: 0.931}   # measured g6_esc6 ops/sqrt(r), T-0950
def boot_mean(x, B=2000, seed=3):
    rng = random.Random(seed); n = len(x)
    ms = sorted(sum(x[rng.randrange(n)] for _ in range(n)) / n for _ in range(B)); return ms[int(.025 * B)], ms[int(.975 * B)]
def summarize(res):
    cells = {}
    for o in res: cells.setdefault((o['sched'], o['bits']), []).append(o)
    out = {}
    for (s, b), L in sorted(cells.items()):
        r = [c for c in cs if c['bits'] == b][0]['r']
        ops = [o['ops'] for o in L]; mem = [o['mem'] for o in L]
        m = sum(ops) / len(ops); lo, hi = boot_mean(ops)
        V = L[0]['V']; R = L[0]['R']
        sp = {'d2_bsgs': ([1], [0]), 'd3_store1': ([0, 1], [2]), 'd3_store2': ([0], [1, 2]), 'd4_2p2': ([0, 1], [2, 3])}[s]
        VL = math.prod(2 * R[i] + 1 for i in sp[0]); VR = math.prod(2 * R[i] + 1 for i in sp[1])
        pred = VR + VL / (V / r + 1)
        out[f'{s},{b}'] = dict(n=len(L), r=r, mean_ops=m, ci=[lo, hi], ops_over_sqrt_r=m / math.sqrt(r), ci_over_sqrt_r=[lo / math.sqrt(r), hi / math.sqrt(r)],
                               mean_mem=sum(mem) / len(mem), mem_over_sqrt_r=sum(mem) / len(mem) / math.sqrt(r), V_over_r=V / r, VL=VL, VR=VR, pred_ops=pred, ratio_meas_pred=m / pred,
                               vs_g6_esc6=m / math.sqrt(r) / G6C[b], T_times_M_over_V=m * (sum(mem) / len(mem)) / V, verified=sum(o['ok'] for o in L))
    slopes = {}
    for xv, s in [(xv, s) for xv in ('r', 'V') for s in sorted({k.split(',')[0] for k in out})]:
        pts = [(math.log(v['r']) if xv == 'r' else math.log(v['V_over_r'] * v['r']), math.log(v['mean_ops'])) for k, v in out.items() if k.startswith(s + ',')]
        n = len(pts); mx = sum(p[0] for p in pts) / n; my = sum(p[1] for p in pts) / n
        sl = sum((x - mx) * (y - my) for x, y in pts) / sum((x - mx) ** 2 for x, y in pts)
        # bootstrap over solves
        rng = random.Random(9); sb = []
        for _ in range(1000):
            pts_b = []
            for k, v in out.items():
                if not k.startswith(s + ','): continue
                L = cells[(s, int(k.split(',')[1]))]; sample = [L[rng.randrange(len(L))]['ops'] for _ in range(len(L))]
                pts_b.append((math.log(v['r']) if xv == 'r' else math.log(v['V_over_r'] * v['r']), math.log(sum(sample) / len(sample))))
            mxb = sum(p[0] for p in pts_b) / n; myb = sum(p[1] for p in pts_b) / n
            sb.append(sum((x - mxb) * (y - myb) for x, y in pts_b) / sum((x - mxb) ** 2 for x, y in pts_b))
        sb.sort(); slopes[f'{s}~{xv}'] = dict(slope=sl, ci=[sb[int(.025 * 1000)], sb[int(.975 * 1000)]], points=n)
    return out, slopes
if __name__ == '__main__':
    res = json.load(open('results.json')); out, slopes = summarize(res)
    for k, v in out.items(): print(k, v['n'], round(v['ops_over_sqrt_r'], 2), [round(x, 2) for x in v['ci_over_sqrt_r']], 'mem/sqrt', round(v['mem_over_sqrt_r'], 3), 'V/r', round(v['V_over_r'], 2), 'meas/pred', round(v['ratio_meas_pred'], 2), 'vsG6', round(v['vs_g6_esc6'], 2), 'TM/V', round(v['T_times_M_over_V'], 2))
    print(slopes)
    json.dump(dict(cells=out, slopes=slopes), open('summary.json', 'w'), separators=(',', ':'))
