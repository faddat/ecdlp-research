#!/usr/bin/env python3
"""Re-derive the T-1199 summary from the retained measurement CSV (stdlib only).

Checks the 140-row interleaved 10-repeat timing matrix, recomputes means, 95%
confidence intervals and the a + b/W fits, and checks the field-operation
counts from the instrumented C build.  Prints one JSON object on stdout.
"""
import csv, json, math, statistics as st

T = 2.262  # t_{0.975,9}

def fit(xs, ys):
    n = len(xs); mx = sum(xs)/n; my = sum(ys)/n
    b = sum((x-mx)*(y-my) for x,y in zip(xs,ys)) / sum((x-mx)**2 for x in xs)
    return my - b*mx, b

def ci(v):
    m = st.mean(v); s = st.stdev(v)
    return m - T*s/math.sqrt(len(v)), m + T*s/math.sqrt(len(v))

def main():
    rows = list(csv.DictReader(open('bench_raw2.csv')))
    assert len(rows) == 140, len(rows)
    D = {}
    for r in rows:
        k = (r['mode'], int(r['threads']), int(r['W']))
        D.setdefault(k, {})[int(r['repeat'])] = (float(r['ns']), float(r['cpu_ns']))
    WS = [1,4,16,64,256,1024]
    for k, v in D.items():
        assert sorted(v) == list(range(10)), (k, sorted(v))

    out = {'ok': True, 'configs': len(D), 'measurements': len(rows)}
    fits = {}
    for col, name in ((0,'wall'), (1,'cpu')):
        for th in (1,10):
            xs = [1/w for w in WS]
            per = [fit(xs, [D[('affine',th,w)][r][col] for w in WS]) for r in range(10)]
            aa = [p[0] for p in per]; bb = [p[1] for p in per]
            means = [st.mean(D[('affine',th,w)][r][col] for r in range(10)) for w in WS]
            a,b = fit(xs,means)
            fits[(th,name)] = dict(a=a,b=b, a_ci=ci(aa), b_ci=ci(bb),
                                   means=means, jac=st.mean(D[('jac',th,1)][r][col] for r in range(10)))
    f = fits[(1,'wall')]
    wstar = f['b']/(f['jac']-f['a'])
    out['single_wall_a'] = round(f['a'],3)
    out['single_wall_a_ci95'] = [round(x,3) for x in f['a_ci']]
    out['single_wall_b'] = round(f['b'],3)
    out['single_wall_b_ci95'] = [round(x,3) for x in f['b_ci']]
    out['jacobian_single_wall_ns'] = round(f['jac'],3)
    out['w_star_single_wall'] = round(wstar,2)
    out['best_single_ns'] = round(fits[(1,'wall')]['means'][-1],3)
    out['best_single_throughput_Msteps_per_s'] = round(1e9/fits[(1,'wall')]['means'][-1]/1e6,2)
    out['best_allcore_total_throughput_Msteps_per_s'] = round(10*1e9/fits[(10,'wall')]['means'][-1]/1e6,2)
    out['jacobian_allcore_total_throughput_Msteps_per_s'] = round(10*1e9/fits[(10,'wall')]['jac']/1e6,2)
    out['allcore_wall_a'] = round(fits[(10,'wall')]['a'],3)
    out['allcore_wall_b'] = round(fits[(10,'wall')]['b'],3)
    out['allcore_w_star'] = round(fits[(10,'wall')]['b']/(fits[(10,'wall')]['jac']-fits[(10,'wall')]['a']),2)

    c = {}
    for line in open('counts_out.txt'):
        p = line.split()
        if not p: continue
        if p[0] == 'count_affine':
            W = int(p[1].split('=')[1]); m = int(p[2].split('=')[1]); s = int(p[3].split('=')[1]); i = int(p[4].split('=')[1])
            assert m == 5*W-3 and s == W and i == 1, (W,m,s,i)
            c[str(W)] = [round(m/W,6), round(s/W,6), round(i/W,6)]
        elif p[0] == 'count_jacobian':
            m = int(p[2].split('=')[1]); s = int(p[3].split('=')[1]); i = int(p[4].split('=')[1])
            assert (m,s,i) == (7*16,4*16,0)
            c['jacobian'] = [7,4,0]
    out['op_counts_per_step_M_S_I'] = c
    out['verify_line'] = open('verify_out.txt').read().strip()
    assert out['verify_line'] == 'verify_identical_walks: 1000 / 1000'
    out['i006_per_thread_adds_per_s'] = 4.5e6
    out['ratio_best_single_to_i006'] = round(out['best_single_throughput_Msteps_per_s']*1e6/4.5e6,2)
    out['ratio_best_allcore_to_i006'] = round(out['best_allcore_total_throughput_Msteps_per_s']*1e6/10/4.5e6,2)
    print(json.dumps(out, sort_keys=True))

if __name__ == '__main__':
    main()
