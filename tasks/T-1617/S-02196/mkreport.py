#!/usr/bin/env python3
"""Build the T-1617 report tables straight from the verifier's JSON so the prose cannot drift."""
import json, sys, math
V=json.load(open(sys.argv[1]))
def tbl(tag):
    d=V[tag]; L=[]
    L.append(f"#### {d['bits']} bits (DB = {10 if tag=='44' else 12}), {d['curves_certified']} certified curves, {d['instances']} instances, {d['runs']} runs")
    L.append("")
    L.append("| J | cap / 2^DB | runs | solved | censored | additions/sqrt(r) | 95% CI | capped trails per run | lag-2 events /1e5 | lag-3 /1e5 | lag-4 /1e5 |")
    L.append("|---|---|---|---|---|---|---|---|---|---|---|")
    for J in (16,256,1024):
        for cap in (8,32,128):
            c=d['cells'][f'J{J}_cap{cap}']
            e2=1e5*c['ev2']/c['adds']; e3=1e5*c['ev3']/c['adds']; e4=1e5*c['ev4']/c['adds']
            L.append(f"| {J} | {cap} | {c['n']} | {c['solved']} | {c['censored']} | {c['mean']:.4f} | [{c['ci'][0]:.4f}, {c['ci'][1]:.4f}] | {c['capped_per_run']:.2f} | {e2:.3f} | {e3:.4f} | {e4:.4f} |")
    L.append("")
    L.append("| J | ratio cap=32 / cap=8 | 95% CI | ratio cap=128 / cap=8 | 95% CI | paired n (32 / 128) |")
    L.append("|---|---|---|---|---|---|")
    for J in (16,256,1024):
        a=d['ratios'][f'J{J}_cap32_over_8']; b=d['ratios'][f'J{J}_cap128_over_8']
        L.append(f"| {J} | {a['ratio']:.4f} | [{a['ci'][0]:.4f}, {a['ci'][1]:.4f}] | {b['ratio']:.4f} | [{b['ci'][0]:.4f}, {b['ci'][1]:.4f}] | {a['paired_n']} / {b['paired_n']} |")
    L.append("")
    L.append("| J | cap | additions | lag-2 count | lag-3 count | lag-4 count | lag2 x N / adds | lag3 x N^2 / (2 adds) | lag4 x N^2 / adds |")
    L.append("|---|---|---|---|---|---|---|---|---|")
    for J in (16,256,1024):
        for cap in (8,32,128):
            c=d['cells'][f'J{J}_cap{cap}']
            L.append(f"| {J} | {cap} | {c['adds']} | {c['ev2']} | {c['ev3']} | {c['ev4']} | {c['ev2_times_N_over_adds']:.4f} | {c['ev3_times_N2_over_2adds']:.4f} | {c['ev4_times_N2_over_adds']:.4f} |")
    return "\n".join(L)
print(tbl('44'));print();print(tbl('48'))
