#!/usr/bin/env python3
"""Fast verifier for T-1124 (memory-limited equality-oracle game, exact small-r optima).

Reads t1124_data.json; reruns the second independent DP on all 24 official T<=3 cells;
checks the memory-bounded Shoup formula on all 30 computed cells and compares the
unlimited-memory slice with C(T,2)+1 (T-0917/S-01292).
"""
import json, math, time
from pathlib import Path
from dp_memory_alt import solve_alt

def bound(r,T,M):
    return min(r, 1 + sum(min(M,i) for i in range(T)))

def main():
    t0=time.time()
    here=Path(__file__).resolve().parent
    D=json.loads((here/'t1124_data.json').read_text())
    cells=D['cells']; sup=D['supplementary_T4']
    assert len(cells)==24 and len(sup)==6
    assert {(c['r'],c['T'],c['M']) for c in cells}=={(r,T,M) for r in (5,7) for T in range(4) for M in (1,2,3)}
    for c in cells+sup:
        assert c['bound']==bound(c['r'],c['T'],c['M'])
        assert c['v']==c['bound'] and c['attains_bound']
    # second independent DP on every official cell
    mism=[]
    for c in cells:
        v=solve_alt(c['r'],c['T'],c['M'])
        if v!=c['v']: mism.append((c['r'],c['T'],c['M'],v,c['v']))
    assert not mism, mism
    # unlimited-memory slice: M=3, T<=3 equals min(r,C(T,2)+1)
    for r in (5,7):
        for T in range(4):
            row=[c for c in cells if c['r']==r and c['T']==T and c['M']==3][0]
            assert row['v']==min(r, T*(T-1)//2+1), (r,T,row)
    # M=1 slice: T (capped at r)
    for c in cells:
        if c['M']==1: assert c['v']==min(c['r'], max(1, c['T']))
    # supplementary T=4 also attains formula (one-engine, reported as supplementary)
    for c in sup: assert c['v']==bound(c['r'],c['T'],c['M'])
    out={"ok":True,"official_cells":24,"supplementary_cells":6,"alt_dp_cells_verified":24,
         "formula_holds_all_cells":True,"unlimited_slice_matches_C_t_2_plus_1":True,
         "m1_slice_matches_T":True,"max_cell_value":max(c['v'] for c in cells+sup),
         "seconds":round(time.time()-t0,2)}
    print("ECDLP_RESULT_JSON: "+json.dumps(out))
if __name__=='__main__': main()
