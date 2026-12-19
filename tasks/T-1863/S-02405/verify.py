#!/usr/bin/env python3
"""T-1863 verifier: clean lag-2k repeats stratified by distinct-index count.
Stdlib only. Recomputes per-(k,d) eligible/clean/raw aggregates embedded
below, stratum weights, stratum c rates, contributions to unconditional
clean c_k, and checks decomposition sums to the unconditional rate.
Also re-enumerates indecomposable pairing predictions c_k."""
import json, math
RUNS=json.loads('[{"steps": 2500000000, "seed": 1863001, "elig": [[0, 78131001, 2421868987, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0], [0, 76297, 16562992, 425727219, 2057633480, 0, 0, 0, 0, 0, 0, 0, 0], [0, 60, 71767, 6239714, 130622140, 843967702, 1519098605, 0, 0, 0, 0, 0, 0], [0, 0, 287, 65199, 3340969, 57702970, 394635170, 1079969023, 964286370, 0, 0, 0, 0], [0, 0, 1, 614, 65683, 2282432, 33085193, 221519988, 706239715, 1016972765, 519833597, 0, 0], [0, 0, 0, 6, 1142, 72447, 1874616, 23091073, 146279686, 491636502, 865445390, 737038824, 234560302]], "clean": [[0, 39070780, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0], [0, 0, 582977, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0], [0, 0, 450, 33806, 0, 0, 0, 0, 0, 0, 0, 0, 0], [0, 0, 1, 134, 3302, 0, 0, 0, 0, 0, 0, 0, 0], [0, 0, 0, 0, 42, 391, 0, 0, 0, 0, 0, 0, 0], [0, 0, 0, 0, 0, 9, 62, 0, 0, 0, 0, 0, 0]], "raw": [[0, 39070780, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0], [0, 28470, 1775908, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0], [0, 20, 6477, 129812, 0, 0, 0, 0, 0, 0, 0, 0, 0], [0, 0, 20, 1392, 13139, 0, 0, 0, 0, 0, 0, 0, 0], [0, 0, 0, 10, 292, 1602, 0, 0, 0, 0, 0, 0, 0], [0, 0, 0, 1, 1, 49, 230, 0, 0, 0, 0, 0, 0]]}, {"steps": 2500000000, "seed": 1863011, "elig": [[0, 78124837, 2421875151, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0], [0, 76054, 16552127, 425761734, 2057610073, 0, 0, 0, 0, 0, 0, 0, 0], [0, 82, 72034, 6228255, 130614793, 844025775, 1519059049, 0, 0, 0, 0, 0, 0], [0, 0, 318, 65150, 3333134, 57682632, 394653955, 1080041910, 964222889, 0, 0, 0, 0], [0, 0, 1, 634, 64886, 2278151, 33064323, 221488459, 706331111, 1017014244, 519758179, 0, 0], [0, 0, 0, 5, 1083, 72427, 1871370, 23069112, 146248740, 491663019, 865557246, 737047187, 234469799]], "clean": [[0, 39054438, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0], [0, 0, 582167, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0], [0, 0, 412, 33868, 0, 0, 0, 0, 0, 0, 0, 0, 0], [0, 0, 1, 106, 3290, 0, 0, 0, 0, 0, 0, 0, 0], [0, 0, 0, 2, 38, 391, 0, 0, 0, 0, 0, 0, 0], [0, 0, 0, 0, 0, 12, 67, 0, 0, 0, 0, 0, 0]], "raw": [[0, 39054438, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0], [0, 28480, 1772334, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0], [0, 25, 6376, 129997, 0, 0, 0, 0, 0, 0, 0, 0, 0], [0, 0, 17, 1282, 12974, 0, 0, 0, 0, 0, 0, 0, 0], [0, 0, 0, 9, 279, 1616, 0, 0, 0, 0, 0, 0, 0], [0, 0, 0, 0, 6, 72, 224, 0, 0, 0, 0, 0, 0]]}, {"steps": 2500000000, "seed": 1863021, "elig": [[0, 78120948, 2421879040, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0], [0, 75950, 16556637, 425722768, 2057644633, 0, 0, 0, 0, 0, 0, 0, 0], [0, 72, 71541, 6237703, 130606530, 843972348, 1519111794, 0, 0, 0, 0, 0, 0], [0, 0, 302, 65473, 3340319, 57696716, 394607678, 1080018247, 964271253, 0, 0, 0, 0], [0, 0, 0, 627, 65322, 2284762, 33072150, 221479014, 706273856, 1017026578, 519797679, 0, 0], [0, 0, 0, 6, 1169, 72739, 1873064, 23080454, 146257451, 491599614, 865509856, 737092618, 234513017]], "clean": [[0, 39056722, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0], [0, 0, 581725, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0], [0, 0, 406, 34024, 0, 0, 0, 0, 0, 0, 0, 0, 0], [0, 0, 1, 118, 3209, 0, 0, 0, 0, 0, 0, 0, 0], [0, 0, 0, 0, 43, 382, 0, 0, 0, 0, 0, 0, 0], [0, 0, 0, 0, 0, 9, 61, 0, 0, 0, 0, 0, 0]], "raw": [[0, 39056722, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0], [0, 28492, 1773352, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0], [0, 18, 6476, 130103, 0, 0, 0, 0, 0, 0, 0, 0, 0], [0, 0, 22, 1356, 12997, 0, 0, 0, 0, 0, 0, 0, 0], [0, 0, 0, 6, 310, 1513, 0, 0, 0, 0, 0, 0, 0], [0, 0, 0, 0, 4, 78, 226, 0, 0, 0, 0, 0, 0]]}, {"steps": 2500000000, "seed": 1863031, "elig": [[0, 78138010, 2421861978, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0], [0, 76115, 16570293, 425738447, 2057615133, 0, 0, 0, 0, 0, 0, 0, 0], [0, 74, 71308, 6236655, 130643008, 844010143, 1519038800, 0, 0, 0, 0, 0, 0], [0, 0, 294, 64437, 3336657, 57705906, 394652368, 1080047628, 964192698, 0, 0, 0, 0], [0, 0, 2, 538, 64415, 2279329, 33076063, 221507938, 706299041, 1017059864, 519712798, 0, 0], [0, 0, 0, 2, 1136, 71381, 1867794, 23079406, 146267992, 491665821, 865533360, 737057687, 234455409]], "clean": [[0, 39059994, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0], [0, 0, 582463, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0], [0, 0, 415, 33885, 0, 0, 0, 0, 0, 0, 0, 0, 0], [0, 0, 0, 147, 3237, 0, 0, 0, 0, 0, 0, 0, 0], [0, 0, 0, 0, 25, 406, 0, 0, 0, 0, 0, 0, 0], [0, 0, 0, 0, 0, 7, 56, 0, 0, 0, 0, 0, 0]], "raw": [[0, 39059994, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0], [0, 28535, 1773193, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0], [0, 19, 6378, 128762, 0, 0, 0, 0, 0, 0, 0, 0, 0], [0, 0, 17, 1328, 13031, 0, 0, 0, 0, 0, 0, 0, 0], [0, 0, 0, 7, 261, 1594, 0, 0, 0, 0, 0, 0, 0], [0, 0, 0, 0, 3, 68, 248, 0, 0, 0, 0, 0, 0]]}]')
J=32
def pairings(pos):
    if not pos: yield []; return
    a=pos[0]
    for i in range(1,len(pos)):
        b=pos[i]; rest=pos[1:i]+pos[i+1:]
        for p in pairings(rest): yield [(a,b)]+p
def indecomp_count(k):
    cnt=0
    for p in pairings(list(range(2*k))):
        partner={}
        for a,b in p: partner[a]=b; partner[b]=a
        closed=False
        for s in range(2*k):
            for L in range(2,2*k,2):
                if s+L>2*k: continue
                if all(s<=partner[t]<s+L for t in range(s,s+L)): closed=True
        if not closed: cnt+=1
    return cnt
def main():
    counts={k:indecomp_count(k) for k in range(1,7)}
    predicted={str(k):counts[k]/2**(k-1) for k in counts}
    out=dict(steps=sum(r['steps'] for r in RUNS),seeds=[r['seed'] for r in RUNS],
             predicted_c=predicted,indecomp_pairing_counts={str(k):counts[k] for k in counts})
    checks=[[counts[k] for k in range(1,7)]==[1,1,4,27,248,2830]]
    for k in range(1,7):
        elig=[sum(r['elig'][k-1][d] for r in RUNS) for d in range(13)]
        clean=[sum(r['clean'][k-1][d] for r in RUNS) for d in range(13)]
        raw=[sum(r['raw'][k-1][d] for r in RUNS) for d in range(13)]
        E=sum(elig); C=sum(clean)
        strata=[]
        for d in range(13):
            if elig[d]==0 and clean[d]==0: continue
            strata.append(dict(d=d,eligible=elig[d],weight=round(elig[d]/E,6),
                clean_events=clean[d],raw_events=raw[d],
                stratum_c=round(2*J**k*clean[d]/elig[d],4) if elig[d] else None,
                contribution_c=round(2*J**k*clean[d]/E,4),
                poisson_rel_err=round(1/math.sqrt(clean[d]),4) if clean[d] else None))
        total_c=2*J**k*C/E
        decomp=sum(s['contribution_c'] for s in strata)
        checks.append(abs(decomp-total_c)<0.01)
        checks.append(all(clean[d]==0 for d in range(k+1,13)))  # d<=k for zero-sum
        falling=1.0
        for i in range(k): falling*=1-i/J
        dk=[s for s in strata if s['d']==k][0]
        out[f'c{k}']=dict(lag=2*k,eligible=E,clean_events=C,raw_events=sum(raw),
            clean_c=round(total_c,4),ratio_to_pred=round(total_c/predicted[str(k)],4),
            poisson_rel_err=round(1/math.sqrt(C),4),strata=strata,
            falling_factorial_factor=round(falling,4),
            d_eq_k_theory_contribution_c=round(predicted[str(k)]*falling,4),
            d_eq_k_measured_contribution_c=dk['contribution_c'],
            d_lt_k_contribution_c=round(total_c-dk['contribution_c'],4))
    out['all_checks_pass']=all(checks); out['n_checks']=len(checks)
    print('checks',sum(checks),'/',len(checks),'steps',out['steps'])
    for k in range(1,7):
        e=out[f'c{k}']
        print(f"k={k} pred={predicted[str(k)]} clean_c={e['clean_c']} ratio={e['ratio_to_pred']} ev={e['clean_events']}")
        for s in e['strata']:
            if s['clean_events'] or s['weight']>0.01:
                print(f"  d={s['d']} w={s['weight']} clean={s['clean_events']} stratum_c={s['stratum_c']} contrib={s['contribution_c']}")
    print('ECDLP_RESULT_JSON: '+json.dumps(out,sort_keys=True))
    assert all(checks)
if __name__=='__main__':
    main()
