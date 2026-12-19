#!/usr/bin/env python3
"""T-1838 verifier: lag-12 coefficient c_6 and competitive-loss test.
Stdlib only. (1) Enumerates interval-indecomposable pairings k=1..6
(no proper contiguous even-length subsegment closed under the pairing),
validating N=(1,1,4,27,248) before N_6=2830, c_6=2830/32=88.4375.
(2) Certifies the 10 curves (p=2^40-c, p and r=(p+1)/6 prime, P on
y^2=x^3+b, [r]P=O). (3) Recomputes EC measured c_k (J=32) from embedded
per-curve aggregates (engine verified [k]P=Q and collector asserted
k=planted n for every solve), curve-cluster bootstrap CI for c_6,
odd-lag counts, ghost-continuation counts. (4) Recomputes iid
step-sequence model arms (standard restart vs detection-disabled clean)
from embedded aggregates."""
import json, math, random
CURVES=json.loads('[{"bits": 40, "c": 515, "p": 1099511627261, "b": 1, "r": 183251937877, "cofactor": 6, "P": [47041431779, 996315152949]}, {"bits": 40, "c": 599, "p": 1099511627177, "b": 2, "r": 183251937863, "cofactor": 6, "P": [872670213317, 1008176386667]}, {"bits": 40, "c": 1643, "p": 1099511626133, "b": 3, "r": 183251937689, "cofactor": 6, "P": [399061645862, 1052568205998]}, {"bits": 40, "c": 2099, "p": 1099511625677, "b": 4, "r": 183251937613, "cofactor": 6, "P": [933809515200, 760083008441]}, {"bits": 40, "c": 2783, "p": 1099511624993, "b": 5, "r": 183251937499, "cofactor": 6, "P": [616450293430, 642192298650]}, {"bits": 40, "c": 7763, "p": 1099511620013, "b": 6, "r": 183251936669, "cofactor": 6, "P": [731036541508, 753502690885]}, {"bits": 40, "c": 7799, "p": 1099511619977, "b": 7, "r": 183251936663, "cofactor": 6, "P": [30358962135, 1057169367762]}, {"bits": 40, "c": 8555, "p": 1099511619221, "b": 8, "r": 183251936537, "cofactor": 6, "P": [310343957608, 589022060040]}, {"bits": 40, "c": 12515, "p": 1099511615261, "b": 9, "r": 183251935877, "cofactor": 6, "P": [883095907342, 711493577976]}, {"bits": 40, "c": 14879, "p": 1099511612897, "b": 10, "r": 183251935483, "cofactor": 6, "P": [106896962364, 345868063398]}]')
AGG=json.loads('[{"ci": 0, "solves": 2475, "additions": 2124646656, "cyc": [0, 32670208, 0, 486551, 0, 28902, 0, 2716, 0, 344, 0, 58], "elig": [2091301935, 2025139723, 1961044377, 1898971633, 1838863560, 1780658167], "ghosts": 33188721, "ghosts_dropped": 0, "gcyc": [0, 0, 0, 0, 0, 0], "gelig": [0, 130136859, 195792502, 257710737, 317518045, 375405173]}, {"ci": 1, "solves": 2475, "additions": 2141825856, "cyc": [0, 32941026, 0, 489562, 0, 29152, 0, 2891, 0, 400, 0, 54], "elig": [2108206833, 2041501501, 1976881785, 1914304383, 1853707541, 1795029694], "ghosts": 33463031, "ghosts_dropped": 0, "gcyc": [0, 0, 0, 0, 0, 0], "gelig": [0, 131214512, 197405576, 259829447, 320126813, 378486782]}, {"ci": 2, "solves": 2475, "additions": 2157331200, "cyc": [0, 33185549, 0, 493691, 0, 29122, 0, 2892, 1, 374, 0, 66], "elig": [2123463501, 2056263984, 1991162754, 1928122902, 1867075826, 1807960256], "ghosts": 33711629, "ghosts_dropped": 0, "gcyc": [0, 0, 0, 0, 0, 0], "gelig": [0, 132189878, 198878930, 261765112, 322512739, 381310217]}, {"ci": 3, "solves": 2475, "additions": 2199170176, "cyc": [0, 33816595, 1, 503097, 0, 29877, 0, 2869, 0, 388, 0, 55], "elig": [2164661378, 2096190816, 2029859195, 1965624065, 1903418438, 1843179595], "ghosts": 34352827, "ghosts_dropped": 0, "gcyc": [0, 0, 0, 0, 0, 0], "gelig": [0, 134702532, 202658210, 266744349, 328650422, 388571362]}, {"ci": 4, "solves": 2475, "additions": 2174242752, "cyc": [0, 33427157, 0, 498890, 0, 29652, 0, 2880, 0, 342, 0, 61], "elig": [2140127832, 2072438660, 2006866014, 1943367652, 1881878365, 1822330971], "ghosts": 33958921, "ghosts_dropped": 0, "gcyc": [0, 0, 0, 0, 0, 0], "gelig": [0, 133151304, 200331696, 263679691, 324869653, 384098578]}, {"ci": 5, "solves": 2475, "additions": 2173525312, "cyc": [0, 33433307, 0, 498162, 0, 29844, 0, 2962, 0, 385, 0, 73], "elig": [2139404615, 2071703470, 2006120546, 1942615458, 1881120277, 1821575195], "ghosts": 33964660, "ghosts_dropped": 0, "gcyc": [0, 0, 0, 0, 0, 0], "gelig": [0, 133176310, 200363359, 263718983, 324915261, 384142448]}, {"ci": 6, "solves": 2475, "additions": 2135529472, "cyc": [0, 32850566, 0, 487586, 0, 29035, 1, 2894, 0, 390, 0, 52], "elig": [2102002944, 2035481780, 1971042439, 1908642837, 1848216974, 1789702786], "ghosts": 33370472, "ghosts_dropped": 0, "gcyc": [0, 0, 0, 0, 0, 0], "gelig": [0, 130853880, 196856623, 259102160, 319228593, 377424924]}, {"ci": 7, "solves": 2475, "additions": 2176283584, "cyc": [0, 33479326, 0, 498657, 0, 29418, 0, 2906, 0, 362, 0, 53], "elig": [2142116847, 2074324848, 2008652960, 1945061273, 1883483545, 1823856157], "ghosts": 34010669, "ghosts_dropped": 0, "gcyc": [0, 0, 0, 0, 0, 0], "gelig": [0, 133359259, 200638446, 264078200, 325356501, 384665691]}, {"ci": 8, "solves": 2475, "additions": 2152867904, "cyc": [0, 33110793, 0, 493783, 0, 29415, 0, 2878, 0, 409, 0, 62], "elig": [2119074548, 2052023052, 1987066760, 1924164909, 1863257470, 1804276443], "ghosts": 33637278, "ghosts_dropped": 0, "gcyc": [0, 0, 0, 0, 0, 0], "gelig": [0, 131891514, 198435505, 261185499, 321793300, 380456586]}, {"ci": 9, "solves": 2475, "additions": 2174210240, "cyc": [0, 33440916, 0, 497687, 0, 29621, 0, 2870, 0, 348, 0, 60], "elig": [2140082760, 2072369116, 2006773513, 1943252174, 1881741293, 1822176178], "ghosts": 33971442, "ghosts_dropped": 0, "gcyc": [0, 0, 0, 0, 0, 0], "gelig": [0, 133205770, 200404419, 263775281, 324986650, 384233308]}]')
SEQ=json.loads('[{"steps": 2500000000, "seed": 1838001, "restarts": 39052841, "eligB": 2499999988, "cycA": [38442261, 572722, 33987, 3363, 439, 69], "eligA": [2460947158, 2383452275, 2308367564, 2235646442, 2165215172, 2097001136], "rawB": [39052811, 1804295, 135987, 14185, 1835, 300], "cleanB": [39052811, 581917, 34491, 3411, 445, 70]}, {"steps": 2500000000, "seed": 1838002, "restarts": 39050031, "eligB": 2499999988, "cycA": [38439935, 572261, 34017, 3306, 428, 84], "eligA": [2460949968, 2383460132, 2308382789, 2235670231, 2165248718, 2097045950], "rawB": [39049257, 1802204, 136742, 14195, 1920, 307], "cleanB": [39049257, 581518, 34550, 3358, 436, 84]}, {"steps": 2500000000, "seed": 1838004, "restarts": 39062323, "eligB": 2499999988, "cycA": [38452948, 571655, 33949, 3270, 433, 68], "eligA": [2460937676, 2383422806, 2308320027, 2235581582, 2165137882, 2096911895], "rawB": [39063207, 1800905, 136061, 14085, 1833, 289], "cleanB": [39063207, 580938, 34494, 3323, 439, 68]}, {"steps": 300000000, "seed": 1838011, "restarts": 4689575, "eligB": 299999988, "cycA": [4615640, 69401, 4079, 387, 57, 11], "eligA": [295310424, 286004747, 276988602, 268257315, 259802239, 251613152], "rawB": [4689133, 216724, 16562, 1695, 218, 42], "cleanB": [4689133, 70448, 4143, 389, 57, 11]}]')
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
def is_prime(n):
    if n<2: return False
    for q in [2,3,5,7,11,13,17,19,23,29,31,37]:
        if n%q==0: return n==q
    d=n-1;s=0
    while d%2==0: d//=2;s+=1
    for a in [2,7,61,325,9375,28178,450775,9780504,1795265022]:
        if a%n==0: continue
        x=pow(a,d,n)
        if x in (1,n-1): continue
        for _ in range(s-1):
            x=x*x%n
            if x==n-1: break
        else: return False
    return True
def add(P,Q,p):
    if P is None: return Q
    if Q is None: return P
    x1,y1=P;x2,y2=Q
    if x1==x2 and (y1+y2)%p==0: return None
    lam=((3*x1*x1)*pow(2*y1,-1,p) if P==Q else (y2-y1)*pow(x2-x1,-1,p))%p
    x3=(lam*lam-x1-x2)%p; return (x3,(lam*(x1-x3)-y1)%p)
def mul(k,P,p):
    R=None
    while k:
        if k&1: R=add(R,P,p)
        P=add(P,P,p); k>>=1
    return R
def main():
    checks=[]
    counts={k:indecomp_count(k) for k in (1,2,3,4,5,6)}
    checks.append([counts[k] for k in (1,2,3,4,5)]==[1,1,4,27,248])
    checks.append(counts[6]==2830)
    predicted={str(k):counts[k]/2**(k-1) for k in counts}
    for c in CURVES:
        p,r,b=c['p'],c['r'],c['b']
        checks.append(p==(1<<40)-c['c'] and r==(p+1)//6)
        checks.append(is_prime(p) and is_prime(r))
        checks.append((c['P'][1]**2-c['P'][0]**3-b)%p==0)
        checks.append(mul(r,tuple(c['P']),p) is None)
    J=32
    entry=dict(solves=sum(a['solves'] for a in AGG),
               additions=sum(a['additions'] for a in AGG),
               odd_lag_events=[sum(a['cyc'][i] for a in AGG) for i in (0,2,4,6,8,10)],
               ghosts=sum(a['ghosts'] for a in AGG),
               ghosts_dropped=sum(a['ghosts_dropped'] for a in AGG),
               ghost_clean_events=[sum(a['gcyc'][k] for a in AGG) for k in range(6)])
    for k,lag in enumerate((2,4,6,8,10,12),1):
        ev=sum(a['cyc'][lag-1] for a in AGG); el=sum(a['elig'][k-1] for a in AGG)
        c=2*J**k*ev/el
        entry[f'c{k}']=dict(lag=lag,events=ev,eligible=el,c=round(c,4),
                            poisson_rel_err=round(1/math.sqrt(ev),4) if ev else None,
                            ratio_to_pred=round(c/predicted[str(k)],4))
    # curve-cluster bootstrap CI for c6
    rng=random.Random(1838); boots=[]
    for _ in range(4000):
        ev=el=0
        for _ in AGG:
            a=AGG[rng.randrange(len(AGG))]; ev+=a['cyc'][11]; el+=a['elig'][5]
        boots.append(2*J**6*ev/el)
    boots.sort()
    entry['c6_cluster_ci95']=[round(boots[int(0.025*len(boots))],3),
                              round(boots[int(0.975*len(boots))],3)]
    # sequence model
    seq=dict(steps=sum(s['steps'] for s in SEQ),seeds=[s['seed'] for s in SEQ])
    for k in range(1,7):
        evA=sum(s['cycA'][k-1] for s in SEQ); elA=sum(s['eligA'][k-1] for s in SEQ)
        rawB=sum(s['rawB'][k-1] for s in SEQ); cleanB=sum(s['cleanB'][k-1] for s in SEQ)
        elB=sum(s['eligB'] for s in SEQ)
        seq[f'c{k}']=dict(
            standard_events=evA,standard_eligible=elA,
            standard_c=round(2*J**k*evA/elA,4),
            disabled_raw_events=rawB,disabled_raw_c=round(2*J**k*rawB/elB,4),
            disabled_clean_events=cleanB,disabled_clean_c=round(2*J**k*cleanB/elB,4),
            disabled_eligible=elB)
    out=dict(indecomp_pairing_counts={str(k):counts[k] for k in counts},
             predicted_c=predicted,ec_J32=entry,sequence_model=seq,
             all_checks_pass=all(checks),n_checks=len(checks))
    print('checks',sum(checks),'/',len(checks))
    for k in range(1,7):
        e=entry[f'c{k}']; s=seq[f'c{k}']
        print(f"k={k} pred={predicted[str(k)]} EC c={e['c']} ev={e['events']} "
              f"seqA c={s['standard_c']} seqBclean c={s['disabled_clean_c']} seqBraw c={s['disabled_raw_c']}")
    print('c6 cluster CI95',entry['c6_cluster_ci95'],'odd lags',entry['odd_lag_events'],
          'ghost clean',entry['ghost_clean_events'])
    print('ECDLP_RESULT_JSON: '+json.dumps(out,sort_keys=True))
    assert all(checks)
if __name__=='__main__':
    main()
