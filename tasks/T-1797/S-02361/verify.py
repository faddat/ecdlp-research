#!/usr/bin/env python3
"""T-1797 verifier: fold-parity lag-10 coefficient c_5.
Stdlib only. (1) Enumerates interval-indecomposable pairings for k=1..5
(no proper contiguous even-length subsegment closed under the pairing),
validating N=(1,1,4,27) before N_5. (2) Certifies the 10 curves
(p=2^40-c, p and r=(p+1)/6 prime, P on y^2=x^3+b, [r]P=O).
(3) Recomputes measured c_k at J=32 and J=64 from embedded per-curve
aggregates (engine verified [k]P=Q and collect asserted k=planted n for
every solve), with curve-cluster bootstrap CIs for c_5 and odd-lag counts."""
import json, math, random
CURVES=json.loads('[{"bits": 40, "c": 515, "p": 1099511627261, "b": 1, "r": 183251937877, "cofactor": 6, "P": [47041431779, 996315152949]}, {"bits": 40, "c": 599, "p": 1099511627177, "b": 2, "r": 183251937863, "cofactor": 6, "P": [872670213317, 1008176386667]}, {"bits": 40, "c": 1643, "p": 1099511626133, "b": 3, "r": 183251937689, "cofactor": 6, "P": [399061645862, 1052568205998]}, {"bits": 40, "c": 2099, "p": 1099511625677, "b": 4, "r": 183251937613, "cofactor": 6, "P": [933809515200, 760083008441]}, {"bits": 40, "c": 2783, "p": 1099511624993, "b": 5, "r": 183251937499, "cofactor": 6, "P": [616450293430, 642192298650]}, {"bits": 40, "c": 7763, "p": 1099511620013, "b": 6, "r": 183251936669, "cofactor": 6, "P": [731036541508, 753502690885]}, {"bits": 40, "c": 7799, "p": 1099511619977, "b": 7, "r": 183251936663, "cofactor": 6, "P": [30358962135, 1057169367762]}, {"bits": 40, "c": 8555, "p": 1099511619221, "b": 8, "r": 183251936537, "cofactor": 6, "P": [310343957608, 589022060040]}, {"bits": 40, "c": 12515, "p": 1099511615261, "b": 9, "r": 183251935877, "cofactor": 6, "P": [883095907342, 711493577976]}, {"bits": 40, "c": 14879, "p": 1099511612897, "b": 10, "r": 183251935483, "cofactor": 6, "P": [106896962364, 345868063398]}]')
AGG=json.loads('[{"J": 32, "ci": 0, "solves": 1200, "additions": 1038833728, "cyc": [0, 15976399, 0, 237981, 0, 14076, 0, 1291, 0, 191], "elig": [1022528159, 990175278, 958834902, 928486399, 899099202]}, {"J": 32, "ci": 1, "solves": 1200, "additions": 1078043392, "cyc": [0, 16573900, 0, 246902, 0, 14384, 0, 1453, 1, 209], "elig": [1061130920, 1027574070, 995066287, 963588027, 933106995]}, {"J": 32, "ci": 2, "solves": 1200, "additions": 1040143808, "cyc": [0, 15992346, 0, 237852, 0, 14080, 0, 1370, 0, 190], "elig": [1023822346, 991437281, 960064263, 929683102, 900263398]}, {"J": 32, "ci": 3, "solves": 1200, "additions": 1056280256, "cyc": [0, 16240914, 0, 242416, 0, 14390, 0, 1337, 0, 200], "elig": [1039705396, 1006818440, 974960113, 944107985, 914229966]}, {"J": 32, "ci": 4, "solves": 1200, "additions": 1047482048, "cyc": [0, 16101197, 0, 239091, 0, 14238, 0, 1436, 0, 183], "elig": [1031050309, 998446509, 966859689, 936272738, 906654425]}, {"J": 32, "ci": 5, "solves": 1200, "additions": 1038998976, "cyc": [0, 15979749, 0, 238324, 0, 13923, 0, 1460, 0, 203], "elig": [1022689648, 990329613, 958981442, 928624594, 899228135]}, {"J": 32, "ci": 6, "solves": 1200, "additions": 1063805376, "cyc": [0, 16358136, 0, 243333, 0, 14497, 0, 1421, 0, 190], "elig": [1047112162, 1013990012, 981903601, 950832464, 920744968]}, {"J": 32, "ci": 7, "solves": 1200, "additions": 1057239744, "cyc": [0, 16255599, 0, 242537, 0, 14222, 0, 1349, 0, 178], "elig": [1040650246, 1007733112, 975843642, 944964740, 915061445]}, {"J": 32, "ci": 8, "solves": 1200, "additions": 1042223168, "cyc": [0, 16019194, 0, 238589, 0, 14020, 0, 1346, 0, 190], "elig": [1025874181, 993435506, 962011593, 931579719, 902109501]}, {"J": 32, "ci": 9, "solves": 1200, "additions": 1052719424, "cyc": [0, 16189860, 0, 240698, 0, 14230, 0, 1406, 0, 169], "elig": [1036197467, 1003414975, 971657960, 940907073, 911129932]}, {"J": 64, "ci": 0, "solves": 400, "additions": 272576960, "cyc": [0, 2113008, 0, 16117, 0, 477, 0, 23, 0, 1], "elig": [270421943, 266129408, 261903943, 257745690, 253653233]}, {"J": 64, "ci": 1, "solves": 400, "additions": 270376064, "cyc": [0, 2097336, 0, 15980, 0, 449, 0, 30, 0, 0], "elig": [268236855, 263975706, 259781995, 255654799, 251593444]}, {"J": 64, "ci": 2, "solves": 400, "additions": 276452288, "cyc": [0, 2142039, 0, 16338, 0, 500, 0, 36, 0, 0], "elig": [274267983, 269917166, 265635508, 261422131, 257275437]}, {"J": 64, "ci": 3, "solves": 400, "additions": 267765888, "cyc": [0, 2075846, 0, 15942, 0, 466, 0, 22, 0, 0], "elig": [265648198, 261429843, 257277538, 253190432, 249167797]}, {"J": 64, "ci": 4, "solves": 400, "additions": 273841920, "cyc": [0, 2123309, 0, 16333, 0, 499, 0, 23, 0, 3], "elig": [271676335, 267362618, 263117154, 258939651, 254828457]}, {"J": 64, "ci": 5, "solves": 400, "additions": 261556160, "cyc": [0, 2027467, 0, 15218, 0, 447, 0, 33, 0, 1], "elig": [259487605, 255367135, 251311990, 247321542, 243394748]}, {"J": 64, "ci": 6, "solves": 400, "additions": 251046400, "cyc": [0, 1944566, 0, 14955, 0, 429, 0, 23, 0, 2], "elig": [249061016, 245106392, 241214077, 237383511, 233613731]}, {"J": 64, "ci": 7, "solves": 400, "additions": 263124800, "cyc": [0, 2037031, 0, 15677, 0, 477, 0, 20, 0, 2], "elig": [261046177, 256905664, 252830258, 248820051, 244873496]}, {"J": 64, "ci": 8, "solves": 400, "additions": 265096576, "cyc": [0, 2052052, 0, 15416, 0, 512, 0, 25, 0, 2], "elig": [263003161, 258833075, 254728260, 250688596, 246713058]}, {"J": 64, "ci": 9, "solves": 400, "additions": 266906368, "cyc": [0, 2067742, 0, 15942, 0, 477, 0, 28, 0, 2], "elig": [264796802, 260594398, 256458472, 252388285, 248382928]}]')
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
    counts={k:indecomp_count(k) for k in (1,2,3,4,5)}
    checks.append([counts[k] for k in (1,2,3,4)]==[1,1,4,27])
    checks.append(counts[5]==248)
    predicted={str(k):counts[k]/2**(k-1) for k in counts}
    for c in CURVES:
        p,r,b=c['p'],c['r'],c['b']
        checks.append(p==(1<<40)-c['c'] and r==(p+1)//6)
        checks.append(is_prime(p) and is_prime(r))
        checks.append((c['P'][1]**2-c['P'][0]**3-b)%p==0)
        checks.append(mul(r,tuple(c['P']),p) is None)
    measured={}
    for J in (32,64):
        ag=[a for a in AGG if a['J']==J]
        entry=dict(solves=sum(a['solves'] for a in ag),
                   additions=sum(a['additions'] for a in ag),
                   odd_lag_events=[sum(a['cyc'][i] for a in ag) for i in (0,2,4,6,8)])
        for k,lag in enumerate((2,4,6,8,10),1):
            ev=sum(a['cyc'][lag-1] for a in ag); el=sum(a['elig'][k-1] for a in ag)
            entry[f'c{k}']=dict(lag=lag,events=ev,eligible=el,
                                c=round(2*J**k*ev/el,4) if el else None)
        rng=random.Random(1797+J); boots=[]
        for _ in range(4000):
            samp=[rng.choice(ag) for _ in ag]
            ev=sum(a['cyc'][9] for a in samp); el=sum(a['elig'][4] for a in samp)
            boots.append(2*J**5*ev/el)
        boots.sort()
        entry['c5_cluster_ci']=[round(boots[100],4),round(boots[3899],4)]
        entry['c5_cluster_width']=round(boots[3899]-boots[100],4)
        measured[str(J)]=entry
        checks.append(entry['odd_lag_events'][:4]==[0,0,0,0] and entry['odd_lag_events'][4]<=2)
        checks.append(entry['solves']>0 and entry['c5']['events']>0)
    drift=round(measured['32']['c5']['c']-measured['64']['c5']['c'],4)
    ok=all(checks) and len(checks)>0
    out={"task":"T-1797","ok":ok,
         "indecomp_pairing_counts":{str(k):counts[k] for k in counts},
         "predicted_c":predicted,"measured":measured,
         "c5_drift_J32_minus_J64":drift,
         "c5_predicted":15.5,
         "j64_ci_width_criterion_0p6_met":measured['64']['c5_cluster_width']<=0.6}
    print(json.dumps(out,indent=1))
    print("ECDLP_RESULT_JSON: "+json.dumps(out))
    if not ok: raise SystemExit(1)
if __name__=="__main__": main()
