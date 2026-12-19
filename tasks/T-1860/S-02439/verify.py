import json, math
# Aggregates: EC J=32 (T-1838), seq standard J=32 (T-1838), seq J=64 (this run, filled by make script)
PRED=[1,0.5,1,3.375,15.5,88.4375]
EC32=[1.0000,0.4919,0.9661,3.1226,13.427,70.43]
EC32_EV=[332355443,4947666,294038,28758,3742,594]
SEQ32=[0.9998,0.4919,0.9649,3.1046,13.4806,76.15]
SEQ32_EV=[119950784,1786039,106032,10326,1357,232]
SEQ64_SHARDS=[{"steps": 2500000000, "seed": 1860001, "restarts": 19530936, "eligB": 2499999988, "cycA": [19379226, 146882, 4593, 212, 23, 0], "eligA": [2480469063, 2441560122, 2403258116, 2365557564, 2328447472, 2291919770], "rawB": [19531666, 453545, 17483, 918, 76, 4], "cleanB": [19531666, 148066, 4632, 213, 23, 0]}, {"steps": 2500000000, "seed": 1860002, "restarts": 19526331, "eligB": 2499999988, "cycA": [19373755, 147871, 4456, 226, 21, 2], "eligA": [2480473668, 2441573748, 2403281385, 2365588477, 2328486545, 2291966068], "rawB": [19526258, 454255, 17535, 943, 57, 6], "cleanB": [19526258, 149058, 4489, 229, 21, 2]}, {"steps": 2500000000, "seed": 1860004, "restarts": 19529998, "eligB": 2499999988, "cycA": [19377367, 148033, 4351, 234, 12, 1], "eligA": [2480470001, 2441562093, 2403261828, 2365564282, 2328458115, 2291933610], "rawB": [19529908, 453637, 17483, 926, 56, 3], "cleanB": [19529908, 149242, 4388, 234, 12, 1]}]
# indecomposable pairing enumeration
def pairings(pos):
    if not pos: yield []; return
    a=pos[0]
    for i in range(1,len(pos)):
        b=pos[i]; rest=pos[1:i]+pos[i+1:]
        for restp in pairings(rest): yield [(a,b)]+restp
def indecomp(p,k):
    s=set()
    for a,b in p: s.add((a,b))
    for L in range(2,2*k,2):
        for start in range(0,2*k-L+1):
            sub=set(range(start,start+L))
            if all((a in sub)==(b in sub) for a,b in p): return False
    return True
N=[]
for k in range(1,7):
    cnt=sum(1 for p in pairings(list(range(2*k))) if indecomp(p,k))
    N.append(cnt)
assert N==[1,1,4,27,248,2830],N
assert [N[k]/2**k for k in range(6)]==PRED
# alpha fit (event-weighted) from EC J32
num=den=0.0
for k in range(2,7):
    x=(k*(k-1)/2)/32; y=1-EC32[k-1]/PRED[k-1]; w=EC32_EV[k-1]
    num+=w*x*y; den+=w*x*x
alpha=num/den
def formula(k,J): return PRED[k-1]*(1-alpha*(k*(k-1)/2)/J)
# seq J64 aggregate
cyc=[0]*6; elig=[0]*6; steps=0
for sh in SEQ64_SHARDS:
    steps+=sh["steps"]
    for i in range(6): cyc[i]+=sh["cycA"][i]; elig[i]+=sh["eligA"][i]
seq64=[2*64**(k+1)*cyc[k]/elig[k] for k in range(6)]
out={"pairing_N":N,"alpha_fit":alpha,
 "formula_J32":[formula(k,32) for k in range(1,7)],
 "formula_J64":[formula(k,64) for k in range(1,7)],
 "prediction_stated_before_J64":[1,0.4966,0.9794,3.236,14.43,79.3],
 "ec32":EC32,"seq32":SEQ32,
 "seq64_steps":steps,"seq64_cycA":cyc,"seq64_eligA":elig,"seq64_c":seq64,
 "seq64_poisson_rel":[1/math.sqrt(c) if c else None for c in cyc]}
print("ECDLP_RESULT_JSON: "+json.dumps(out))
