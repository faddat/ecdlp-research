#!/usr/bin/env python3
"""Reproduce T-1666 (reduced): 2 paired sessions at 30 bits, m in {1,4,16},
shared-table BSGS, additions per solve vs Kuhn-Struik sqrt(pi*r/(2m)). Deterministic."""
import json, math, random, sys
import exp_t1666 as e

MS=[1,4,16]; SESS=2; SEED0=1001
res={m:[] for m in MS}; ok=True
rbar=0.0
for s in range(SESS):
    c,P=e.gen_curve(30,(SEED0+s)*1000003+7)
    rbar+=c.r/SESS
    rng=random.Random((SEED0+s)*7919+13)
    Ks=[rng.randrange(1,c.r) for _ in range(32)]
    T=[e.mul(P,k,c.p,c.b) for k in Ks]
    for m in MS:
        ctr=[0]
        ks=e.solve_session(c,P,T,m,ctr)
        ok = ok and all(ks[i]==Ks[i] for i in range(m))
        res[m].append(ctr[0]/m)
aps={str(m):sum(res[m])/len(res[m]) for m in MS}
pred={str(m):math.sqrt(math.pi*rbar/(2*m)) for m in MS}
ratio={str(m):aps[str(m)]/pred[str(m)] for m in MS}
out={"ok":ok,"all_k_verified":ok,"r_mean":rbar,"aps":aps,"prediction_sqrt_pi_r_over_2m":pred,
     "ratio_measured_over_prediction":ratio,
     "sqrt_m_law_check":{"aps_ratio_m16_over_m1":aps["16"]/aps["1"],"expected_sqrt16":4.0}}
print("ECDLP_RESULT_JSON:"+json.dumps(out,separators=(",",":")))
