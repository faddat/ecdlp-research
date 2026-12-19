"""Stdlib verifier for T-1805: finite-J correction of the fresh-entry ratio of the negation walk (A=2) to the j=0 class walk (A=6).
Closed form (no fitted parameter):  R_fresh(J,W) = R_raw * ((1-1/(2J))/(1-1/(6J)))**(W-1)  ~  3*exp(-(W-1)/(3J)).
Data: per-curve sums (adds, lag-2 events, lag-2 events within W steps of the previous escape, W in 1,2,3,4,6,8,12,16),
44-bit curves, DB=8, random-different-jump escape, 20 curves x 11 targets per cell.  Cluster bootstrap over curves."""
import json,gzip,base64,random,math,os
D=json.loads(gzip.decompress(base64.b64decode(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),"data.b64")).read())))
WV=[1,2,3,4,6,8,12,16]
def ratio(J,q,idx):
    n=[D["neg_%d"%J][i] for i in idx]; g=[D["g6_%d"%J][i] for i in idx]
    f=lambda L:(sum(a[1]-(a[2+q] if q is not None else 0) for a in L)/sum(a[0] for a in L))
    return f(n)/f(g)
out={}; rnd=random.Random(5); NC=len(D["neg_64"]); errs=[]; cover=0; tot=0
for J in (64,256):
    raw=ratio(J,None,range(NC)); out["J%d_raw"%J]=round(raw,4)
    bs=sorted(ratio(J,None,[rnd.randrange(NC) for _ in range(NC)]) for _ in range(1000))
    out["J%d_raw_ci_lo"%J]=round(bs[25],4); out["J%d_raw_ci_hi"%J]=round(bs[974],4)
    for q,W in enumerate(WV):
        m=ratio(J,q,range(NC)); pred=raw*((1-1/(2*J))/(1-1/(6*J)))**(W-1)
        bs=sorted(ratio(J,q,[rnd.randrange(NC) for _ in range(NC)]) for _ in range(1000))
        out["J%d_W%d_fresh"%(J,W)]=round(m,4); out["J%d_W%d_pred"%(J,W)]=round(pred,4)
        out["J%d_W%d_in_ci"%(J,W)]=bs[25]<=pred<=bs[974]
        if W>=3: errs.append(abs(m/pred-1))
        tot+=1; cover+=bs[25]<=pred<=bs[974]
out["max_rel_err_W_ge_3"]=round(max(errs),4); out["pred_in_ci_count"]=cover; out["cells"]=tot
out["lead_order_J64_W16"]=round(3*math.exp(-15/(3*64)),4)
print(json.dumps(out,separators=(",",":")))
