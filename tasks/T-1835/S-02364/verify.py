"""Stdlib verifier for T-1835. Row = [arm, curve, inst, ok, additions, lag2, lag3, lag4, rw2(W=1,4,12,50,200,1000,3000,100000)].
G6 class walk (phi + negation, min-x canonical), certified 48-bit j=0 prime-order curves (20 curves x 6 targets = 120 solves per arm, all verified [k]P==Q in the engine),
J=64, DB=12, 16 walkers, cycle detection lags 2..4. Arms: random different jump, index+1, restart. rw2[q] = lag-2 events whose walker had an escape within the previous W[q] steps (since its last DP).
A_eff = additions/(J * lag-2 count) with 'fresh' = events not chained (no escape in previous W steps). Cluster bootstrap over curves (paired across arms)."""
import json,gzip,base64,random,os
D=json.loads(gzip.decompress(base64.b64decode(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),"data.b64")).read())))
WV=[1,4,12,50,200,1000,3000,100000];J=64;rnd=random.Random(4);out={}
by={}
for x in D: by.setdefault(x[0],{}).setdefault(x[1],[]).append(x)
curves=sorted(by["random"]);NB=500;boot=[[rnd.choice(curves) for _ in curves] for _ in range(NB)]
def ae(arm,sel,q):
    rows=[x for c in sel for x in by[arm][c]];ad=sum(x[4] for x in rows);l2=sum(x[5]-(x[8+q] if q is not None else 0) for x in rows);return ad/(J*l2)
def ci(f):
    v=f(curves);bs=sorted(f(s) for s in boot);return v,bs[int(.025*NB)],bs[int(.975*NB)-1]
for arm in ("random","index1","restart"):
    rows=[x for c in curves for x in by[arm][c]];t=arm+"_"
    out[t+"solved"]="%d/%d"%(sum(x[3] for x in rows),len(rows));out[t+"lag2_per_1e5_adds"]=round(1e5*sum(x[5] for x in rows)/sum(x[4] for x in rows),1)
    out[t+"lag4_events"]=sum(x[7] for x in rows);out[t+"max_lag4_in_one_solve"]=max(x[7] for x in rows)
    for q,W in [(None,"raw")]+list(enumerate(WV)):
        v,lo,hi=ci(lambda s:ae(arm,s,q));k="%sAeff_W%s"%(t,W);out[k]=round(v,3);out[k+"_lo"]=round(lo,3);out[k+"_hi"]=round(hi,3)
    out[t+"chained_frac_W1"]=round(sum(x[8] for x in rows)/sum(x[5] for x in rows),4);out[t+"chained_frac_W4"]=round(sum(x[9] for x in rows)/sum(x[5] for x in rows),4);out[t+"chained_frac_W12"]=round(sum(x[10] for x in rows)/sum(x[5] for x in rows),4)
for q,W in [(None,"raw")]+list(enumerate(WV)):
    v,lo,hi=ci(lambda s:ae("index1",s,q)/ae("random",s,q));out["ratio_index1_over_random_W%s"%W]=round(v,3);out["ratio_lo_W%s"%W]=round(lo,3);out["ratio_hi_W%s"%W]=round(hi,3)
v,lo,hi=ci(lambda s:ae("index1",s,None)/ae("random",s,None));out["raw_excess_x"]=round(1/v,3)
out["excess_persists_at_W12"]=out["ratio_hi_W12"]<0.8 or out["ratio_lo_W12"]>1.2
print(json.dumps(out,separators=(",",":")))
