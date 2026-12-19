"""Stdlib verifier for T-1823. Row = [rule, DB, curve, inst, ok, additions, restarts, r, clock_breaks, cycle_events].
Negation-map DP rho (A=2), 40-bit certified j=0 curves (16 curves x 13 targets = 208 per cell), J=64, 16 walkers, lag-2..12 cycle trigger.
Rules: I = index+1 escape (merge-preserving, no break), R = random different jump on a cycle (break), D1/D2 = index+1 escape plus a deterministic re-seed clock:
every T = 128 / 256 steps since the last DP or restart the jump function is re-salted (all merges across salts broken).
cost = mean over solves of (additions + 11*restarts)/sqrt(r).  Model under test: cost = B + K*W, B = cost of rule I at the same DB,
W = expected wasted trail length between breaks: geometric trail length mean L=2^DB; D: W = L*exp(-T/L); R: W = L*(mu L)/(1+mu L), mu = 1/(A J)."""
import json,gzip,base64,random,math,os
D=json.loads(gzip.decompress(base64.b64decode(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),"data.b64")).read())))
rnd=random.Random(9);out={}
cells={}
for x in D: cells.setdefault((x[0],x[1]),{}).setdefault(x[2],[]).append(x)
def cost(rows):
    ok=[x for x in rows if x[4]];return sum((x[5]+11*x[6])/x[7]**0.5 for x in ok)/len(ok)
def W(rule,DB,J=64,A=2):
    L=2.0**DB;mu=1/(A*J)
    if rule=="I":return 0.0
    if rule=="R":return L*mu*L/(1+mu*L)
    T={"D1":128,"D2":256}[rule];return L*math.exp(-T/L)
NB=400;curves=sorted({x[2] for x in D})
def draw():return [rnd.choice(curves) for _ in curves]
boot=[draw() for _ in range(NB)]          # same curve resamples for every cell (paired)
def est(rule,DB,sel):
    d=cells[(rule,DB)];return cost([x for c in sel for x in d[c]])
res={}
for DB in (9,10,12):
    for rule in ("I","R","D1","D2"):
        v=est(rule,DB,curves);bs=[est(rule,DB,s) for s in boot];res[(rule,DB)]=(v,bs)
        d=cells[(rule,DB)];L=[x for c in d for x in d[c]];t="DB%d_%s_"%(DB,rule)
        s=sorted(bs);out[t+"solved"]="%d/%d"%(sum(x[4] for x in L),len(L));out[t+"cost"]=round(v,3);out[t+"cost_lo"]=round(s[10],3);out[t+"cost_hi"]=round(s[389],3);out[t+"W"]=round(W(rule,DB),1)
# per-cell K with CI, paired with B of the same resample
Ks=[];cellsK=[]
for DB in (9,10,12):
    for rule in ("R","D1","D2"):
        w=W(rule,DB);v,bs=res[(rule,DB)];vb,bb=res[("I",DB)]
        K=(v-vb)/w;kb=sorted((a-b)/w for a,b in zip(bs,bb));t="DB%d_%s_"%(DB,rule)
        out[t+"K"]=round(K,5);out[t+"K_lo"]=round(kb[10],5);out[t+"K_hi"]=round(kb[389],5);Ks.append((rule,DB,K,kb[10],kb[389],w))
# shared K: least squares of (cost-B) on W through origin, then does the line cover every cell CI?
num=sum(res[(r_,DB)][0]*0 for r_,DB,*_ in Ks)
sw=sum(w*w for *_,w in Ks);sK=sum((k*w)*w for _,_,k,_,_,w in Ks)/sw
out["shared_K"]=round(sK,5);miss=0
for rule,DB,K,lo,hi,w in Ks:
    pred=sK*w;vb=res[("I",DB)][0];v,bs=res[(rule,DB)];s=sorted(bs)
    inside=s[10]<=vb+pred<=s[389];out["DB%d_%s_shared_line_covers_cell_CI"%(DB,rule)]=inside;miss+=not inside
out["cells_missed_by_shared_K"]=miss;out["cells"]=len(Ks)
out["K_ratio_D1_over_R_by_DB"]="/".join("%.1f"%(next(k for r_,d_,k,*_ in Ks if r_=="D1" and d_==DB)/next(k for r_,d_,k,*_ in Ks if r_=="R" and d_==DB)) for DB in (9,10,12))
out["K_pairs_differ_beyond_CI"]=all(next(lo for r_,d_,k,lo,hi,w in Ks if r_=="D1" and d_==DB)>next(hi for r_,d_,k,lo,hi,w in Ks if r_=="R" and d_==DB) for DB in (9,10,12))
# breaks per trail and excess
for DB in (9,10,12):
    for rule,T in (("D1",128),("D2",256)):
        out["DB%d_%s_excess_over_I"%(DB,rule)]=round(res[(rule,DB)][0]-res[("I",DB)][0],3);out["DB%d_%s_breaks_per_trail_L_over_T"%(DB,rule)]=round(2.0**DB/T,1)
    out["DB%d_R_excess_over_I"%DB]=round(res[("R",DB)][0]-res[("I",DB)][0],3)
print(json.dumps(out,separators=(",",":")))
