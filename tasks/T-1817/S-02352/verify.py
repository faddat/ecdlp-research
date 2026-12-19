"""Stdlib verifier for T-1817 (per-solve records). Row = [bits, fold(0=G3 phi-only, 1=G6 phi+negation), curve, inst, ok, additions, DP events, fruitless-cycle events (restarts), J, DB, r].
Canonical min-x folded DP walks, instant restart on any lag 2..12 repeat, J=ceil(0.5 r^(1/4)), DB=round(log2(sqrt(r)/4)); certified j=0 curves, every solve checked [k]P==Q in the engine.
Closed forms: p_fc(G3)=2/(9 J^2) per step, p_fc(G6)=1/(6J); restarts/DP = p_fc/theta_eff; gamma = (restarts/DP)*J/r^(1/4); beta = 2^-DB/theta_eff, theta_eff = DP events per addition.
Slope check controls the DP end-game term x=2^DB/sqrt(r) (T-1794 form): ops/sqrt(r) = a + b*x + c*ln r over sizes, c is the size drift at fixed x."""
import json,gzip,base64,random,math,os
R=json.loads(gzip.decompress(base64.b64decode(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),"data.b64")).read())))
rnd=random.Random(17);out={};SIZES=sorted({x[0] for x in R})
by={}
for x in R: by.setdefault((x[0],x[1]),{}).setdefault(x[2],[]).append(x)
def agg(L):
    n=len(L);ok=sum(x[4] for x in L);ad=sum(x[5] for x in L);dp=sum(x[6] for x in L);cy=sum(x[7] for x in L);return n,ok,ad,dp,cy,L[0][8],L[0][9],sum(x[10] for x in L)/n
def est(cl,d):
    L=[x for c in cl for x in d[c]];n,ok,ad,dp,cy,J,DB,r=agg(L);th=dp/ad
    return {"rd":cy/dp,"gamma":cy/dp*J/r**0.25,"beta":2.0**-DB/th,"ops":ad/n/r**0.5,"pfc":cy/ad/((2/(9*J*J)) if L[0][1]==0 else 1/(6*J))}
def ci(d,key):
    cs=sorted(d);b=est(cs,d)[key];bs=sorted(est([rnd.choice(cs) for _ in cs],d)[key] for _ in range(1000));return b,bs[25],bs[974]
for b in SIZES:
    for f,nm in ((0,"g3"),(1,"g6")):
        d=by[(b,f)];L=[x for c in d for x in d[c]];n,ok,ad,dp,cy,J,DB,r=agg(L)
        t="b%d_%s_"%(b,nm);out[t+"solved"]="%d/%d"%(ok,n);out[t+"J"]=J;out[t+"DB"]=DB
        for key in ("rd","gamma","beta","ops","pfc"):
            v,lo,hi=ci(d,key);out[t+key]=round(v,4);out[t+key+"_lo"]=round(lo,4);out[t+key+"_hi"]=round(hi,4)
v,lo,hi=ci(by[(40,0)],"gamma");out["b40_g3_gamma_excludes_0.078"]=not(lo<=0.078<=hi);out["b40_g3_gamma_excludes_1/12"]=not(lo<=1/12<=hi)
v,lo,hi=ci(by[(44,0)],"gamma");out["b44_g3_gamma_excludes_0.078"]=not(lo<=0.078<=hi);out["b44_g3_gamma_excludes_1/12"]=not(lo<=1/12<=hi)
# slopes
def solve3(A,y):   # least squares via normal equations, 3 params
    n=len(A);M=[[sum(A[k][i]*A[k][j] for k in range(n)) for j in range(3)] for i in range(3)];v=[sum(A[k][i]*y[k] for k in range(n)) for i in range(3)]
    for i in range(3):
        p=max(range(i,3),key=lambda r_:abs(M[r_][i]));M[i],M[p]=M[p],M[i];v[i],v[p]=v[p],v[i]
        for j in range(i+1,3):
            f=M[j][i]/M[i][i]
            for k in range(i,3):M[j][k]-=f*M[i][k]
            v[j]-=f*v[i]
    c=[0]*3
    for i in (2,1,0):c[i]=(v[i]-sum(M[i][k]*c[k] for k in range(i+1,3)))/M[i][i]
    return c
def fit(sel,fold):
    xs=[];ys=[];lr=[]
    for b in SIZES:
        d=by[(b,fold)];cs=sel[b];e=est(cs,d);L=[x for c in cs for x in d[c]];J,DB=L[0][8],L[0][9];r=sum(x[10] for x in L)/len(L)
        xs.append(2.0**DB/r**0.5);ys.append(e["ops"]);lr.append(math.log(r))
    n=len(xs);mx=sum(lr)/n;my=sum(ys)/n;simple=sum((a-mx)*(y-my) for a,y in zip(lr,ys))/sum((a-mx)**2 for a in lr)
    c=solve3([[1,xs[k],lr[k]] for k in range(n)],ys);return simple,c[2],c[1]
full={b:sorted(by[(b,0)]) for b in SIZES}
base=fit(full,0);bs=[fit({b:[rnd.choice(full[b]) for _ in full[b]] for b in SIZES},0) for _ in range(1000)]
for i,nm in enumerate(("slope_ops_vs_lnr","drift_c_at_fixed_x","endgame_coeff_b")):
    s=sorted(t[i] for t in bs);out["g3_%s"%nm]=round(base[i],4);out["g3_%s_lo"%nm]=round(s[25],4);out["g3_%s_hi"%nm]=round(s[974],4)
out["g3_drift_contains_0"]=out["g3_drift_c_at_fixed_x_lo"]<=0<=out["g3_drift_c_at_fixed_x_hi"]
out["g3_simple_slope_contains_0"]=out["g3_slope_ops_vs_lnr_lo"]<=0<=out["g3_slope_ops_vs_lnr_hi"]
print(json.dumps(out,separators=(",",":")))
