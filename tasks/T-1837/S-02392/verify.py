"""Stdlib verifier for T-1837 (fold-parity cycle coefficients c_k = rate(lag 2k) * 2 J^k on the negation class walk).
Model: abstract group Z_N, N = 2^61-1 (no curve arithmetic), class {x,-x}, canonical representative chosen by a hash bit of |x| (the analogue of 'y in the lower half'),
jump index = uniform hash of the representative, x' = canon(x + a_i) with a random table of J entries; restart (fresh random point, history cleared) on any repeat at lag 1..10,
on a distinguished point (hash density 2^-12) or after 163840 steps without either (the trail cap 40*2^DB). Rate = events with shortest lag l / eligible steps (steps with >= l steps of history).
Row = [J, seed, steps, cap_restarts, events lag1..10, eligible steps lag1..10].  c_k is predicted N_k/2^(k-1) = 1, 1/2, 1, 27/8, 31/2 (N = 1,1,4,27,248)."""
import json,gzip,base64,random,math,os,itertools
D=json.loads(gzip.decompress(base64.b64decode(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),"data.b64")).read())))
out={};rnd=random.Random(21)
def enum_N(k):
    n=2*k;cnt=0
    def pairings(rem):
        if not rem: yield [];return
        a=rem[0]
        for j in range(1,len(rem)):
            b=rem[j];rest=rem[1:j]+rem[j+1:]
            for p in pairings(rest): yield [(a,b)]+p
    for p in pairings(list(range(n))):
        partner={}
        for a,b in p: partner[a]=b;partner[b]=a
        ok=True
        for i in range(n):
            for j in range(i+1,n,2):          # even-length proper contiguous segments [i..j]
                if (i,j)==(0,n-1): continue
                if all(i<=partner[t]<=j for t in range(i,j+1)): ok=False;break
            if not ok:break
        if ok: cnt+=1
    return cnt
out["N_1_to_5_by_enumeration"]="/".join(str(enum_N(k)) for k in range(1,6))
PRED={1:1.0,2:0.5,3:1.0,4:27/8,5:248/16}
byJ={}
for r in D: byJ.setdefault(r[0],[]).append(r)
def agg(rows):
    ev=[sum(r[4+i] for r in rows) for i in range(10)];el=[sum(r[14+i] for r in rows) for i in range(10)];return ev,el
def ck(rows,k,J):
    ev,el=agg(rows);return ev[2*k-1]/el[2*k-1]*2*J**k
for J in sorted(byJ):
    rows=byJ[J];ev,el=agg(rows);out["J%d_chunks"%J]=len(rows);out["J%d_steps_e9"%J]=round(sum(r[2] for r in rows)/1e9,1);out["J%d_cap_restarts"%J]=sum(r[3] for r in rows)
    out["J%d_odd_lag_events"%J]="/".join(str(ev[l-1]) for l in (1,3,5,7,9))
    out["J%d_lag10_events"%J]=ev[9]
    for k in range(1,6):
        v=ck(rows,k,J);bs=sorted(ck([rnd.choice(rows) for _ in rows],k,J) for _ in range(500));t="J%d_c%d"%(J,k)
        out[t]=round(v,3);out[t+"_lo"]=round(bs[12],3);out[t+"_hi"]=round(bs[487],3)
    out["J%d_c5_pred_in_CI"%J]=out["J%d_c5_lo"%J]<=15.5<=out["J%d_c5_hi"%J]
# fit c5(J)=C(1-a/J)  <=>  c5 = C + B/J, B=-C a; weighted LS (Poisson weights) and bootstrap over chunks
def fit(sel):
    pts=[]
    for J in sorted(byJ):
        ev,el=agg(sel[J]);c=ev[9]/el[9]*2*J**5;sd=c/math.sqrt(max(ev[9],1));pts.append((1/J,c,sd))
    S=sum(1/s**2 for _,_,s in pts);Sx=sum(x/s**2 for x,_,s in pts);Sy=sum(y/s**2 for _,y,s in pts);Sxx=sum(x*x/s**2 for x,_,s in pts);Sxy=sum(x*y/s**2 for x,y,s in pts)
    B=(S*Sxy-Sx*Sy)/(S*Sxx-Sx**2);C=(Sy-B*Sx)/S;return C,-B/C
base=fit(byJ);bs=[fit({J:[rnd.choice(byJ[J]) for _ in byJ[J]] for J in byJ}) for _ in range(500)]
for i,nm in enumerate(("fit_C","fit_a")):
    s=sorted(b[i] for b in bs);out[nm]=round(base[i],3);out[nm+"_lo"]=round(s[12],3);out[nm+"_hi"]=round(s[487],3)
out["C_contains_15.5"]=out["fit_C_lo"]<=15.5<=out["fit_C_hi"]

# one-parameter test: c5(J)=15.5*(1-a/J), a fitted; chi^2 with Poisson errors (dof = #J - 1); a CI by bootstrap over chunks
def fit1(sel,full=False):
    num=0;den=0;pts=[]
    for J in sorted(byJ):
        ev,el=agg(sel[J]);c=ev[9]/el[9]*2*J**5;sd=c/math.sqrt(max(ev[9],1));pts.append((J,c,sd))
        w=1/sd**2;x=15.5/J;num+=w*(15.5-c)*x;den+=w*x*x
    a=num/den;chi=sum(((c-15.5*(1-a/J))/sd)**2 for J,c,sd in pts);return a,chi
a0,chi0=fit1(byJ);bs1=sorted(fit1({J:[rnd.choice(byJ[J]) for _ in byJ[J]] for J in byJ})[0] for _ in range(500))
out["fit1_a"]=round(a0,3);out["fit1_a_lo"]=round(bs1[12],3);out["fit1_a_hi"]=round(bs1[487],3);out["fit1_chi2"]=round(chi0,2);out["fit1_dof"]=len(byJ)-1
# deficits of c_k at fixed predictions: a_k = J*(1 - c_k/pred_k), pooled over J by inverse-variance (small-J dominated)
for k in range(1,5):
    vals=[]
    for J in sorted(byJ):
        v=ck(byJ[J],k,J);ev,el=agg(byJ[J]);sd=v/math.sqrt(max(ev[2*k-1],1));vals.append((J*(1-v/PRED[k]),J*sd/PRED[k]))
    w=[1/s**2 for _,s in vals];out["a_%d"%k]=round(sum(a*x for (a,_),x in zip(vals,w))/sum(w),3)
print(json.dumps(out,separators=(",",":")))
