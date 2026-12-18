"""T-1424 verifier (stdlib): certifies the 30 curves, re-verifies every stored solve ([found]P == [n]P on the real curve, 4200 solves),
recomputes all cell aggregates from data.json and checks them against analytic predictions.
Simulator: byz.c (C, not run here). Model summary: W=64 workers in lockstep (honest and withholders walk a plain 32-adding walk), DP rate 1/2^dpbits;
Byzantine types cycle F1 random-fabricate, F2 copy-fabricate (poison: stored point, fresh random scalars), R replay (resubmit a stored record), W withhold.
Policies: 0 trust-all (final check [n]P=Q only; failed candidate evicts both records), 1 verify-every-DP (fixed-base check X=aP+bQ, 4-bit windows;
failure blacklists the worker and purges its records), 2 spot-check q=0.1 (+ both records of every collision are verified before the final check)."""
import json, math, random, statistics as st, time
def isprime(n):
    if n<2: return False
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n%a==0: return n==a
    d=n-1;s=0
    while d%2==0:d//=2;s+=1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x=pow(a,d,n)
        if x in (1,n-1):continue
        for _ in range(s-1):
            x=x*x%n
            if x==n-1:break
        else:return False
    return True
def add(P,Q,p):
    if P is None:return Q
    if Q is None:return P
    if P[0]==Q[0]:
        if (P[1]+Q[1])%p==0:return None
        l=3*P[0]**2*pow(2*P[1],-1,p)%p
    else:l=(Q[1]-P[1])*pow(Q[0]-P[0],-1,p)%p
    x=(l*l-P[0]-Q[0])%p;return (x,(l*(P[0]-x)-P[1])%p)
def mul(k,P,p):
    R=None
    while k:
        if k&1:R=add(R,P,p)
        P=add(P,P,p);k>>=1
    return R
W=64;Q_SPOT=0.1
def boot(v,rng,B=400):
    n=len(v);xs=sorted(sum(v[rng.randrange(n)] for _ in range(n))/n for _ in range(B));return [round(xs[int(.025*B)],3),round(xs[int(.975*B)],3)]
def main():
    t0=time.time();D=json.load(open("data.json"));rng=random.Random(5);out={}
    curves={}
    for b in (28,32,36):
        cs=json.load(open("curves%d.json"%b));curves[b]=cs
        for c in cs:
            assert c["p"].bit_length()==b and isprime(c["p"]) and isprime(c["r"]) and c["p"]%3==1 and (c["P"][1]**2-c["P"][0]**3-c["b"])%c["p"]==0
            assert mul(c["r"],tuple(c["P"]),c["p"]) is None and abs(c["p"]+1-c["r"])<=2*math.isqrt(c["p"])+1
    out["curves_certified"]=sum(len(v) for v in curves.values())
    checked=0;bad=0
    for grp in ("main","pureF1"):
        for key,cell in D[grp].items():
            b=int(key.split("|")[0]);sol=cell["solves"]
            for i,(n,found,rounds,walk) in enumerate(sol):
                c=curves[b][i//10];P=tuple(c["P"]);p=c["p"]
                Qn=mul(n,P,p);ok=mul(found,P,p)==Qn and Qn is not None;checked+=1;bad+=0 if ok else 1
    out["solves_verified"]=checked;out["solves_failed"]=bad
    cells=D["main"]
    table=[]
    for b in (28,32,36):
        nwin=(curves[b][0]["r"].bit_length()+3)//4
        for f in (0.0,0.1,0.25,0.5):
            for pol in (0,1,2):
                cell=cells["%d|%s|%d"%(b,f,pol)];S=cell["sums"];sol=cell["solves"];n=len(sol)
                sqs=[math.sqrt(curves[b][i//10]["r"]) for i in range(n)]
                walk=[x[3]/s for x,s in zip(sol,sqs)];rd=[x[2] for x in sol]
                vcost=(S["vadds"]+S["setup_adds"])/n/st.mean(sqs)
                fake=S["sub"][0]+S["sub"][1];stored=S["stored"][0]+S["stored"][1]
                table.append({"bits":b,"f":f,"policy":pol,"n":n,"walk_over_sqrt_r":[round(st.mean(walk),3)]+boot(walk,rng),"rounds_mean":round(st.mean(rd),1),
                  "server_adds_over_sqrt_r":round(vcost,3),"total_over_sqrt_r":round(st.mean(walk)+vcost,3),"verified_records_per_solve":round(S["vrecs"]/n,1),
                  "fake_submitted":fake,"fake_stored":stored,"fake_stored_rate":round(stored/fake,4) if fake else None,
                  "byz_blacklisted_per_solve":round(S["byz_black"]/n,2),"byz_per_solve":S["nbyz"]/n,"honest_blacklisted":S["honest_black"],
                  "honest_dps_evicted_per_solve":round(S["honest_lost"]/n,1),"final_check_fail_per_solve":round(S["finalfail"]/n,2),
                  "per_record_verify_adds":round(S["vadds"]/S["vrecs"],2) if S["vrecs"] else None,"per_record_verify_adds_predicted":round(2*nwin*15/16-1,2)})
    out["table"]=table
    # baseline (f=0, all policies pooled, identical algorithm)
    chk=[]
    for b in (28,32,36):
        w0=[];r0=[]
        for pol in (0,1,2):
            c=cells["%d|0.0|%d"%(b,pol)]["solves"];w0+=[x[3]/math.sqrt(curves[b][i//10]["r"]) for i,x in enumerate(c)];r0+=[x[2] for x in c]
        for f in (0.1,0.25,0.5):
            nbyz=round(f*W);nw=len([k for k in range(nbyz) if k%4==3]);nonwalk=nbyz-nw
            pred_r=W/(W-nbyz);pred_w=(W-nonwalk)/(W-nbyz)
            for pol in (0,1,2):
                c=cells["%d|%s|%d"%(b,f,pol)]["solves"];m_r=st.mean(x[2] for x in c)/st.mean(r0);m_w=st.mean(x[3]/math.sqrt(curves[b][i//10]["r"]) for i,x in enumerate(c))/st.mean(w0)
                chk.append({"bits":b,"f":f,"policy":pol,"rounds_ratio":round(m_r,3),"rounds_ratio_pred":round(pred_r,3),"walk_ratio":round(m_w,3),"walk_ratio_pred":round(pred_w,3)})
    out["capacity_check"]=chk
    out["capacity_rounds_ratio_mean_abs_dev"]=round(st.mean(abs(c["rounds_ratio"]/c["rounds_ratio_pred"]-1) for c in chk),3)
    out["capacity_walk_ratio_mean_abs_dev"]=round(st.mean(abs(c["walk_ratio"]/c["walk_ratio_pred"]-1) for c in chk),3)
    # spot-check detection, pure F1 behaviour
    sp=[]
    for key,cell in D["pureF1"].items():
        H=cell["f1m_hist"];S=cell["sums"];q=Q_SPOT
        pd=sum(c*(1-(1-q)**m) for m,c in H);ps=sum(c*(1-q)*(1-(1-q)**m)/q for m,c in H);nwk=sum(c for m,c in H)
        sp.append({"cell":key,"workers":nwk,"detected_obs":S["f1det"],"detected_pred":round(pd,1),"stored_obs":S["stored"][0],"stored_pred":round(ps,1)})
    out["spot_check_pureF1"]=sp
    out["spot_detect_rel_dev_max"]=round(max(abs(s["detected_obs"]/s["detected_pred"]-1) for s in sp),3)
    out["spot_stored_rel_dev_max"]=round(max(abs(s["stored_obs"]/s["stored_pred"]-1) for s in sp),3)
    out["min_solves_per_cell"]=min(len(c["solves"]) for c in cells.values())
    out["honest_false_blacklist_total"]=sum(c["sums"]["honest_black"] for g in ("main","pureF1") for c in D[g].values())
    out["ok"]=bad==0 and out["min_solves_per_cell"]>=50 and out["honest_false_blacklist_total"]==0
    out["seconds"]=round(time.time()-t0,1);print(json.dumps(out))
main()
