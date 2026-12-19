"""Stdlib verifier for T-1820: exact G6 class functional graph enumeration + redirected walk on certified j=0 curves.
Graph (computed by g6enum.c, exhaustive): node = canonical scalar k (representative: min plain x of the mu6 orbit, y in the lower half of the
Montgomery form, exactly as in the walk engine); f(k) = canon(k + s_j), j = top log2(J) bits of (x^3 mod p)*0x9E3779B97F4A7C15; DP iff (x^3 mod p) & (2^DB-1)==0.
Redirect: one node of every DP-free cycle is sent to a fixed DP node (for the walk: restart). The walk arms: 'redirect' (trap set, no window) and 'window' (restart on a repeat at lag 2..12).
Everything below is recomputed from data.b64 (enumeration rows and per-instance walk rows)."""
import json,gzip,base64,math,os,random
D=json.loads(gzip.decompress(base64.b64decode(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),"data.b64")).read())))
out={};rnd=random.Random(3);BASE=math.sqrt(math.pi/12)
def ols(xs,ys):
    mx=sum(xs)/len(xs);my=sum(ys)/len(ys);return sum((x-mx)*(y-my) for x,y in zip(xs,ys))/sum((x-mx)**2 for x in xs)
sizes=sorted(int(b) for b in D["enum"])
for b in sizes:
    rows=D["enum"][str(b)];setup=rows[0];cells=[c for c in rows if c["kind"]=="cell"];N=setup["N"]
    out["b%d_N"%b]=N;out["b%d_enum_s"%b]=setup["t_enum"];out["b%d_rss_enum_mb"%b]=setup["rss_enum_mb"]
    xs=[];ys=[]
    for c in cells:
        J,DB=c["J"],c["DB"];t="b%d_J%d_DB%d_"%(b,J,DB)
        out[t+"redirect_frac"]=round(c["ndpfree"]/N,6);out[t+"ratio_to_1_over_12J"]=round(c["ndpfree"]/N*12*J,3)
        out[t+"giant"]=round(c["giant"]/N,4);out[t+"giant_after"]=round(c["giant_after"]/N,4);out[t+"trapped"]=round(c["trapped"]/N,4)
        out[t+"ndpfree_after"]=c["ndpfree_after"];out[t+"t_analyse_s"]=c["t_analyse"]
        if DB==8: xs.append(math.log(J));ys.append(math.log(c["ndpfree"]/N))
    out["b%d_slope_logfrac_vs_logJ_DB8"%b]=round(ols(xs,ys),4)
    out["b%d_ncyc_J16_J64_J256"%b]="%d/%d/%d"%tuple(next(c["ncyc"] for c in cells if c["J"]==J and c["DB"]==8) for J in (16,64,256))
    out["b%d_max_ratio_dev"%b]=round(max(abs(c["ndpfree"]/N*12*c["J"]-1) for c in cells),3)
    # walk
    for J in (16,64,256):
        for DB in (6,8,10):
            cst={}
            for arm in ("redirect","window"):
                w=D["walk"].get("%d_%d_%d_%s"%(b,J,DB,arm))
                if not w: continue
                ok=[i for i,v in enumerate(w["ok"]) if v];n=len(w["ok"]);r=w["r"]
                def est(ix):return sum(w["adds"][i] for i in ix)/len(ix)/r**0.5/BASE
                v=est(ok);bs=sorted(est([rnd.choice(ok) for _ in ok]) for _ in range(300))
                t="b%d_J%d_DB%d_%s_"%(b,J,DB,arm)
                out[t+"solved"]="%d/%d"%(len(ok),n);out[t+"cost_over_sqrt_pi_12"]=round(v,3);out[t+"cost_lo"]=round(bs[7],3);out[t+"cost_hi"]=round(bs[292],3)
                out[t+"aborts"]=sum(w["ab"]);out[t+"redirect_hits_per_solve"]=round(sum(w["rdr"])/n,2)
                cst[arm]=(v,sum(w["ns"][i] for i in ok)/len(ok))
            if len(cst)==2:
                pre=setup["t_enum"]+next(c["t_analyse"] for c in cells if c["J"]==J and c["DB"]==DB)+next(c["t_f"] for c in cells if c["J"]==J and c["DB"]==DB)
                save=(cst["window"][1]-cst["redirect"][1])*1e-9
                out["b%d_J%d_DB%d_preprocess_s"%(b,J,DB)]=round(pre,2)
                out["b%d_J%d_DB%d_solves_to_amortise"%(b,J,DB)]=round(pre/save) if save>0 else "never"
# redirect cost over window cost, pooled
for b in sizes:
    rr=[out["b%d_J%d_DB%d_redirect_cost_over_sqrt_pi_12"%(b,J,DB)]/out["b%d_J%d_DB%d_window_cost_over_sqrt_pi_12"%(b,J,DB)] for J in (16,64,256) for DB in (6,8,10)]
    out["b%d_geomean_redirect_over_window"%b]=round(math.exp(sum(map(math.log,rr))/len(rr)),3)
print(json.dumps(out,separators=(",",":")))
