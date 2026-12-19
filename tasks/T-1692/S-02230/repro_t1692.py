#!/usr/bin/env python3
"""T-1692 deterministic stdlib verifier: reduced rerun (1 instance per size, all
methods, n verified) + recomputation of published statistics from out_t1692.json."""
import json, math, random, sys
import t1692

rng=random.Random(20261219)
chk={}
for bits in (16,20,24):
    p,bb,N,P,beta,lam=t1692.gen_curve(bits,rng)
    rr=random.Random(12345+bits)
    n=rr.randrange(1,N); Q=t1692.mul_free(p,bb,n,P)
    class C: pass
    ctx=C(); ctx.p=p; ctx.b=bb; ctx.N=N; ctx.seed=1; ctx.adds=0
    r={}
    ns,mems=t1692.bsgs_standard(ctx,P,Q); r["standard"]=bool(ns is not None and t1692.mul_free(p,bb,ns,P)==Q)
    ctx.adds=0
    nl,meml=t1692.bsgs_lattice(ctx,P,Q,beta,lam); r["lattice"]=bool(nl is not None and t1692.mul_free(p,bb,nl,P)==Q)
    ctx.adds=0
    nf,memf=t1692.folded_walk(ctx,P,Q,beta,lam); r["folded"]=bool(nf is not None and t1692.mul_free(p,bb,nf,P)==Q)
    chk[str(bits)]=r
full=json.load(open("out_t1692.json"))
stats={}
for bits,s in full.items():
    stats[bits]={m:round(sum(v)/len(v),4) for m,v in s["per_instance"].items()}
    stats[bits]["verification_failures"]=s["verification_failures"]
out={"reduced_rerun_all_n_verified":chk,"published_mean_adds_over_sqrtn":stats}
print("ECDLP_RESULT_JSON:"+json.dumps(out,separators=(",",":")))
