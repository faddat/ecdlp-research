#!/usr/bin/env python3
"""Stdlib verifier for corrected T-1289 blind real-EC table experiment.
- recomputes t1289_real_summary.json from the 72 C rows (same deterministic analyzer)
- calls no compiler and does not run C; all 761 success records are EC-checked
- independently replays one 24-bit success by rebuilding the offline table and
  walking H <- H + P in pure Python (recomputing use of the exact C RNG)."""
import json,math,io,contextlib,importlib,sys
import T1264_prev_verify_t1264 as M

def loadjsonl(p): return [json.loads(x) for x in open(p) if x.strip()]
def main():
    rows_path='t1289_real_rows.jsonl'; sol_path='t1289_real_solves.jsonl'; sum_path='t1289_real_summary.json'
    before=open(sum_path).read()
    with contextlib.redirect_stdout(io.StringIO()): importlib.import_module('t1289_real_analyze')
    assert open(sum_path).read()==before, 'analyzer summary changed'
    S=json.load(open(sum_path)); R=S['rows']; sol=loadjsonl(sol_path)
    assert S['cells']==len(R)==72 and S['total_successes']==761 and S['total_verified']==761 and S['total_hits']==761
    assert all(r['successes']==r['verified']==r['hits'] and r['n']==100 for r in R)
    # Group the 761 success records and check each scalar with Python affine EC.
    g={}
    for z in sol:
        b=z['bits']; c=M.CURVES[b]
        assert z['verified'] is True
        Q=(z['Qx'],z['Qy']); cand=z['cand']; n=z['n']
        assert cand==n and M.ec_mul(cand,c['P'],c['p'])==Q
        g[(b,z['S'],z['T'])]=g.get((b,z['S'],z['T']),0)+1
    assert sum(g.values())==761
    for r in R: assert g.get((r['bits'],r['S'],r['T']),0)==r['successes']
    # One exact 24-bit online replay from public Q: rebuild offline table and walk H<-H+P.
    rec=sol[0]; b=rec['bits']; Sv=rec['S']; Tv=rec['T']; trial=rec['trial']; n=rec['n']; Q=(rec['Qx'],rec['Qy']); cand0=rec['cand']
    c=M.CURVES[b]; p=c['p']; r=c['r']; P=c['P']; beta=c['beta']; lam=c['lam']
    MASK=(1<<64)-1
    def mix64(z):
        z=(z^(z>>30))*0xBF58476D1CE4E5B9&MASK; z=(z^(z>>27))*0x94D049BB133111EB&MASK; return (z^(z>>31))&MASK
    def nxt(st):
        st=(st+0x9E3779B97F4A7C15)&MASK; return mix64(st),st
    def can(x):return min(x,beta*x%p,beta*beta*x%p)
    st=((305419896^0x12345678)^0x9E3779B97F4A7C15)&MASK
    d=[]
    for j in range(256):
        z,st=nxt(st); d.append(1+z%(r-1))
    D=[M.ec_mul(x,P,p) for x in d]
    z,st=nxt(st); a0=1+z%(r-1); H=M.ec_mul(a0,P,p)
    A=[];keys=[];seen=set();a=a0;step=0
    while len(A)<668:
        k=can(H[0])
        if k not in seen: seen.add(k); A.append(a); keys.append(k)
        a=(a+d[step%256])%r; H=M.ec_add(H,D[step%256],p); step+=1
    rng=(305419896^(b*1000000007&MASK)^(Sv*1000003&MASK)^(Tv*9176&MASK)^(trial*0x9E3779B97F4A7C15&MASK))&MASK
    z,rng=nxt(rng); nn=1+z%(r-1); z,rng=nxt(rng); t0=z%r
    assert nn==n
    tab=dict(zip(keys[:Sv],A[:Sv]))
    H=M.ec_add(Q,M.ec_mul(t0,P,p),p); tt=t0; found=None; G=[1,r-1,lam,(r-lam)%r,lam*lam%r,(r-lam*lam%r)%r]
    for j in range(Tv):
        ai=tab.get(can(H[0]))
        if ai is not None:
            for q in G:
                cand=(q*ai-tt)%r
                if M.ec_mul(cand,P,p)==Q: found=cand;break
            if found is not None:break
        H=M.ec_add(H,P,p); tt=(tt+1)%r
    assert found==cand0 and found==n
    print(json.dumps({'ok':True,'cells':72,'trials':7200,'successes':761,'verified':761,'ec_checked_all_761':True,
        'replayed_record':{'bits':b,'S':Sv,'T':Tv,'trial':trial,'found':found},'summary_recomputed':True},separators=(',',':')))
if __name__=='__main__': main()
