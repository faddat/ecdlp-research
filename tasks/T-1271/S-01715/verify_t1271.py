#!/usr/bin/env python3
"""T-1271 verifier (pure stdlib): rebuild exact S4, check degree/monomial stats,
recompute all F_p Macaulay ranks/ranges and check the prior measured u-degree record."""
import json, collections, io, contextlib, sys
import t1271_s4 as S4m
import t1271_rank as R

def main():
    st=json.load(open('t1271_stats.json')); ranks=json.load(open('t1271_ranks.json'))
    extra=json.load(open('t1271_ranks_extra.json')); prior=json.load(open('t1271_prior_degree.json'))
    F=S4m.S4(); F0={m:v for m,v in F.items() if m[4]==0}
    # S3 from the source coefficients
    c2,c1,c0=S4m.S3coef(S4m.V[0],S4m.V[1]); z=S4m.V[2]
    S3=S4m.add(S4m.add(S4m.mul(c2,S4m.mul(z,z)),S4m.mul(c1,z)),c0); S30={m:v for m,v in S3.items() if m[4]==0}
    assert len(F0)==191 and len(F)==540 and len(S30)==9 and len(S3)==13
    assert max(sum(m[:4]) for m in F0)==12 and max(max(m[i] for m in F0) for i in range(4))==4
    assert max(sum(m[:3]) for m in S30)==4 and max(max(m[i] for m in S30) for i in range(3))==2
    dh=dict(collections.Counter(sum(m[:4]) for m in F0)); assert dh=={3:20,6:68,9:68,12:35}
    assert all(sum(m[:4])%3==0 for m in F0)       # G3-invariant under diagonal x_i -> beta x_i
    assert any(m[i]%3 for m in F0 for i in range(4)) # but not a polynomial in u_i = x_i^3
    assert st['S4_a0_box_density']==round(191/625,4) or abs(st['S4_a0_box_density']-191/625)<1e-12
    # all 52 rank rows (4 primes x 2 families x d12..24) recomputed
    ncell=0; bad=0
    for p in (103,199,409,1009):
        with contextlib.redirect_stdout(io.StringIO()):
            o=R.run_p(p,11,7,2,3,range(12,25))
        assert o==ranks[str(p)],p
        for tag in ('a0','gen'):
            rec=o[tag]; dlist=[x['d'] for x in rec]; assert dlist==list(range(12,25))
            defs=[x['rank_def'] for x in rec]
            assert defs[:-1]==[0]*12 and defs[-1]==1
            assert rec[0]['cols']==455 and rec[-1]['rows']==910 and rec[-1]['cols']==2925
            ncell+=len(rec)
    # extra random (b,a_gen,c1,c2) parameter sets: d=23 full row rank, d=24 exactly deficit 1
    for p,rows in extra.items():
        for e in rows:
            for tag in ('a0','gen'):
                assert e['res'][tag][0]['rank_def']==0 and e['res'][tag][1]['rank_def']==1
    # prior T-0629 degree record (used, not re-interpolated here)
    assert prior['S4_x_total_degree']==12 and prior['S4_in_u_total_degree']==108 and prior['ratio_u_over_x']==9
    print(json.dumps({'ok':True,'rank_cells_recomputed':ncell,'primes':[103,199,409,1009],
                      'S4_a0_terms':191,'S4_generic_terms':540,'first_fall_degree':24,
                      'u_degree':108,'x_degree':12},separators=(',',':')))
if __name__=='__main__': main()
