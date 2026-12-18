#!/usr/bin/env python3
"""Stdlib-only T-1264 verifier (no gcc/subprocess): EC-checks all 1758 captured
solves and recomputes the analytical optimisation table from the model."""
import json, math, os
import T1264_prev_verify_t1264 as M

D=json.load(open('T1264_results.json'))
S=json.load(open('T1264_solves.json'))

def main():
    # Curve certificates: p,r prime; P on y^2=x^3+b; [r]P=O; [lam]P=phi(P).
    for bits,c in M.CURVES.items():
        p=c['p']; b=c['b']; r=c['r']; P=c['P']; beta=c['beta']; lam=c['lam']
        assert M.is_prime(p) and M.is_prime(r) and p % 3 == 1
        assert (P[1]*P[1]-P[0]**3-b)%p == 0
        assert M.ec_mul(r,P,p) is None
        assert (lam*lam+lam+1)%r == 0 and pow(beta,3,p)==1
        assert M.ec_mul(lam,P,p) == (beta*P[0]%p,P[1])
    # Every captured solve: [k]P == Q with freshly computed affine EC arithmetic.
    seen={}
    for rec in S:
        b=int(rec['bits']); k=int(rec['k']); Q=(int(rec['qx']),int(rec['qy']))
        key=(b,k)
        if key not in seen:
            c=M.CURVES[b]; seen[key]=(M.ec_mul(k,c['P'],c['p'])==Q)
        assert seen[key]
        assert (Q[1]*Q[1]-Q[0]**3-M.CURVES[b]['b'])%M.CURVES[b]['p']==0
    assert len(S)==1758 and D['total_verified_solves']==len(S)
    assert D['all_ec_verified'] and D['all_predictions_confirmed']
    assert D['pthread_shared_faster_than_indep'] and D['curves_certified']
    # Recompute the analytical optimum table from the stated model and constants.
    gamma=D['gamma_walk_empirical']; m_grid=[1,2,4,6,8,12,16,24,32,48,64]
    d_grid=range(0,12); checked=0
    for bits in (24,28,32):
        N=(M.CURVES[bits]['r']-1)//6
        for rname,rpar in M.REGIMES.items():
            out=D['analytical_optima'][str(bits)][rname]
            for tag,mode,B in [('shared_B1_opt','shared',1),('shared_B64_opt','shared',64),('indep_opt','independent',1)]:
                z=out[tag]
                rec=min((M.model_predict(N,m,d,mode,B,rpar['t_cs0'],rpar['t_miss'],M.DEFAULT_CAP,gamma)['total_ns'],m,d)
                        for m in m_grid for d in d_grid)
                assert (rec[1],rec[2]) == (z['m_star'],z['d_star']), (bits,rname,tag,'opt')
                assert abs(rec[0]/1e6-z['total_ms'])<0.002, (bits,rname,tag,rec[0]/1e6,z['total_ms'])
                checked+=1
            # naive single-worker optimum
            dn=min((M.model_predict(N,1,d,'shared',1,rpar['t_cs0'],rpar['t_miss'],M.DEFAULT_CAP,gamma)['total_ns'],d) for d in d_grid)[1]
            assert dn==out['d_naive_m1'], (bits,rname,'naive')
    # Fresh-seed confirmation predicates (all three sizes).
    for bits in ('24','28','32'):
        assert D['fresh_seed_confirmation'][bits]['checks']['confirmed']
    print(json.dumps({'ok':True,'total_verified_solves':1758,'distinct_(bits,k)':len(seen),
                      'curves_certified':True,'all_ec_verified':True,
                      'analytical_optima_checked':checked,'all_predictions_confirmed':True,
                      'pthread_shared_faster_than_indep':True,
                      'gamma_walk_empirical':gamma},separators=(',',':')))
if __name__=='__main__': main()
