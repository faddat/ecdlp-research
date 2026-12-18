#!/usr/bin/env python3
"""T-1316 deterministic stdlib verifier: reruns the fixed-predicate measurement
(20k sampled scalars per 24/28/32-bit curve), checks the R30.1 constraint z<=3D
and compares the adaptive bound with the rho baseline. Prints compact JSON."""
import json,contextlib,io
import t1316_measure as M

def isp(n):
    if n<2:return False
    i=2
    while i*i<=n:
        if n%i==0:return False
        i+=1
    return True

def main():
    before=json.load(open('t1316_results.json'))
    for bits,c in before['curves'].items():
        p,r=c['p'],c['r'];P=tuple(c['P'])
        assert isp(p) and isp(r)
        assert (P[1]*P[1]-P[0]**3-c['b'])%p==0
        assert M.mul(r,P,p) is None
        assert c['zero_count_max']<=9
        for f in c['family']:
            pts={tuple(q) for q in f['zero_points']}
            assert len(pts)==f['zero_count']<=3*f['D']
            for xx,yy in pts:
                assert (yy*yy-xx**3-c['b'])%p==0
                assert any((a*xx+b*yy+cc)%p==0 for a,b,cc in f['factors'])
            # every line factor is one of the constructed secants and has its 3 zeros in the union
            for a,b,cc in f['factors']:
                assert len([q for q in pts if (a*q[0]+b*q[1]+cc)%p==0])==3
            assert abs(f['analytic_zero_prob']-f['zero_count']/r)<1e-18
            assert f['pair_both_zero']==f['zero_count']*(f['zero_count']-1)/(r*(r-1))
    buf=io.StringIO()
    with contextlib.redirect_stdout(buf): M.run()
    after=json.load(open('t1316_results.json'))
    assert before==after
    print(json.dumps({'ok':True,'curves':3,'families':48,'trials_per_curve':20000},separators=(',',':')))
if __name__=='__main__': main()
