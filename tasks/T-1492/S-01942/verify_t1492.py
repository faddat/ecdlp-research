#!/usr/bin/env python3
"""T-1492 stdlib verifier: recertify 8 j0 curves and matched j!=0 controls, rebuild
S and exact Newton/Lagrange spectra, and replay deterministic random injections."""
import json,random
from t1492_spectrum import isprime, order_curve, add, mul, find_point, xlist, interp, spectrum

def main():
    D=json.load(open('t1492_results.json')); rows=D['rows']; assert len(rows)==8
    z0=zz=0; H=0; c0=[0,0,0]; cz=[0,0,0]
    for i,row in enumerate(rows):
        p=row['p']; b=row['b']; r=row['r']; a2=row['control_jneq']['a']; b2=row['control_jneq']['b']
        assert isprime(p) and isprime(r) and p%3==1 and 50<=r<=400
        assert order_curve(p,0,b)==r and order_curve(p,a2,b2)==r
        assert (4*a2**3+27*b2*b2)%p!=0
        h=(r-1)//2; assert row['h']==h
        P=tuple(row['P']); P2=tuple(row['control_jneq']['P'])
        assert (P[1]**2-P[0]**3-b)%p==0 and mul(r,P,p,0) is None
        assert (P2[1]**2-P2[0]**3-a2*P2[0]-b2)%p==0 and mul(r,P2,p,a2) is None
        xs=xlist(P,p,0,r); xs2=xlist(P2,p,a2,r)
        assert len(set(xs))==h and len(set(xs2))==h
        vals=list(range(1,h+1))
        co,_=interp(xs,vals,p); sp=spectrum(co,h,p)
        co2,_=interp(xs2,vals,p); sp2=spectrum(co2,h,p)
        # compare explicit metric fields (control dict includes a,b,P, skip)
        for k in ('degree','nonzero','zero_coeffs_h','zero_coeffs_degspan','mod3_counts','first_nonzero','last_nonzero'):
            assert sp[k]==row['j0'][k] and sp2[k]==row['control_jneq'][k]
        assert len(row['random'])==4
        for sidx in range(4):
            vv=random.Random(1492000+i*10+sidx).sample(range(r),h)
            cc,_=interp(xs,vv,p); ss=spectrum(cc,h,p); assert ss==row['random'][sidx]
        H+=h; z0+=sp['zero_coeffs_h']; zz+=sp2['zero_coeffs_h']
        for k in range(3): c0[k]+=sp['mod3_counts'][k]; cz[k]+=sp2['mod3_counts'][k]
    assert H==360 and z0==4 and zz==7 and c0==[119,119,118] and cz==[117,117,119]
    print(json.dumps({'ok':True,'curves':8,'h_total':H,'j0_zeros':z0,'jneq_zeros':zz,'j0_mod3':c0,'jneq_mod3':cz},separators=(',',':')))
if __name__=='__main__': main()
