#!/usr/bin/env python3
"""T-1527 stdlib verifier: recertify six new j0 curves and matched j!=0
controls, rebuild both interpolation domains, and replay all exact spectra and
four deterministic random-injection controls per curve."""
import json,random
from t1492_spectrum import isprime,order_curve,add,mul,xlist,interp,spectrum

def main():
    D=json.load(open('t1527_results.json')); rows=D['rows']; assert len(rows)==6
    H=z0=zz=0; c0=[0,0,0]; cz=[0,0,0]
    for i,row in enumerate(rows):
        p=row['p']; b=row['b']; r=row['r']; a=row['a_ctrl']; b2=row['b_ctrl']; h=row['h']
        assert isprime(p) and isprime(r) and 500<=r<=2000
        assert order_curve(p,0,b)==r and order_curve(p,a,b2)==r and (4*a**3+27*b2*b2)%p!=0
        P=tuple(row['P']); P2=tuple(row['P_ctrl'])
        assert (P[1]**2-P[0]**3-b)%p==0 and mul(r,P,p,0) is None
        assert (P2[1]**2-P2[0]**3-a*P2[0]-b2)%p==0 and mul(r,P2,p,a) is None
        assert h==(r-1)//2
        xs=xlist(P,p,0,r); xs2=xlist(P2,p,a,r); vals=list(range(1,h+1))
        sp=spectrum(interp(xs,vals,p)[0],h,p); sp2=spectrum(interp(xs2,vals,p)[0],h,p)
        for k in ('degree','nonzero','zero_coeffs_h','zero_coeffs_degspan','mod3_counts','first_nonzero','last_nonzero'):
            assert sp[k]==row['j0'][k] and sp2[k]==row['jneq'][k]
        for si in range(4):
            vv=random.Random(1527000+i*10+si).sample(range(r),h)
            assert spectrum(interp(xs,vv,p)[0],h,p)==row['random'][si]
        H+=h; z0+=sp['zero_coeffs_h']; zz+=sp2['zero_coeffs_h']
        for k in range(3): c0[k]+=sp['mod3_counts'][k]; cz[k]+=sp2['mod3_counts'][k]
    assert H==3426 and z0==2 and zz==3
    assert c0==[1142,1140,1142] and cz==[1141,1140,1142]
    print(json.dumps({'ok':True,'curves':6,'sides':2,'h_total':H,'j0_zeros':z0,'jneq_zeros':zz,'j0_mod3':c0,'jneq_mod3':cz},separators=(',',':')))
if __name__=='__main__': main()
