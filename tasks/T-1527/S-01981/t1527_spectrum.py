#!/usr/bin/env python3
"""T-1527: exact signed-log Lagrange coefficient spectra on six new j0 curves
r in [500,2000], matched j!=0 controls and deterministic random injections.
Convention: S={x([n]P):1<=n<=h}, h=(r-1)/2, value n=min(n,r-n)."""
import json,time,random
from t1492_spectrum import order_curve,find_point,mul,xlist,interp,spectrum,isprime

ctl=json.load(open('t1527_controls_raw.json'))
def main():
    t0=time.time(); rows=[]; assert len(ctl)==6
    for i,c in enumerate(ctl):
        p=c['p']; b=c['b']; r=c['r']; P=tuple(c['j0_P']); a=c['a']; b2=c['b2']
        assert isprime(p) and isprime(r) and 500<=r<=2000
        assert order_curve(p,0,b)==r and order_curve(p,a,b2)==r and (4*a**3+27*b2*b2)%p!=0
        assert mul(r,P,p,0) is None and (P[1]**2-P[0]**3-b)%p==0
        P2=find_point(p,a,b2); assert mul(r,P2,p,a) is None
        h=(r-1)//2; assert h==(r-1)//2
        xs=xlist(P,p,0,r); xs2=xlist(P2,p,a,r)
        vals=list(range(1,h+1))
        co,_=interp(xs,vals,p); sp=spectrum(co,h,p)
        co2,_=interp(xs2,vals,p); sp2=spectrum(co2,h,p)
        rnds=[]
        for si in range(4):
            rng=random.Random(1527000+i*10+si); vv=rng.sample(range(r),h)
            cc,_=interp(xs,vv,p); rnds.append(spectrum(cc,h,p))
        row={'i':i,'p':p,'b':b,'r':r,'h':h,'P':list(P),'a_ctrl':a,'b_ctrl':b2,'P_ctrl':list(P2),
             'j0':sp,'jneq':sp2,'random':rnds}
        rows.append(row); print('row',p,r,h,sp['degree'],sp['zero_coeffs_h'],sp['mod3_counts'], 'ctr',sp2['zero_coeffs_h'],sp2['mod3_counts'],flush=True)
    out={'rows':rows,'seconds':round(time.time()-t0,1)}
    json.dump(out,open('t1527_results.json','w'),separators=(',',':')); print('DONE',out['seconds'])
if __name__=='__main__': main()
