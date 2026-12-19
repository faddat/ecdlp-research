#!/usr/bin/env python3
"""Build the instance set: certified j=0 curves of a given bit length, with lambda and targets."""
import importlib.util, json, random, sys
spec=importlib.util.spec_from_file_location("gc","/private/tmp/claude-501/s/340809081069/scratchpad/t1617/gen_curves.py")
gc=importlib.util.module_from_spec(spec); spec.loader.exec_module(gc)
bits=int(sys.argv[1]); ncurves=int(sys.argv[2]); ntgt=int(sys.argv[3]); seed=int(sys.argv[4])
cs,tried=gc.find_curves(bits,ncurves,seed)
rng=random.Random(seed*7919+bits)
inst=[]
for ci,c in enumerate(cs):
    p,b,r,beta,Px,Py=c['p'],c['b'],c['r'],c['beta'],c['Px'],c['Py']
    P=(Px,Py)
    assert gc.is_prime(p) and gc.is_prime(r)
    assert (Py*Py-Px*Px*Px-b)%p==0
    assert (4*0+27*b*b)%p!=0
    assert gc.ec_mul(r,P,p,b) is None
    assert p%3==1 and pow(beta,3,p)==1 and beta!=1
    s=gc.tonelli((-3)%r,r); inv2=pow(2,-1,r)
    lam=None
    for L in ((-1+s)*inv2%r,(-1-s)*inv2%r):
        if gc.ec_mul(L,P,p,b)==(beta*Px%p,Py): lam=L
    assert lam is not None and (lam*lam+lam+1)%r==0
    for t in range(ntgt):
        n=rng.randrange(1,r); Q=gc.ec_mul(n,P,p,b)
        inst.append({'curve':ci,'p':p,'b':b,'beta':beta,'r':r,'lam':lam,
                     'Px':Px,'Py':Py,'Qx':Q[0],'Qy':Q[1],'n':n})
print(json.dumps({'bits':bits,'ncurves':len(cs),'ntargets':ntgt,'tried_primes':tried,'instances':inst}))
