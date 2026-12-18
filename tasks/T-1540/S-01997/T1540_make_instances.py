#!/usr/bin/env python3
"""Build T-1540's 100-pair-per-size instance file from S-01995's 20 certified curves/size.
For each certified curve keep 1 secret from S-01995 and add 4 deterministic new targets."""
import json, random

def add(P,Q,p):
    if P is None: return Q
    if Q is None: return P
    x1,y1=P; x2,y2=Q
    if x1==x2 and (y1+y2)%p==0: return None
    m=((3*x1*x1*pow(2*y1,-1,p)) if P==Q else (y2-y1)*pow(x2-x1,-1,p))%p
    x3=(m*m-x1-x2)%p
    return x3,(m*(x1-x3)-y1)%p

def mul(k,P,p):
    R=None
    while k:
        if k&1: R=add(R,P,p)
        P=add(P,P,p); k>>=1
    return R

def main():
    oldsel=json.load(open('ecdlp/s01995/t1533_selected.json'))
    old=[list(map(int,l.split())) for l in open('ecdlp/s01995/t1533_instances.txt')]
    out=[]; sel=[]
    nidx=0
    for bits in (40,44,48):
        base=[i for i,s in enumerate(oldsel) if s['bits']==bits]
        assert len(base)==20
        for bi in base:
            s=oldsel[bi]; z=old[bi]; p,b,r=z[1],z[2],z[3]; P=(z[4],z[5]); beta,lam=z[8],z[9]
            assert (P[1]*P[1]-P[0]*P[0]*P[0]-b)%p==0
            ks=[s['k']]
            for t in range(1,5):
                rr=random.Random(154000000+bi*101+t)
                k=rr.randrange(1,r)
                while k in ks: k=rr.randrange(1,r)
                ks.append(k)
            for t,k in enumerate(ks):
                Q=mul(k,P,p); assert Q is not None
                seed = s['seed'] if t==0 else random.Random(154100000+bi*101+t).getrandbits(64)
                out.append([nidx,p,b,r,P[0],P[1],Q[0],Q[1],beta,lam,seed])
                sel.append(dict(bits=bits,base_curve=bi,curve=s['curve'],p=p,b=b,r=r,beta=beta,lam=lam,k=k,seed=seed,target=t))
                nidx+=1
    with open('ecdlp/t1540_instances.txt','w') as f:
        for z in out: f.write(' '.join(map(str,z))+'\n')
    json.dump(sel,open('ecdlp/t1540_selected.json','w'),separators=(',',':'))
    from collections import Counter
    print(len(out),Counter(x['bits'] for x in sel), 'verified all Q already during construction')
if __name__=='__main__': main()
