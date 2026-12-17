#!/usr/bin/env python3
"""T-1125 measured time-memory Pareto experiment (additive-scalar group simulation).

Curves are three certified prime-order curves (24/28/32 p-bits) from S-01230.
Group operations are simulated in the isomorphic cyclic additive group Z/rZ
(generic group with additive notation); every solved scalar is checked on the
actual elliptic curve by [n]P == Q.
"""
import json, math, random, time
import t1114_gen as G

CURVES=[
 {'bits':24,'p':16777213,'a':3926857,'b':15222626,'r':16777571,'P':[1,4371923]},
 {'bits':28,'p':268435399,'a':64516665,'b':35650437,'r':268421369,'P':[1,206351279]},
 {'bits':32,'p':4294967291,'a':4041900550,'b':1089857415,'r':4295093441,'P':[2,2434584676]},
]
MASK64=(1<<64)-1

def mix64(x):
    z=(x+0x9E3779B97F4A7C15)&MASK64
    z=((z^(z>>30))*0xBF58476D1CE4E5B9)&MASK64
    z=((z^(z>>27))*0x94D049BB133111EB)&MASK64
    return z^(z>>31)

def ceil_sqrt(n):
    s=math.isqrt(n)
    return s if s*s>=n else s+1

def bsgs_trial(r,d,m):
    """Standard capped BSGS on the additive cyclic group: baby table 0..m-1.
    Returns (dguess, ops, peak_labels). op count includes the baby enumeration
    (m-1 adds), the one add for mP, and all giant-step subtractions."""
    assert 1<=m<=r
    # baby table is literally the set {0,...,m-1} in additive notation.
    # m-1 additions enumerate it; one more addition gives mP.
    ops=m
    gamma=d
    i=0
    while gamma>=m:
        gamma-=m
        if gamma<0: gamma+=r
        ops+=1; i+=1
        if i> r//m+2: raise RuntimeError('bsgs loop')
    return (i*m+gamma)%r, ops, m

def rho_trial(r,d,budget,seed,dp_bits=4,L=64,max_ops=80_000_000):
    """Memory-capped distinguished-point rho walk.
    Each walk starts at a fresh random (a,b) representation and runs until its
    first distinguished point (x with dp_bits low zero bits).  The table of
    endpoint labels is capped at `budget`; after the cap, new distinct endpoints
    are not stored but still compared against the table.  One group operation is
    one addition of a step.  Table labels only are counted in peak storage.
    """
    rng=random.Random(seed)
    alpha=[rng.randrange(r) for _ in range(L)]
    beta=[rng.randrange(r) for _ in range(L)]
    mask=(1<<dp_bits)-1
    stepval=[(alpha[j]+beta[j]*d)%r for j in range(L)]
    table={}; ops=0; walks=0; peak=0
    max_walk = 16 * (1 << dp_bits)   # abandon a stuck walk after 16*theta steps
    while True:
        a=rng.randrange(r); b=rng.randrange(r); x=(a+b*d)%r; walks+=1
        wops=0
        while True:
            if (x & mask)==0:
                got=table.get(x)
                if got is not None:
                    a0,b0=got
                    den=(b-b0)%r
                    if den:
                        dg=((a0-a)*pow(den,r-2,r))%r
                        return dg,ops,peak,walks
                    break
                if len(table)<budget:
                    table[x]=(a,b)
                    if len(table)>peak: peak=len(table)
                break
            if wops >= max_walk:
                break
            j=mix64(x)&(L-1)
            a+=alpha[j]
            if a>=r: a-=r
            b+=beta[j]
            if b>=r: b-=r
            x+=stepval[j]
            if x>=r: x-=r
            ops+=1; wops+=1
            if ops>max_ops:
                return None,ops,peak,walks

def ec_verify(c,d):
    P=tuple(c['P']); Q=G.ec_mul(d,P,c['a'],c['p'])
    return G.ec_mul(d,P,c['a'],c['p'])==Q, Q

def main():
    t0=time.time()
    out={'curves':CURVES,'budget_fractions':['1/16','1/8','1/4','1/2'],'dp_bits':4,'step_table_L':64,'bsgs_trials':20,'rho_trials':30,'cells':{},'full_bsgs':{}}
    for c in CURVES:
        bits=c['bits']; r=c['r']; s=ceil_sqrt(r)
        # certificate checks
        assert G.is_prime(c['p']) and G.is_prime(r)
        assert (c['P'][1]**2-(c['P'][0]**3+c['a']*c['P'][0]+c['b']))%c['p']==0
        assert G.ec_mul(r,tuple(c['P']),c['a'],c['p']) is None
        assert (r-(c['p']+1))**2 <= 4*c['p']
        budgets=[s//16,s//8,s//4,s//2]
        cell={'bits':bits,'sqrt_r_ceil':s,'p':c['p'],'a':c['a'],'b':c['b'],'r':r,'P':c['P'],'budgets':budgets,'bsgs':[],'rho':[]}
        for bi,B in enumerate(budgets):
            # 10 random secrets for capped BSGS
            opsl=[]; peaks=[]; solved=0
            for ti in range(20):
                d=random.Random(1000000+bits*1000+bi*97+ti).randrange(1,r)
                dg,ops,peak=bsgs_trial(r,d,B)
                assert dg==d
                # actual EC verification for every solve
                Q=G.ec_mul(d,tuple(c['P']),c['a'],c['p'])
                assert G.ec_mul(dg,tuple(c['P']),c['a'],c['p'])==Q
                opsl.append(ops); peaks.append(peak); solved+=1
            cell['bsgs'].append({'budget_labels':B,'fraction':'1/'+str(s//B if s%B==0 else ''),'trial_ops':opsl,'trial_peaks':peaks,'mean_ops':sum(opsl)/len(opsl),'min_ops':min(opsl),'max_ops':max(opsl),'solved':solved})
            # 3 random secrets for memory-capped DP rho
            rops=[]; rpeaks=[]; reps=[]; rsolved=0
            for ti in range(30):
                d=random.Random(3000000+bits*1000+bi*97+ti).randrange(1,r)
                dg,ops,peak,epochs=rho_trial(r,d,B,seed=7000000+bits*100+bi*17+ti)
                assert dg==d
                Q=G.ec_mul(d,tuple(c['P']),c['a'],c['p'])
                assert G.ec_mul(dg,tuple(c['P']),c['a'],c['p'])==Q
                rops.append(ops); rpeaks.append(peak); reps.append(epochs); rsolved+=1
            cell['rho'].append({'budget_labels':B,'trial_ops':rops,'trial_peaks':rpeaks,'trial_epochs':reps,'mean_ops':sum(rops)/len(rops),'min_ops':min(rops),'max_ops':max(rops),'solved':rsolved})
            print('bits',bits,'budget',B,'bsgs mean',cell['bsgs'][-1]['mean_ops'],'rho mean',cell['rho'][-1]['mean_ops'],'elapsed',round(time.time()-t0,1),flush=True)
        # full-memory BSGS control: m=ceil(sqrt(r))
        opsl=[];peaks=[]
        for ti in range(20):
            d=random.Random(2000000+bits*100+ti).randrange(1,r)
            dg,ops,peak=bsgs_trial(r,d,s); assert dg==d
            Q=G.ec_mul(d,tuple(c['P']),c['a'],c['p']); assert G.ec_mul(dg,tuple(c['P']),c['a'],c['p'])==Q
            opsl.append(ops);peaks.append(peak)
        out['full_bsgs'][str(bits)]={'m':s,'trial_ops':opsl,'mean_ops':sum(opsl)/len(opsl),'min_ops':min(opsl),'max_ops':max(opsl),'peak':s,'solved':20}
        out['cells'][str(bits)]=cell
    out['seconds']=round(time.time()-t0,2)
    json.dump(out,open('t1125_results.json','w'),indent=1)
    print('DONE',out['seconds'],flush=True)

if __name__=='__main__':
    main()
