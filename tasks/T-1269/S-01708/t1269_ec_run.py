#!/usr/bin/env python3
"""T-1269 EC part: blind EC r-adding collision steps, spectral_best vs median random table.
Pure stdlib at run time (tables chosen earlier via exact numpy DFT)."""
import random, math, json, time

CURVES = {
 'C16': dict(p=41141,a=14189,b=10040,r=41011,P=(1,6907)),
 'C18': dict(p=185267,a=36508,b=57907,r=185183,P=(2,138680)),
 'I001':dict(p=16417519,a=10228913,b=11336049,r=16411033,P=(652033,2706993)),
}

def add(P,Q,a,p):
    if P is None: return Q
    if Q is None: return P
    x1,y1=P; x2,y2=Q
    if x1==x2:
        if (y1+y2)%p==0: return None
        m=(3*x1*x1+a)*pow(2*y1,-1,p)%p
    else: m=(y2-y1)*pow(x2-x1,-1,p)%p
    x3=(m*m-x1-x2)%p
    return (x3,(m*(x1-x3)-y1)%p)

def mul(k,P,a,p):
    R=None
    while k:
        if k&1: R=add(R,P,a,p)
        P=add(P,P,a,p); k>>=1
    return R

def one_trial(cv, S, d, seed, maxsteps=2000000):
    p,a,b,r,P=cv['p'],cv['a'],cv['b'],cv['r'],cv['P']
    M=[mul(x,P,a,p) for x in S]; s=len(S)
    rng=random.Random(seed); Q=mul(d,P,a,p)
    seen={}; steps=0; trails=0
    while steps<maxsteps:
        u=rng.randrange(r); v=rng.randrange(r)
        R=add(mul(u,P,a,p),mul(v,Q,a,p),a,p); aa=u; bb=v; trails+=1
        while True:
            old=seen.get(R)
            if old is not None:
                a0,b0=old
                if b0!=bb:
                    cand=(a0-aa)*pow((bb-b0)%r,-1,r)%r
                    if mul(cand,P,a,p)==Q:
                        return steps+1, trails, True
                break   # self/collision with same b: start new trail
            seen[R]=(aa,bb)
            j=rng.randrange(s)
            if R is None:R=M[j]
            else:R=add(R,M[j],a,p)
            aa=(aa+S[j])%r; steps+=1
    return steps,trails,False

def mean_ci(x, B=2000, seed=1):
    import statistics
    rng=random.Random(seed); n=len(x); bs=sorted(statistics.mean(rng.choices(x,k=n)) for _ in range(B))
    return statistics.mean(x), (bs[int(.025*B)], bs[int(.975*B)-1])

def run_tables():
    T=json.load(open('t1269_ec_tables.json'))
    out={}
    for name,cv in CURVES.items():
      if name=='I001': svals=['16']
      else: svals=['8','16','32']
      out[name]={}
      for s in svals:
        for kind in ('median','best'):
          S=T[name][s][kind+'_S']
          sts=[]; okc=0; trs=0
          for i in range(100):
            d=1+(hashlib_seed(name,s,kind,i)%(cv['r']-1))
            st,tr,ok=one_trial(cv,S,d,1000000+i*7+ (0 if kind=='median' else 500000))
            sts.append(st); trs+=tr; okc+=ok
          m,ci=mean_ci(sts)
          out[name].setdefault(s,{})[kind]={'mean':m,'ci95':ci,'norm':m/math.sqrt(math.pi*cv['r']/2),'n_trials':100,'verified':okc,'mean_trails':trs/100,'lam':T[name][s][kind+'_lam'],'S':S,'steps':sts}
          print(name,s,kind,'mean',round(m,1),'norm',round(out[name][s][kind]['norm'],3),'ok',okc,'lam',round(T[name][s][kind+'_lam'],3),flush=True)
    json.dump(out,open('t1269_ec_results.json','w'))
    return out

def hashlib_seed(name,s,kind,i):
    # deterministic without process hash randomization
    import zlib
    return zlib.crc32(f"{name}|{s}|{kind}|{i}".encode()) & 0xffffffff

if __name__=='__main__':
    t=time.time(); run_tables(); print('elapsed',time.time()-t)
