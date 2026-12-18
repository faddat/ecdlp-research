#!/usr/bin/env python3
"""Deterministic benchmark: Pollard rho on j=0 curves E: y^2 = x^3 + b over F_p with p = 1 mod 3,
comparing generic rho vs rho over order-6 automorphism classes <-1, phi>, phi(x,y)=(beta*x,y).
Instance generator: p prime with p % 3 == 1 (pseudo-Mersenne-style search p = 2^k - c), random b,
group order N = 1 + sum_x (1 + legendre(x^3+b, p)) counted exactly (feasible for small p);
r = largest prime factor of N used as subgroup order. Seed fixed -> deterministic."""
import json, math, random, sys

def isprime(n):
    if n < 2: return False
    for sp in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % sp == 0: return n == sp
    d = n-1; s=0
    while d % 2 == 0: d//=2; s+=1
    rnd = random.Random(n ^ 0xC0FFEE)
    for _ in range(24):
        a = rnd.randrange(2, n-1)
        x = pow(a,d,n)
        if x in (1, n-1): continue
        ok=False
        for _ in range(s-1):
            x = x*x % n
            if x == n-1: ok=True; break
        if not ok: return False
    return True

def factorize(n):
    fs={}
    d=2
    while d*d <= n and d < 10**6:
        while n%d==0: fs[d]=fs.get(d,0)+1; n//=d
        d+=1
    if n>1: fs[n]=fs.get(n,0)+1
    return fs

def find_instance(pbits, seed):
    rng = random.Random(seed)
    # pseudo-Mersenne style p = 2^pbits - c, prime, p % 3 == 1
    p=None
    for c in range(1, 5000):
        cand = (1<<pbits) - c
        if cand % 3 == 1 and isprime(cand):
            p=cand; break
    if p is None: return None
    beta=1
    for g in range(2,100):
        cand=pow(g,(p-1)//3,p)
        if cand!=1:
            beta=cand; break
    assert (beta*beta*beta)%p==1 and beta!=1
    b=1
    while True:
        # count points: N = 1 + sum_x (1 + chi(x^3+b))
        N=1
        for x in range(p):
            v=(x*x*x+b)%p
            chi=pow(v,(p-1)//2,p)
            N += (1 if chi==0 else (1 if chi==1 else -1)) + 1
        assert 0 <= N <= p+1+2*math.isqrt(p)+2
        fs=factorize(N)
        r=max(fs)
        if r > 2000:  # need a decent-size prime subgroup
            break
        b+=1
        if b>50: return None
    def add(A,B):
        if A is None: return B
        if B is None: return A
        x1,y1=A; x2,y2=B
        if x1==x2 and (y1+y2)%p==0: return None
        if A==B: lam=(3*x1*x1)*pow(2*y1,p-2,p)%p
        else: lam=(y2-y1)*pow(x2-x1,p-2,p)%p
        x3=(lam*lam-x1-x2)%p; y3=(lam*(x1-x3)-y1)%p
        return (x3,y3)
    def scal(k,B):
        R=None; base=B
        while k:
            if k&1: R=add(R,base)
            base=add(base,base); k>>=1
        return R
    rng2=random.Random(seed*31+7)
    while True:
        x=rng2.randrange(p); y2v=(x*x*x+b)%p
        if pow(y2v,(p-1)//2,p) in (0,1):
            y=pow(y2v,(p+1)//4,p) if (p%4==3) else None
            if y is None:
                y=None; break
        # for p%4==1 use tonelli-shanks quick: try sqrt
        y=None
        for yy in range(0,1): pass
        break
    # find point of exact order r: take random curve points, multiply by cofactor
    P=None
    while True:
        x=rng2.randrange(p); rhs=(x*x*x+b)%p
        y=tonelli(rhs,p)
        if y is None: continue
        Rpt=(x,y)
        Rp=scal(N//r,Rpt)
        if Rp is not None and scal(r,Rp) is None:
            P=Rp; break
    n=rng.randrange(1,r)
    Q=scal(n,P)
    assert scal(n,P)==Q
    return dict(p=p,b=b,r=r,N=N,Nfact={str(k):v for k,v in fs.items()},P=list(P),Q=list(Q),n=n,beta=beta)

def tonelli(a,p):
    if a==0: return 0
    if pow(a,(p-1)//2,p)!=1: return None
    if p%4==3: return pow(a,(p+1)//4,p)
    # tonelli-shanks
    q=p-1; s=0
    while q%2==0: q//=2; s+=1
    z=2
    while pow(z,(p-1)//2,p)!=p-1: z+=1
    m=s; c=pow(z,q,p); t=pow(a,q,p); r=pow(a,(q+1)//2,p)
    while t!=1:
        i=0; t2=t
        while t2!=1: t2=t2*t2%p; i+=1
        b=pow(c,1<<(m-i-1),p)
        m=i; c=b*b%p; t=t*c%p; r=r*b%p
    return r

def make_rho(p,r,P,Q,beta,use_auto,jumps=16,seed=99):
    rng=random.Random(seed)
    def add(A,B):
        if A is None: return B
        if B is None: return A
        x1,y1=A; x2,y2=B
        if x1==x2 and (y1+y2)%p==0: return None
        if A==B: lam=(3*x1*x1)*pow(2*y1,p-2,p)%p
        else: lam=(y2-y1)*pow(x2-x1,p-2,p)%p
        x3=(lam*lam-x1-x2)%p; y3=(lam*(x1-x3)-y1)%p
        return (x3,y3)
    def mul(k,B):
        R=None; base=B
        while k:
            if k&1: R=add(R,base)
            base=add(base,base); k>>=1
        return R
    jt=[]
    for i in range(jumps):
        a=rng.randrange(1,r); bb=rng.randrange(1,r)
        jt.append((a,bb,add(mul(a,P),mul(bb,Q))))
    if use_auto:
        def canon(X):
            xs=(X[0],(beta*X[0])%p,(beta*beta*X[0])%p)
            bx=min(xs)
            return (bx, X[1] if X[1] < p-X[1] else p-X[1])
    else:
        def canon(X): return X
    def f(state):
        a,b,X=state
        if X is None:
            # walked into infinity: re-randomize scalars (rare; restart segment)
            a=rng.randrange(1,r); b=rng.randrange(1,r)
            X=add(mul(a,P),mul(b,Q))
            return (a,b,X)
        i=(hash(canon(X)))%jumps
        da,db,R=jt[i]
        return ((a+da)%r,(b+db)%r,add(X,R))
    a0=rng.randrange(1,r); b0=rng.randrange(1,r)
    X=add(mul(a0,P),mul(b0,Q))
    t=(a0,b0,X); h=(a0,b0,X)
    ops=0
    limit=int(6*math.isqrt(r))+200
    while True:
        t=f(t); h=f(f(h)); ops+=3
        if t[2] is not None and h[2] is not None and canon(t[2])==canon(h[2]): break
        if ops>limit: return None, ops
    a1,b1,_=t; a2,b2,_=h
    if use_auto:
        # collision may be up to a nontrivial automorphism psi acting as scalar mu on <P>:
        # psi(P) = [mu]P with mu in {1,-1,lam,-lam,lam^2,-lam^2}, lam = root of x^2+x+1 mod r.
        # Relation: mu*(a2 + b2*n) = a1 + b1*n (mod r) -> n = (mu*a2 - a1)/(b1 - mu*b2).
        # identify the exact automorphism psi with psi(X_h) == X_t:
        # psi = sign_s * phi^i acts as scalar mu = s * lam^i on <P>.
        x1,y1=t[2]; x2,y2=h[2]
        lam=None
        if r % 3 == 1:
            g=2
            while pow(g,(r-1)//3,r)==1:
                g+=1
            lam=pow(g,(r-1)//3,r)
            assert (lam*lam+lam+1)%r==0
            # phi(P) = [lam]P for ONE of the two roots; pick the matching one
            if mul(lam,P)!=(beta*P[0])%p and False:
                pass
            cand=lam
            phP=((beta*P[0])%p, P[1])
            if mul(cand,P)!=phP:
                cand=(r-1-lam)%r
                if (cand*cand+cand+1)%r!=0: cand=None
            if mul(cand,P)!=phP:
                # try lam^2 explicitly
                cand=(lam*lam)%r
                if mul(cand,P)!=phP:
                    cand=(r-lam)%r if mul((r-lam)%r,P)==phP else cand
            lam=cand
        found=False
        for i in range(3):
            bx=(pow(beta,i,p)*x2)%p
            if bx!=x1: continue
            for s in (1,-1):
                if (s*y2)%p!=y1: continue
                if lam is None and (i!=0 or s!=1): continue
                mu=(lam**i)%r if s==1 else (r-(lam**i)%r)%r
                den=(b1-mu*b2)%r
                if den==0: return None, ops
                n=(mu*a2-a1)*pow(den,-1,r)%r
                return n, ops
        return None, ops
    d=(b1-b2)%r; s=(a2-a1)%r
    g=math.gcd(d,r)
    if g>1: return None, ops
    n=(s*pow(d,-1,r))%r
    return n, ops

def main():
    sys.setrecursionlimit(10000)
    out=[]
    def scal_verify(k,B,P,p):
        # independent-ish check via distinct code path
        R=None
        def add(A,B):
            if A is None: return B
            if B is None: return A
            x1,y1=A; x2,y2=B
            if x1==x2 and (y1+y2)%p==0: return None
            if A==B: lam=(3*x1*x1)*pow(2*y1,p-2,p)%p
            else: lam=(y2-y1)*pow(x2-x1,p-2,p)%p
            x3=(lam*lam-x1-x2)%p; y3=(lam*(x1-x3)-y1)%p
            return (x3,y3)
        base=B
        while k:
            if k&1: R=add(R,base)
            base=add(base,base); k>>=1
        return R
    for pbits in (12,14,16):
        TRIALS=8
        inst=find_instance(pbits,seed=1000+pbits)
        if inst is None:
            print("ECDLP_PROGRESS:",json.dumps({"pbits":pbits,"skipped":True})); continue
        p=inst['p']; r=inst['r']; beta=inst['beta']
        P=tuple(inst['P']); Q=tuple(inst['Q']); n_true=inst['n']
        assert scal_verify(n_true,P,P,p)==Q, "verify [n]P=Q failed"
        gops=[]; aops=[]; okg=0; oka=0; foundg=0; founda=0
        for tr in range(TRIALS):
            ng,og=make_rho(p,r,P,Q,beta,False,seed=42+pbits*100+tr)
            if ng is not None:
                foundg+=1
                if scal_verify(ng,P,P,p)==Q and ng==n_true: okg+=1
                gops.append(og)
            na,oa=make_rho(p,r,P,Q,beta,True,seed=42+pbits*100+tr)
            if na is not None:
                founda+=1
                if scal_verify(na,P,P,p)==Q and na==n_true: oka+=1
                aops.append(oa)
        og=sum(gops)/len(gops) if gops else -1
        oa=sum(aops)/len(aops) if aops else -1
        rec=dict(pbits=pbits,p=str(p),r_bits=r.bit_length(),trials=TRIALS,
                 generic_ops=round(og,1),generic_success=foundg,generic_ok=okg,
                 auto_ops=round(oa,1),auto_success=founda,auto_ok=oka,
                 ratio=round(og/oa,2) if oa>0 else None,
                 sqrt_r=int(math.isqrt(r)))
        out.append(rec)
        print("ECDLP_PROGRESS:",json.dumps(rec))
    ratios=[x['ratio'] for x in out if x['ratio']]
    res={"instances":len(out),"all_verified":all(x['generic_ok']==x['generic_success'] and x['auto_ok']==x['auto_success'] for x in out) and out and all(x['generic_ok']>0 for x in out),
         "mean_speedup_ratio":round(sum(ratios)/len(ratios),3) if ratios else None,
         "sqrt6":round(math.sqrt(6),3)}
    print("ECDLP_RESULT_JSON:"+json.dumps(res))

if __name__=='__main__':
    main()
