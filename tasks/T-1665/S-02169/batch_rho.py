#!/usr/bin/env python3
"""T-1665: parallel DP-rho with a single persistent DP table shared across targets.
Each DP entry stores (x, target j, a, b) meaning x is the x-coordinate of
X = [a]P + [b]Q_j. Same-target collisions solve that target directly;
cross-target collisions yield linear relations a_i + b_i*n_i = s*(a + b*n_j)
(sign s resolved by trying +1 and -1 and verifying any derived k).
Relations between unsolved targets are stored and propagated transitively.
Every recovered k_j is certified by [k_j]P == Q_j. Stdlib only, deterministic."""
import json, random, sys

def is_prime(n):
    if n < 2: return False
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % q == 0: return n == q
    d = n-1; s = 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x = pow(a,d,n)
        if x in (1,n-1): continue
        for _ in range(s-1):
            x = x*x % n
            if x == n-1: break
        else: return False
    return True

def add(A,B,p):
    if A is None: return B
    if B is None: return A
    x1,y1=A; x2,y2=B
    if x1==x2 and (y1+y2)%p==0: return None
    l=((3*x1*x1)*pow(2*y1,p-2,p) if A==B else (y2-y1)*pow(x2-x1,-1,p))%p
    x3=(l*l-x1-x2)%p
    return (x3,(l*(x1-x3)-y1)%p)

def mul(k,B,p):
    R=None; base=B
    while k:
        if k&1: R=add(R,base,p)
        base=add(base,base,p); k>>=1
    return R

def tonelli(a,p):
    if a==0: return 0
    if pow(a,(p-1)//2,p)!=1: return None
    if p%4==3: return pow(a,(p+1)//4,p)
    q=p-1; s=0
    while q%2==0: q//=2; s+=1
    z=2
    while pow(z,(p-1)//2,p)!=p-1: z+=1
    m=s; c=pow(z,q,p); t=pow(a,q,p); r=pow(a,(q+1)//2,p)
    while t!=1:
        i=0; t2=t
        while t2!=1: t2=t2*t2%p; i+=1
        b=pow(c,1<<(m-i-1),p); m=i; c=b*b%p; t=t*c%p; r=r*b%p
    return r

def gen_curve(bits, seed):
    rng=random.Random(seed)
    c=1
    while True:
        cand=(1<<bits)-c
        if cand%3==1 and is_prime(cand):
            p=cand; break
        c+=2
    g=2
    while True:
        beta=pow(g,(p-1)//3,p)
        if beta!=1: break
        g+=1
    # CM: 4p = t^2+3u^2 via Cornacchia with sqrt(-3)=(2*beta+1)
    r0=(2*beta+1)%p
    a,b=2*p,r0
    while b*b>p: a,b=b,a%b
    t=b
    u2=(4*p-t*t)
    assert u2%3==0
    u=math_isqrt(u2//3)
    assert t*t+3*u*u==4*p
    Ns=set()
    for tau in (t,-t,(t+3*u)//2 if (t+3*u)%2==0 else None, -(t+3*u)//2 if (t+3*u)%2==0 else None,
                (t-3*u)//2 if (t-3*u)%2==0 else None, -(t-3*u)//2 if (t-3*u)%2==0 else None):
        if tau is None: continue
        N=p+1-tau
        if N>0 and is_prime(N) and N%3==1: Ns.add(N)
    for r in sorted(Ns,reverse=True):
        for bb in range(1,50):
            for _ in range(8):
                xx=rng.randrange(p)
                rhs=(xx*xx*xx+bb)%p
                yy=tonelli(rhs,p)
                if yy is None: continue
                R=(xx,yy)
                if mul(r,R,p) is None:
                    return dict(p=p,b=bb,r=r,P=R)
    raise RuntimeError("no curve")

def math_isqrt(n):
    import math
    return math.isqrt(n)

def solve_pair(rels_by_pair, pair, targets, P, p, r):
    """Try to solve both endpoints of `pair` from two independent relations using
    the linear system (signs s1,s2 in {+1,-1} tried exhaustively, results verified)."""
    (i,j)=pair
    R1=[rl for rl in rels_by_pair.get(pair,[]) ]
    out=[]
    for a in range(len(R1)):
        for b in range(a+1,len(R1)):
            (i1,ai1,bi1,j1,a1,b1)=R1[a]
            (i2,ai2,bi2,j2,a2,b2)=R1[b]
            if not((i1,j1)==(i2,j2)==(i,j)): continue
            for s1 in (1,-1):
                for s2 in (1,-1):
                    # ai + bi*ni = s1*(a1 + b1*nj) ; a'i + b'i*ni = s2*(a2 + b2*nj)
                    # -> bi*ni - s1*b1*nj = s1*a1 - ai ; b'i*ni - s2*b2*nj = s2*a2 - a'i
                    M=[[bi1,(-s1*b1)%r],[bi2,(-s2*b2)%r]]
                    v=[(s1*a1-ai1)%r,(s2*a2-ai2)%r]
                    det=(M[0][0]*M[1][1]-M[0][1]*M[1][0])%r
                    if det==0 or (r%2==0): 
                        detinv=None
                    else:
                        detinv=pow(det,-1,r)
                    if detinv is None: continue
                    # Cramer
                    di=((v[0]*M[1][1]-M[0][1]*v[1])*detinv)%r
                    dj=((M[0][0]*v[1]-v[0]*M[1][0])*detinv)%r
                    oki=mul(di,P,p)==tuple(targets[i]['Q'])
                    okj=mul(dj,P,p)==tuple(targets[j]['Q'])
                    if oki and okj:
                        return {i:di,j:dj}
                    elif oki:
                        out.append({i:di})
                    elif okj:
                        out.append({j:dj})
        # also pair each relation with a SOLVED-free single-relation solve against another pair's relation? keep simple
    return out[0] if out else None

def main():
    BITS=int(__import__('os').environ.get('BATCH_BITS','24')); NT=int(__import__('os').environ.get('BATCH_NT','16')); seed=16650
    cv=gen_curve(BITS,seed)
    p,b,r,P=cv['p'],cv['b'],cv['r'],cv['P']
    rng=random.Random(seed*7+1)
    targets=[]
    for j in range(NT):
        n=rng.randrange(1,r)
        Q=mul(n,P,p)
        assert mul(n,P,p)==Q
        targets.append(dict(j=j,n=n,Q=list(Q)))
    # jump table
    JR=32
    jr=[(rng.randrange(1,r),rng.randrange(1,r)) for _ in range(JR)]
    jpts=[[add(mul(ja,P,p),mul(jb,tuple(t['Q']),p),p) for ja,jb in jr] for t in targets]
    DB=max(1,round(__import__('math').log2((r**0.5)/16)))
    dpmask=(1<<DB)-1
    dp={}   # x -> (j, a, b)
    rels=[] # (i, ai, bi, j, a, b)
    solved={}  # j -> k
    adds=0; direct=0; indirect=0; relcnt=0; esc=0; pair_solves=0
    WALKS=NT*int(__import__('os').environ.get('BATCH_WPT','1'))
    state=[]
    wsteps=[]
    for j in range(NT):
        for w in range(int(__import__('os').environ.get('BATCH_WPT','1'))):
            st=random.Random(seed*31+j*17+w)
            a=st.randrange(1,r); bb=st.randrange(1,r)
            X=add(mul(a,P,p),mul(bb,tuple(targets[j]['Q']),p),p)
            state.append([j,a,bb,X,st])
            wsteps.append(0)
    cap=int(400*(r**0.5))+4*10**6
    while len(solved)<NT and adds<cap:
        for si,rec in enumerate(state):
            if len(solved)==NT: break
            j,a,bb,X,st=rec[0],rec[1],rec[2],rec[3],rec[4]
            wc=wsteps[si]
            if X is None:
                a=st.randrange(1,r); bb=st.randrange(1,r)
                X=add(mul(a,P,p),mul(bb,tuple(targets[j]['Q']),p),p)
                rec[1],rec[2],rec[3]=a,bb,X
                esc+=1
                continue
            # jump
            x_prev=X[0]
            idx=(x_prev*2654435761)%JR
            ja,jb=jr[idx]
            a=(a+ja)%r; bb=(bb+jb)%r
            X=add(X,jpts[j][idx],p)
            adds+=1
            rec[1],rec[2],rec[3]=a,bb,X
            if X is None:
                a=st.randrange(1,r); bb=st.randrange(1,r)
                X=add(mul(a,P,p),mul(bb,tuple(targets[j]['Q']),p),p)
                rec[1],rec[2],rec[3]=a,bb,X
                esc+=1
                continue
            x=X[0]
            # cycle escape: current x among last 6 x values
            hist=rec[5:] if len(rec)>5 else []
            if x in hist:
                a=st.randrange(1,r); bb=st.randrange(1,r)
                X=add(mul(a,P,p),mul(bb,tuple(targets[j]['Q']),p),p)
                rec[1],rec[2],rec[3]=a,bb,X
                esc+=1
                del rec[5:]
                continue
            wc+=1
            wsteps[si]=wc
            rec.append(x)
            if len(rec)>11: del rec[5]
            if wc > 30*(2**DB):
                a=st.randrange(1,r); bb=st.randrange(1,r)
                X=add(mul(a,P,p),mul(bb,tuple(targets[j]['Q']),p),p)
                rec[1],rec[2],rec[3]=a,bb,X
                wsteps[si]=0
                esc+=1
                del rec[5:]
                continue
            if x & dpmask: continue
            ent=dp.get(x)
            if ent is None:
                dp[x]=(j,a,bb)
                continue
            i2,ai,bi=ent
            if i2==j:
                for s in (1,-1):
                    den=(bi-s*bb)%r
                    if den==0: continue
                    n=((s*a-ai)*pow(den,-1,r))%r
                    if mul(n,P,p)==tuple(targets[j]['Q']):
                        if j not in solved:
                            solved[j]=n; direct+=1
                        break
            else:
                rels.append((i2,ai,bi,j,a,bb)); relcnt+=1
        # try to solve pairs of unsolved targets by combining two relations
        bypair={}
        for rl in rels:
            bypair.setdefault((rl[0],rl[3]),[]).append(rl)
        for pair in list(bypair):
            if pair[0] in solved or pair[1] in solved: continue
            got=solve_pair(bypair,pair,targets,P,p,r)
            if got:
                for jj,kk in got.items():
                    if jj not in solved:
                        solved[jj]=kk
                        if (i_known:=False): pass
                        pair_solves+=1
        # propagate relations transitively
        changed=True
        while changed:
            changed=False
            for (i2,ai,bi,j,a2,b2) in rels:
                if i2 in solved and j not in solved:
                    ni=solved[i2]
                    for s in (1,-1):
                        rhs=(ai+bi*ni-s*a2)%r
                        if b2==0: continue
                        nj=(rhs*pow(b2,-1,r))%r
                        if mul(nj,P,p)==tuple(targets[j]['Q']):
                            solved[j]=nj; indirect+=1; changed=True; break
                elif j in solved and i2 not in solved:
                    nj=solved[j]
                    for s in (1,-1):
                        rhs=(s*a2+b2*nj-ai)%r
                        if bi==0: continue
                        ni=(rhs*pow(bi,-1,r))%r
                        if mul(ni,P,p)==tuple(targets[i2]['Q']):
                            solved[i2]=ni; indirect+=1; changed=True; break
    # final certification
    all_ok=True
    cert={}
    for t in targets:
        j=t['j']
        k=solved.get(j)
        ok = k is not None and mul(k,P,p)==tuple(t['Q']) and k==t['n']
        cert[j]=bool(ok)
        all_ok = all_ok and ok
    res=dict(bits=BITS,p=str(p),b=b,r=str(r),n_targets=NT,solved=len(solved),
             direct_solves=direct,indirect_solves=indirect,pair_solves=pair_solves,relations=relcnt,
             additions=adds,escapes=esc,all_certified=all_ok,cert=cert,
             dp_entries=len(dp),dp_density=2**DB,seed=seed)
    print("ECDLP_RESULT_JSON:"+json.dumps(res))
    # independent re-verification pass with fresh code path (doubling form)
    ok2=True
    for t in targets:
        k=solved.get(t['j'])
        R=None; base=P
        kk=k
        while kk:
            if kk&1:
                R=base if R is None else add(R,base,p)
            base=add(base,base,p); kk>>=1
        Q=tuple(t['Q'])
        if R!=Q: ok2=False
    res2=dict(independent_pass_ok=ok2)
    print("ECDLP_RESULT_JSON:"+json.dumps(res2))

if __name__=='__main__':
    import os
    main()
