#!/usr/bin/env python3
"""T-1208 (R17.2): C_2 : y^2 = x^6 + b, degree-6 balanced Mumford census.

Builds on the prior T-1208 part-1 census (census1.json: Tate Weil-zeta checks
on small primes and Cornacchia traces on 18 pseudo-Mersenne j=0 curves),
then implements the missing parts: exact degree-6 balanced Mumford arithmetic
on C_2, pullback homomorphism checks, [r]D_P = id, deck-involution invariance,
and smoothness yields (plain small-x and G6-orbit-closed) on <D_P> and on a
random-walk sample of the full Jacobian.
"""
import json, math, random, statistics as st, time
from t1208_mumford import (RealGenus2Jac, p_mod, p_sub, p_mul, p_strip,
                           p_divmod, p_neg, p_monic)

# ---------------------------------------------------------------- arithmetic
def is_prime(n):
    if n < 2: return False
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % q == 0: return n == q
    d = n-1; s = 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2,325,9375,28178,450775,9780504,1795265022):
        if a % n == 0: continue
        x = pow(a,d,n)
        if x in (1,n-1): continue
        for _ in range(s-1):
            x = x*x % n
            if x == n-1: break
        else: return False
    return True

def legendre(a,p):
    a %= p
    if a == 0: return 0
    return 1 if pow(a,(p-1)//2,p) == 1 else -1

def sqrt_mod(a,p):
    a %= p
    if a == 0: return 0
    if legendre(a,p) != 1: return None
    if p % 4 == 3: return pow(a,(p+1)//4,p)
    q=p-1; s=0
    while q % 2 == 0: q//=2; s+=1
    z=2
    while legendre(z,p) != -1: z+=1
    m=s; c=pow(z,q,p); t=pow(a,q,p); r=pow(a,(q+1)//2,p)
    while t != 1:
        i=1; tt=t*t%p
        while tt != 1: tt=tt*tt%p; i+=1
        b=pow(c,1<<(m-i-1),p)
        r=r*b%p; t=t*b*b%p; c=b*b%p; m=i
    return r

def ec_add(P,Q,p):
    if P is None: return Q
    if Q is None: return P
    x1,y1=P; x2,y2=Q
    if x1 == x2:
        if (y1+y2) % p == 0: return None
        lam=(3*x1*x1)*pow((2*y1)%p,-1,p)%p
    else:
        lam=(y2-y1)*pow((x2-x1)%p,-1,p)%p
    x3=(lam*lam-x1-x2)%p
    y3=(lam*(x1-x3)-y1)%p
    return (x3,y3)

def ec_mul(k,P,p):
    R=None
    while k:
        if k & 1: R=ec_add(R,P,p)
        P=ec_add(P,P,p); k>>=1
    return R

def find_point(p,b):
    for x in range(1,p):
        v=(x*x%p*x+b)%p
        if legendre(v,p)==1:
            return (x,sqrt_mod(v,p))
    raise RuntimeError("no point")

def D_from_E_point(Q,p):
    """Pullback Mumford divisor D_Q = (x^2 - u_Q, y_Q) of Q=(u_Q,y_Q) on E_b."""
    u,y=Q
    return (((-u)%p,0,1),(y,),0)

def iroot(n,k):
    lo,hi=0,1
    while hi**k<=n: hi*=2
    while lo+1<hi:
        m=(lo+hi)//2
        if m**k<=n: lo=m
        else: hi=m
    return lo

def lpf(n):
    best=1; d=2
    while d*d<=n:
        while n%d==0: best=d; n//=d
        d+=1
    return max(best,n) if n>1 else best

# ------------------------------------------------------- Tate part 1 checks
def count_C2_fp_fp2(p,b):
    """Exact #C_2(F_p), #C_2(F_{p^2}) for y^2=x^6+b (two infinity points)."""
    sq=[0]*p
    for y in range(1,p): sq[y*y%p]=1
    N1=2
    for x in range(p):
        v=(pow(x,6,p)+b)%p
        N1 += 1 if v==0 else (2 if sq[v] else 0)
    s=next(a for a in range(2,p) if pow(a,(p-1)//2,p)==p-1)
    squares=set()
    for u0 in range(p):
        for u1 in range(p):
            squares.add(((u0*u0+s*u1*u1)%p,(2*u0*u1)%p))
    squares.discard((0,0))
    N2=2
    for x0 in range(p):
        for x1 in range(p):
            # x=(x0 + x1 t), t^2=s. x2 then x6=x2^3
            a=(x0*x0+s*x1*x1)%p; bb=(2*x0*x1)%p
            # cube of (a,b)
            a2=(a*a+s*bb*bb)%p; b2=(2*a*bb)%p
            a3=(a2*a+s*b2*bb)%p; b3=(a2*bb+b2*a)%p
            v=((a3+b)%p,b3)
            if v==(0,0): N2+=1
            elif v in squares: N2+=2
    return N1,N2

def six_traces(p):
    """Return (t0,v0) with 4p=t0^2+3v0^2 and the six twist traces."""
    for v in range(0,isqrt(4*p//3)+2):
        t2=4*p-3*v*v
        t=math.isqrt(t2)
        if t*t==t2 and (t-v)%2==0:
            st={t,-t,(t+3*v)//2,-(t+3*v)//2,(t-3*v)//2,-(t-3*v)//2}
            return (t,v),st
    raise RuntimeError("cornacchia failed")

def isqrt(n): return math.isqrt(n)

# ------------------------------------------------------------ smoothness
def check_deg2_smooth_roots(u0,u1,p,inv2,sqmap):
    """If x^2+u1*x+u0 splits, return (root1,root2) else None."""
    disc=(u1*u1-4*u0)%p
    sd=sqmap[disc]
    if sd<0: return None
    r1=((-u1+sd)*inv2)%p
    r2=((-u1-sd)*inv2)%p
    return (r1,r2)

def zeta6(p):
    for a in range(2,p):
        z=pow(a,(p-1)//6,p)
        if pow(z,3,p)==p-1: return z
    raise RuntimeError("no zeta6")

def run():
    C=json.load(open('t1208_census.json'))
    small=C['small']; curves=C['curves']
    out={'ok':True,'small_tate':[], 'curves':[], 'summary':{}}
    # --- (1) recheck the seven small-prime Tate counts from scratch ---
    for row in small:
        p,b=row['p'],row['b']
        N1,N2=count_C2_fp_fp2(p,b)
        a1=p+1-N1
        a2=(a1*a1+N2-(p*p+1))//2
        L1=1-a1+a2-p*a1+p*p
        te, sixset=six_traces(p)
        tb=p+1-row['Eb']; tb2=p+1-row['Eb2']
        ok=(N1==row['N1'] and N2==row['N2'] and L1==row['L1']==row['Eb']*row['Eb2']
            and a1==tb+tb2 and tb in sixset and tb2 in sixset)
        out['small_tate'].append({'p':p,'b':b,'N1':N1,'N2':N2,'Eb':row['Eb'],'Eb2':row['Eb2'],
                                   'L1':L1,'ok':ok,'a1_is_tb_plus_tb2':a1==tb+tb2,
                                   'traces_in_six':tb in sixset and tb2 in sixset})
    assert len(out['small_tate'])>=6 and all(x['ok'] for x in out['small_tate'])

    # --- (1b) cornacchia trace certificates on all 18 curves ---
    for c in curves:
        p,b,r,Eb2=c['p'],c['b'],c['r'],c['Eb2']
        (t0,v0),sixset=six_traces(p)
        tb=p+1-r; tb2=p+1-Eb2
        c['cornacchia_ok']=(t0*t0+3*v0*v0==4*p and t0==c['t0'] and v0==c['v0']
                            and tb in sixset and tb2 in sixset and c['t_b']==tb and c['t_b2']==tb2)
        assert c['cornacchia_ok']
        # companion twist factor: all divisible by 3; classify small vs large
        c['companion_lpf']=lpf(Eb2)
        c['companion_class']='small' if c['companion_lpf']<=100 else 'large'

    # --- (2)+(3) balanced Mumford arithmetic, pullbacks, smoothness ---
    for ci,c in enumerate(curves):
        p,b,r=c['p'],c['b'],c['r']
        assert is_prime(p) and is_prime(r)
        P=find_point(p,b)
        c['P']=list(P)
        J=RealGenus2Jac([b,0,0,0,0,0,1],p)
        DP=D_from_E_point(P,p)
        # pullback divisibility
        F=[b,0,0,0,0,0,1]
        rem=p_mod(p_sub(F,p_mul(list(DP[1]),list(DP[1]),p),p),list(DP[0]),p)
        c['pullback_divisible']=(rem==[])
        c['pullback_u_even']=(len(DP[0])==3 and DP[0][1]==0)
        c['deck_involution_fixes_DP']=c['pullback_u_even']
        # scalar homomorphism checks
        rng=random.Random(120800+ci)
        ns=[1,2,3,5,7,11,r-1]+[rng.randrange(2,r) for _ in range(20)]
        good=0
        for n in ns:
            Q=ec_mul(n,P,p)
            DQ=D_from_E_point(Q,p)
            if J.mul(n,DP)==DQ: good+=1
        c['homomorphism_tests']=len(ns); c['homomorphism_pass']=good
        c['rDP_is_id']=(J.mul(r,DP)==J.id)
        c['DP_not_id']=(DP!=J.id)

        # sqrt lookup for C2 coordinate checks
        sqmap=[-1]*p
        for y in range(p):
            v=y*y%p
            if sqmap[v]<0: sqmap[v]=y
        inv2=(p+1)//2
        Bs=[isqrt(p),iroot(p*p,3),iroot(p**3,4)]
        c['B']=Bs
        z=zeta6(p); zetas=[1,z]
        for _ in range(4): zetas.append(zetas[-1]*z%p)
        allowed=[]; allowed_counts=[]
        for B in Bs:
            al=[False]*p
            for x in range(B):
                for zk in zetas: al[x*zk%p]=True
            allowed.append(al); allowed_counts.append(sum(al))
        c['g6_allowed_counts']=allowed_counts

        # exact census over <D_P>: loop over all points Q in E_b (two y signs per x)
        split=0; dp_plain=[0,0,0]; dp_closed=[0,0,0]
        for x in range(p):
            v=(x*x%p*x+b)%p
            if v==0: continue
            if legendre(v,p)!=1: continue
            # two Q with this x
            rt=sqmap[x] if x else 0
            if rt<0 and x!=0: continue   # x is not a square: u=x, x^2-u not split
            # for x=0, sqmap[0]=0
            split+=2
            roots=(rt, (p-rt)%p)
            mx=max(roots)
            for j,B in enumerate(Bs):
                if mx<B: dp_plain[j]+=2
                if allowed[j][roots[0]] and allowed[j][roots[1]]: dp_closed[j]+=2
        c['dp_split_count']=split
        c['dp_split_rate']=split/r
        c['dp_plain_counts']=dp_plain; c['dp_plain_yields']=[x/r for x in dp_plain]
        c['dp_closed_counts']=dp_closed; c['dp_closed_yields']=[x/r for x in dp_closed]
        c['theory_density']=[B*B/(2.0*p*p) for B in Bs]
        c['dp_plain_ratio']=[c['dp_plain_yields'][j]/c['theory_density'][j] for j in range(3)]
        c['dp_closed_vs_theory']=[c['dp_closed_yields'][j]/c['theory_density'][j] for j in range(3)]
        c['dp_closed_ratio_vs_B_theory']=c['dp_closed_vs_theory']
        c['dp_closed_linked_ratio']=[c['dp_closed_yields'][j]/
                                      (allowed_counts[j]/(2.0*p)) for j in range(3)]
        # exact number of degree-1 factor-base points for plain and G6-closed bases
        fbp=[]; fbc=[]
        for j,B in enumerate(Bs):
            cp=0
            for x in range(B):
                v=(pow(x,6,p)+b)%p
                cp += 1 if v==0 else (2 if legendre(v,p)==1 else 0)
            cc=0
            for x in range(p):
                if allowed[j][x]:
                    v=(pow(x,6,p)+b)%p
                    cc += 1 if v==0 else (2 if legendre(v,p)==1 else 0)
            fbp.append(cp); fbc.append(cc)
        c['c2_fb_points']=fbp; c['c2_g6_closed_fb_points']=fbc


        # --- full Jacobian random-walk samples ---
        xs_sq=[x for x in range(p) if sqmap[(pow(x,6,p)+b)%p]>=0]
        def randD():
            # sum of two random degree-1 C2 points -> generic degree-2 divisor n=0
            while True:
                i=rng.randrange(len(xs_sq)); j=rng.randrange(len(xs_sq))
                if i==j: continue
                x1=xs_sq[i]; x2=xs_sq[j]
                if x1==x2: continue
                v1=(pow(x1,6,p)+b)%p; v2=(pow(x2,6,p)+b)%p
                y1=sqmap[v1] if rng.getrandbits(1) else (p-sqmap[v1])%p
                y2=sqmap[v2] if rng.getrandbits(1) else (p-sqmap[v2])%p
                u1=(-x1-x2)%p; u0=x1*x2%p
                vv1=(y1-y2)*pow((x1-x2)%p,-1,p)%p
                vv0=(y1-vv1*x1)%p
                v=((vv0,vv1) if vv1 else ((vv0,) if vv0 else ()))
                return ((u0,u1,1),v,0)
        steps=[randD() for _ in range(16)]
        Dcur=randD()
        N_full=60000
        full_deg2=0; full_split=0; full_plain=[0,0,0]; full_closed=[0,0,0]
        stlcg=rng.randrange(1,1<<31)
        for _ in range(N_full):
            stlcg=(stlcg*1103515245+12345)&0x7fffffff
            Dcur=J.add(Dcur,steps[(stlcg>>16)&15])
            u=Dcur[0]
            if len(u)==3:
                full_deg2+=1
                rt=check_deg2_smooth_roots(u[0],u[1],p,inv2,sqmap)
                if rt is not None:
                    full_split+=1
                    mx=max(rt)
                    for j,B in enumerate(Bs):
                        if mx<B: full_plain[j]+=1
                        if allowed[j][rt[0]] and allowed[j][rt[1]]: full_closed[j]+=1
        c['full_sample_N']=N_full; c['full_deg2_count']=full_deg2; c['full_split_count']=full_split
        c['full_plain_counts']=full_plain; c['full_plain_yields']=[x/N_full for x in full_plain]
        c['full_closed_counts']=full_closed; c['full_closed_yields']=[x/N_full for x in full_closed]
        c['full_plain_ratio']=[c['full_plain_yields'][j]/c['theory_density'][j] for j in range(3)]
        c['full_closed_vs_theory']=[c['full_closed_yields'][j]/c['theory_density'][j] for j in range(3)]
        c['full_closed_ratio_adjusted']=[c['full_closed_yields'][j]/
                                        (c['theory_density'][j]*(allowed_counts[j]/Bs[j])**2) for j in range(3)]
        c['full_plain_counts']=full_plain
        c['full_plain_ratio_fb']=[c['full_plain_yields'][j]/(fbp[j]*fbp[j]/(2.0*r*c['Eb2'])) for j in range(3)]
        c['full_closed_ratio_fb']=[c['full_closed_yields'][j]/(fbc[j]*fbc[j]/(2.0*r*c['Eb2'])) for j in range(3)]
        c['dp_closed_linked_ratio_fb']=[c['dp_closed_yields'][j]/(fbc[j]/(2.0*p)) for j in range(3)]
        out['curves'].append(c)

    # --- aggregates ---
    cs=out['curves']
    ok_checks=all(c['cornacchia_ok'] and c['pullback_divisible'] and c['pullback_u_even']
                  and c['homomorphism_pass']==c['homomorphism_tests'] and c['rDP_is_id']
                  and c['DP_not_id'] and is_prime(c['p']) and is_prime(c['r']) for c in cs)
    S={
        'n_small_tate':len(out['small_tate']),
        'n_curves':len(cs),
        'all_part1_and_part2_checks_pass':ok_checks,
        'all_small_tate_ok':all(x['ok'] for x in out['small_tate']),
        'bits':sorted(set(c['k'] for c in cs)),
        'companion_small_count':sum(1 for c in cs if c['companion_class']=='small'),
        'companion_large_count':sum(1 for c in cs if c['companion_class']=='large'),
        'total_homomorphism_tests':sum(c['homomorphism_tests'] for c in cs),
        'total_homomorphism_pass':sum(c['homomorphism_pass'] for c in cs),
        'split_total':sum(c['dp_split_count'] for c in cs),
        'r_total':sum(c['r'] for c in cs),
        'split_rate_pooled':sum(c['dp_split_count'] for c in cs)/sum(c['r'] for c in cs),
        'split_rate_min':min(c['dp_split_rate'] for c in cs),
        'split_rate_max':max(c['dp_split_rate'] for c in cs),
        'total_full_samples':sum(c['full_sample_N'] for c in cs),
    }
    for j in range(3):
        S['full_plain_Btheory_ratio_B%d'%j]=sum(c['full_plain_counts'][j] for c in cs)/sum(c['theory_density'][j]*c['full_sample_N'] for c in cs)
        S['full_plain_FBtheory_ratio_B%d'%j]=sum(c['full_plain_counts'][j] for c in cs)/sum(c['c2_fb_points'][j]**2/(2*c['r']*c['Eb2'])*c['full_sample_N'] for c in cs)
        S['full_closed_Btheory_ratio_B%d'%j]=sum(c['full_closed_counts'][j] for c in cs)/sum(c['theory_density'][j]*c['full_sample_N'] for c in cs)
        S['full_closed_FBtheory_ratio_B%d'%j]=sum(c['full_closed_counts'][j] for c in cs)/sum(c['c2_g6_closed_fb_points'][j]**2/(2*c['r']*c['Eb2'])*c['full_sample_N'] for c in cs)
        S['dp_closed_linked_ratio_B%d'%j]=sum(c['dp_closed_counts'][j] for c in cs)/sum(c['r']*c['g6_allowed_counts'][j]/(2*c['p']) for c in cs)
    for cls in ('small','large'):
        gcs=[c for c in cs if c['companion_class']==cls]
        for j in range(3):
            S['group_%s_plainFB_B%d'%(cls,j)]=sum(c['full_plain_counts'][j] for c in gcs)/sum(c['c2_fb_points'][j]**2/(2*c['r']*c['Eb2'])*c['full_sample_N'] for c in gcs)
            S['group_%s_closedFB_B%d'%(cls,j)]=sum(c['full_closed_counts'][j] for c in gcs)/sum(c['c2_g6_closed_fb_points'][j]**2/(2*c['r']*c['Eb2'])*c['full_sample_N'] for c in gcs)
            S['group_%s_dpclosed_B%d'%(cls,j)]=sum(c['dp_closed_counts'][j] for c in gcs)/sum(c['r']*c['g6_allowed_counts'][j]/(2*c['p']) for c in gcs)
    S['all_checks']=bool(ok_checks and S['all_small_tate_ok'])
    out['summary']=S
    return out

if __name__=='__main__':
    t0=time.time(); R=run()
    json.dump(R,open('t1208_results.json','w'))
    print('wrote t1208_results.json %.1fs'%(time.time()-t0))
    print(json.dumps(R['summary'],indent=1)[:2000])
