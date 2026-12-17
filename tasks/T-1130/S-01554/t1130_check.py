#!/usr/bin/env python3
"""Recompute the G6-invariant S_3^(6)(u1,u2,uR,b) polynomial and compare sparse-modulus vs control reductions."""
from fractions import Fraction

# polynomials in (b,u1,u2,u3) with coefficients pairs (A,B) for A+B*beta, beta^2=-beta-1
def padd(P,Q):
    R=dict(P)
    for k,(a,b) in Q.items():
        A,B=R.get(k,(0,0)); R[k]=(A+a,B+b)
        if R[k]==(0,0): del R[k]
    return R
def beta_pow(e):
    e%=3
    if e==0: return (1,0)
    if e==1: return (0,1)
    return (-1,-1)
def bmul(c,d):
    a,b=c; e,f=d
    return (a*e-b*f, a*f+b*e-b*f)
def pmul(P,Q):
    R={}
    for k,c in P.items():
        for l,d in Q.items():
            kk=tuple(k[i]+l[i] for i in range(4))
            z=bmul(c,d)
            if z==(0,0): continue
            A,B=R.get(kk,(0,0)); z=(A+z[0],B+z[1])
            if z==(0,0): R.pop(kk,None)
            else: R[kk]=z
    return R
def pscale(P,c):
    return {k:bmul(v,c) for k,v in P.items() if v}

# variables: index 0=b,1=x1,2=x2,3=x3
# build S3 = 4(x1+x2+x3)(x1x2x3+b) - (x1x2+x1x3+x2x3)^2
one={ (0,0,0,0):(1,0) }
def x(i):
    k=[0,0,0,0]; k[i]=1; return {tuple(k):(1,0)}
S={}
S=padd(S, pscale(pmul(x(1), x(2)),(4,0)))  # placeholder etc
# compute (x1+x2+x3)*(x1x2x3+b)
e1=padd(padd(x(1),x(2)),x(3))
e3b=padd({(0,1,1,1):(1,0),(1,0,0,0):(1,0)}, {})  # x1x2x3 + b
p1=pmul(e1,e3b)
S=pscale(p1,(4,0))
e2=padd(padd(pmul(x(1),x(2)),pmul(x(1),x(3))),pmul(x(2),x(3)))
S=padd(S, pscale(pmul(e2,e2),(-1,0)))
# check degree
print('S3 terms',len(S),'maxdeg',max(sum(k[:3]) for k in S))

# substitute x1 -> beta^j x1, x2 -> beta^k x2 for each j,k and multiply all 9
def subst_factor(S,j,k):
    R={}
    for key,c in S.items():
        eb,e1,e2,e3=key
        z=bmul(c,beta_pow(j*(e1)+k*(e2)))
        rk=(eb, e1, e2, e3)
        R[rk]=z
    return R

def reduce_x(P):
    # x_i^3 -> u_i: keys become (b,u1,u2,u3)
    R={}
    for (eb,a,b,c),z in P.items():
        key=(eb,a//3,b//3,c//3)
        A,B=R.get(key,(0,0)); R[key]=(A+z[0],B+z[1])
    return {k:v for k,v in R.items() if v!=(0,0)}

F=one
for j in range(3):
    for k in range(3):
        F=pmul(F,subst_factor(S,j,k))
G=reduce_x(F)
print('S3^6 terms',len(G),'maxdeg_u',max(sum(k[1:]) for k in G),'maxdeg_b',max(k[0] for k in G))
# coefficients max abs
mx=max(max(abs(a),abs(b)) for a,b in G.values()); print('maxcoef',mx)



import json, math
from pathlib import Path

def is_prime(n):
    if n<2: return False
    if n%2==0: return n==2
    d=3
    while d*d<=n:
        if n%d==0: return False
        d+=2
    return True

def curve_order(p,b):
    cnt=1
    for x in range(p):
        v=(x*x%p*x+b)%p
        cnt += 1 if v==0 else (2 if pow(v,(p-1)//2,p)==1 else 0)
    return cnt

def main():
    here=Path(__file__).resolve().parent
    D=json.loads((here/'t1130_data.json').read_text())
    assert len(G)==175
    assert max(sum(k[1:]) for k in G)==12
    assert max(k[0] for k in G)==9
    assert D['polynomial']['terms']==175 and D['polynomial']['deg_b']==9 and D['polynomial']['total_deg_u']==12
    seen=set(); cnt12=0
    sparse={(r['p'],r['b']) for r in D['curves'] if r['sparse']}
    control={(r['p'],r['b']) for r in D['curves'] if not r['sparse']}
    for rec in D['curves']:
        p,b,r=rec['p'],rec['b'],rec['r']; assert is_prime(p) and is_prime(r) and p%3==1 and p>3
        assert b%p and (4*0+27*b*b)%p!=0
        assert curve_order(p,b)==r, (p,b,r,curve_order(p,b))
        # beta: a cube root of unity
        bt=None
        for g in range(2,p):
            x=pow(g,(p-1)//3,p)
            if x!=1: bt=x; break
        assert bt is not None and pow(bt,3,p)==1 and bt!=1
        nz=sum(1 for c in G.values() if (c[0]+c[1]*bt)%p!=0)
        assert nz==rec['terms']==175, (p,nz)
        assert rec['bits']==p.bit_length() and rec['c']==2**p.bit_length()-p
        seen.add((p,b)); cnt12+=1
    assert seen==sparse|control and len(seen)==12
    assert len(sparse)==6 and len(control)==6
    for bits in (9,10):
        sp={(r['p'],r['b']) for r in D['curves'] if r['bits']==bits and r['sparse']}
        co={(r['p'],r['b']) for r in D['curves'] if r['bits']==bits and not r['sparse']}
        assert len(sp)==3 and len(co)==3, (bits,len(sp),len(co))
    print("ECDLP_RESULT_JSON: "+json.dumps({"ok":True,"curves":12,"sparse":len(sparse),"control":len(control),
        "s3_6_terms":175,"total_deg_u":12,"deg_b":9,"surviving_terms_all":175,
        "degree_drop_found":False,"bits":["9","10"]}))
if __name__=='__main__': main()
