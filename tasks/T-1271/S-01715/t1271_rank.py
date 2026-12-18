#!/usr/bin/env python3
"""T-1271: exact F_p Macaulay rank of fixed-x4 S4 systems.
Builds S4 with t1271_s4.py (exact integer polynomial), specializes at x4=c1,c2,
and compares a=0 (j=0) with a random nonzero a (generic) for p in {103,199,409,1009}.
"""
import random, time, json
from itertools import product
import t1271_s4 as S4m

def monos3(d):
    out=[]
    for i in range(d+1):
        for j in range(d+1-i):
            out.append((i,j,d-i-j))
    return out

def monos3_le(d):
    out=[]
    for i in range(d+1):
        for j in range(d+1-i):
            for k in range(d+1-i-j):
                out.append((i,j,k))
    return out

def spec(F,p,aval,bval,cval):
    """substitute a,b,x4=c -> dict exponent3 -> coeff mod p"""
    f={}
    for m,v in F.items():
        cc=v*pow(aval,m[4],p)*pow(bval,m[5],p)*pow(cval,m[3],p)%p
        k=m[:3]
        f[k]=(f.get(k,0)+cc)%p
    return {k:v for k,v in f.items() if v}

def rank_mod(rows,p):
    # sparse Gaussian elimination, dict pivot rows keyed by leading monomial
    piv={}; rk=0
    for r in rows:
        r=dict(r)
        while r:
            c=min(r)
            pr=piv.get(c)
            if pr is None:
                piv[c]=r; rk+=1; break
            f=r[c]*pow(pr[c],-1,p)%p
            for k,v in pr.items():
                nv=(r.get(k,0)-f*v)%p
                if nv: r[k]=nv
                elif k in r: del r[k]
    return rk

def mac_rows(fs,D,d,p):
    cols=monos3_le(d); idx={m:i for i,m in enumerate(cols)}
    rows=[]
    for f in fs:
        for sh in monos3_le(d-D):
            row={idx[(k[0]+sh[0],k[1]+sh[1],k[2]+sh[2])]:v for k,v in f.items()}
            rows.append(row)
    return rows,len(cols)

def run_p(p,b,a_gen,c1,c2,dlist=range(12,25)):
    F=S4m.S4(); F0={m:v for m,v in F.items() if m[4]==0}
    out={}
    for tag,H,aval in [('a0',F0,0),('gen',F,a_gen)]:
        fs=[spec(H,p,aval,b,c1),spec(H,p,aval,b,c2)]
        rec=[]
        for d in dlist:
            rows,nc=mac_rows(fs,12,d,p)
            rk=rank_mod(rows,p)
            rec.append({'d':d,'rows':len(rows),'cols':nc,'rank':rk,'rank_def':len(rows)-rk})
            print('p',p,tag,'d',d,'rows',len(rows),'cols',nc,'rank',rk,'def',len(rows)-rk,flush=True)
        out[tag]=rec
    return out

if __name__=='__main__':
    t=time.time(); o=run_p(103,11,7,2,3,[12,14,16,18,20]); print('sec',time.time()-t); print(json.dumps(o)[:500])
