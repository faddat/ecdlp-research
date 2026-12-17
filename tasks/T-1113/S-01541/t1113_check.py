#!/usr/bin/env python3
"""T-1113 partial verifier: exact exponent crossover table and toy genus-2 smoothness census.

Pure stdlib, <5 s.  Reads t1113_data.json from this directory.
"""
import json, math, itertools
from fractions import Fraction
from pathlib import Path

# ---- genus-2 toy helpers ----
def pmod(a,m,p):
    if len(m)==1: return [0]
    a=[x%p for x in a]
    while len(a)>=len(m):
        c=a[-1]*pow(m[-1],-1,p)%p
        sh=len(a)-len(m)
        for i,mm in enumerate(m): a[i+sh]=(a[i+sh]-c*mm)%p
        while len(a)>1 and a[-1]==0: a.pop()
    return a
def pmul(a,b,p):
    r=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b): r[i+j]=(r[i+j]+x*y)%p
    return r
def pgcd(a,b,p):
    while any(b): a,b=b,pmod(a,b,p)
    c=pow(a[-1],-1,p)%p
    return [x*c%p for x in a]
def sqfree(f,p):
    df=[(i*f[i])%p for i in range(1,len(f))]
    return len(pgcd(f,df,p))==1
def divisor_count(p,f):
    total=1; divs=[]   # + identity O = (u=1,v=0); smooth counts below exclude it
    for dc in (1,2):
        for low in itertools.product(range(p),repeat=dc):
            u=list(low)+[1]
            for vv in itertools.product(range(p),repeat=dc):
                v=list(vv); v2=pmul(v,v,p)
                d=pmod([(v2[i] if i<len(v2) else 0)-(f[i] if i<len(f) else 0)
                        for i in range(max(len(v2),len(f)))],u,p)
                if any(d): continue
                total+=1; divs.append((u,v))
    return total,divs
def is_smooth(u,v,B,f,p):
    return sum(1 for a in range(B) if sum(c*pow(a,i,p) for i,c in enumerate(u))%p==0)==len(u)-1
def frob_count(p,f):
    def leg(a): return 1 if a%p and pow(a%p,(p-1)//2,p)==1 else (0 if a%p==0 else -1)
    N1=p+1+sum(leg(sum(c*pow(x,i,p) for i,c in enumerate(f))%p) for x in range(p))
    ns=next(a for a in range(2,p) if leg(a)==-1)
    def mul(x,y): return ((x[0]*y[0]+ns*x[1]*y[1])%p,(x[0]*y[1]+x[1]*y[0])%p)
    sq={mul((a,b),(a,b)) for a in range(p) for b in range(p)}
    N2=0
    for a in range(p):
        for b in range(p):
            val=(0,0); pw=(1,0)
            for c in f: val=((val[0]+c*pw[0])%p,(val[1]+c*pw[1])%p); pw=mul(pw,(a,b))
            if val==(0,0): N2+=1
            elif val in sq: N2+=2
    N2 += 1  # point at infinity
    s1=p+1-N1; s2=(N2-p*p-1+s1*s1)//2
    J=1-s1+s2-p*s1+p*p
    return J,N1,N2

def main():
    here=Path(__file__).resolve().parent
    D=json.loads((here/'t1113_data.json').read_text())
    rows=D['crossover']['rows']; pred=D['crossover']['pred']
    # rederive all exponent rows and flags
    for row in rows:
        n=row['n']; g=row['g']
        ep=Fraction(2*g,(g+1)*n); ed=Fraction(2*(g-1),g*n)
        assert str(ep)==row['e_plain'] and str(ed)==row['e_dlp']
        assert row['plain_sub_rho']==(ep<Fraction(1,2))
        assert row['dlp_sub_rho']==(ed<Fraction(1,2))
    # boundary checks: n=1 and n=2 never strictly beat; first crossing n=3
    for row in rows:
        if row['n'] in (1,2): assert not row['plain_sub_rho'] and not row['dlp_sub_rho']
    assert [ (r['n'],r['g']) for r in rows if r['n']==3 and r['plain_sub_rho']]==[(3,2)]
    assert [ (r['n'],r['g']) for r in rows if r['n']==3 and r['dlp_sub_rho']]==[(3,2),(3,3)]
    assert all(r['plain_sub_rho'] and r['dlp_sub_rho'] for r in rows if r['n']==4)
    # rederive k predictions
    for x in pred:
        r=2**x['k']; n=x['n']; g=x['g']
        ep=Fraction(2*g,(g+1)*n); ed=Fraction(2*(g-1),g*n)
        assert abs(x['plain_ratio']-round(r**(float(ep)-.5)/math.sqrt(math.pi/2),6))<1e-9
        assert abs(x['dlp_ratio']-round(r**(float(ed)-.5)/math.sqrt(math.pi/2),6))<1e-9
    # toy census from scratch
    toy=D['toy']; checks=[]
    for rec in toy:
        p=rec['p']; f=rec['f']
        assert len(f)==6 and f[-1]==1 and sqfree(f,p)
        J,divs=divisor_count(p,f)
        assert J==rec['J']
        Jf,N1,N2=frob_count(p,f)
        assert Jf==J, (p,J,Jf,N1,N2)
        for Bs,cnt in rec['smooth_by_B'].items():
            B=int(Bs)
            got=sum(1 for u,v in divs if is_smooth(u,v,B,f,p))
            assert got==cnt, (p,B,got,cnt)
        checks.append((p,J,N1,N2))
    out={"ok":True,"exponent_rows":len(rows),"predicted_rows":len(pred),
         "plain_sub_rho_rows":sum(r['plain_sub_rho'] for r in rows),
         "dlp_sub_rho_rows":sum(r['dlp_sub_rho'] for r in rows),
         "first_strict_dlp_crossover":"n=3,g=2,3",
         "first_strict_plain_crossover":"n=3,g=2",
         "toy_Jacobians_verified":checks}
    print("ECDLP_RESULT_JSON: "+json.dumps(out))
if __name__=='__main__': main()
