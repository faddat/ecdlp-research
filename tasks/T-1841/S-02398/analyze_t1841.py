#!/usr/bin/env python3
"""T-1841 verifier: certifies the curves, checks every solve [k]P==Q, recomputes lag-2 canonical-return rates for canonical-rescaling vs unit-agnostic steps (A=2, A=6)."""
import os,zlib,base64,json,math,random
here=os.path.dirname(os.path.abspath(__file__))
txt=zlib.decompress(base64.b64decode(open(os.path.join(here,'data.b64')).read())).decode().split('\n')
def add(P,Q,p):
    if P is None: return Q
    if Q is None: return P
    if P[0]==Q[0]:
        if (P[1]+Q[1])%p==0: return None
        l=3*P[0]*P[0]*pow(2*P[1],-1,p)%p
    else: l=(Q[1]-P[1])*pow(Q[0]-P[0],-1,p)%p
    x=(l*l-P[0]-Q[0])%p; return (x,(l*(P[0]-x)-P[1])%p)
def mul(k,P,p):
    R=None
    while k:
        if k&1: R=add(R,P,p)
        P=add(P,P,p); k>>=1
    return R
def isprime(n):
    if n<2: return False
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n%q==0: return n==q
    d=n-1;s=0
    while d%2==0: d//=2;s+=1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x=pow(a,d,n)
        if x in (1,n-1): continue
        for _ in range(s-1):
            x=x*x%n
            if x==n-1: break
        else: return False
    return True
inst={};rows=[];sec=None
for ln in txt:
    if not ln: continue
    if ln[0]=='@': sec=ln[1:].split(); continue
    t=[int(x) for x in ln.split()]
    if sec[0]=='inst': inst[t[0]]=t
    else: rows.append((int(sec[1]),int(sec[2]),t))
cert={}
for idx,f in inst.items():
    _,p,b,r,px,py,qx,qy,beta,lam,seed=f
    if (p,b) not in cert:
        assert isprime(p) and p%12==7 and isprime(r) and abs(p+1-r)<=2*math.isqrt(p)+2
        assert (py*py-px**3-b)%p==0 and mul(r,(px,py),p) is None
        assert pow(beta,3,p)==1 and beta!=1 and pow(lam,3,r)==1 and lam!=1
        assert mul(lam,(px,py),p) in ((beta*px%p,py),(beta*beta%p*px%p,py))
        cert[(p,b)]=len(cert)
    assert (qy*qy-qx**3-b)%p==0
cell={};ver=0;unsolved=0
for var,u,f in rows:
    idx,_,J,esc,DB,r,adds,escs,rs,dps,badc,secs,found=f[:13]; lag2=f[13]
    _,p,b,rr,px,py,qx,qy,beta,lam,seed=inst[idx]
    assert rr==r and J==64 and DB==6
    if found<0: unsolved+=1; continue
    assert mul(found,(px,py),p)==(qx,qy); ver+=1
    cell.setdefault((var,u),[]).append(dict(cu=cert[(p,b)],adds=adds,l2=lag2,esc=escs))
rnd=random.Random(1841)
def rate(rs): return sum(z['l2'] for z in rs)/sum(z['adds'] for z in rs)
def boot(rs,fn,B=1000,raw=False):
    cs={}
    for z in rs: cs.setdefault(z['cu'],[]).append(z)
    ks=sorted(cs); out=[fn([z for _ in ks for z in cs[rnd.choice(ks)]]) for _ in range(B)]
    return out if raw else sorted(out)
print('verified',ver,'unsolved',unsolved,'curves',len(cert))
print('A  steps             n  adds/solve  lag2 events  total adds  rate/add [CI]  1/(A*J)  rate*A*J')
res={}
for var,A in ((2,2),(1,6)):
    for u,name in ((0,'canonical-rescaling'),(1,'unit-agnostic')):
        rs=cell[(var,u)]; tadds=sum(z['adds'] for z in rs); ev=sum(z['l2'] for z in rs)
        pred=1/(A*64)
        if ev>0:
            bs=boot(rs,rate); print('%d  %-19s %3d %10.0f %12d %11d  %.5f [%.5f,%.5f]  %.5f  %.3f'%(A,name,len(rs),tadds/len(rs),ev,tadds,rate(rs),bs[25],bs[974],pred,rate(rs)/pred))
        else:
            print('%d  %-19s %3d %10.0f %12d %11d  0 (95%% upper bound %.2e)  %.5f  -'%(A,name,len(rs),tadds/len(rs),ev,tadds,3.0/tadds,pred))
        res['A%d_%s_events'%(A,name)]=ev
print('factor-A ratio rate(A=2)/rate(A=6) in canonical-rescaling cells [CI] (curve-paired bootstrap; expected 3):')
a=cell[(2,0)]; b=cell[(1,0)]
cs=sorted({z['cu'] for z in a})
def pairs(pick,rs): 
    d={}
    for z in rs: d.setdefault(z['cu'],[]).append(z)
    return [z for c in pick for z in d.get(c,[])]
rr=[]
for _ in range(1000):
    pick=[rnd.choice(cs) for _ in cs]; rr.append(rate(pairs(pick,a))/rate(pairs(pick,b)))
rr.sort(); print('  %.3f [%.3f,%.3f]'%(rate(a)/rate(b),rr[25],rr[974]))
print('mean additions per solve ratio unit-agnostic / canonical (paired by instance, per A):')
for var,A in ((2,2),(1,6)):
    print('  A=%d: %.3f'%(A,sum(z['adds'] for z in cell[(var,1)])/sum(z['adds'] for z in cell[(var,0)])))
print(json.dumps({'curves':len(cert),'verified':ver,'unsolved':unsolved,'cells':len(cell)},sort_keys=True))
