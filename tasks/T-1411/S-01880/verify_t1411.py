# Stdlib-only verifier for T-1411: re-checks every recovered scalar of results.txt by [k]P == Q, re-certifies curves,
# and recomputes the mean-additions speedups. Prints one JSON line.
import json, math, os, time
os.chdir(os.path.dirname(os.path.abspath(__file__)))
t0=time.time()
inst=json.load(open("instances.json"))
def is_prime(n):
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
cert={}
for i,d in enumerate(inst):
    key=(d['p'],d['b'],d['r'])
    if key not in cert:
        p,b,r=key; P=tuple(d['P'])
        assert is_prime(p) and p%12==7 and is_prime(r) and (P[1]**2-P[0]**3-b)%p==0
        assert mul(r,P,p) is None and P is not None            # r prime => P has order r
        assert (d['beta']**2+d['beta']+1)%p==0 and (d['lam']**2+d['lam']+1)%r==0
        assert mul(d['lam'],P,p)==(d['beta']*P[0]%p,P[1])        # phi(P)=[lambda]P
        cert[key]=True
    p=d['p']; assert mul(d['k'],tuple(d['P']),p)==tuple(d['Q'])
rows={}
for l in open("results.txt"):
    t=l.split(); i=int(t[0]); v=int(t[1]); k=int(t[10]); d=inst[i]
    assert k>0 and mul(k,tuple(d['P']),d['p'])==tuple(d['Q']), (i,v,k)   # independent check of every reported scalar
    rows[(i,v)]=(int(t[4]),float(t[9]))
assert len(rows)==2*len(inst)
out={"ok":True,"instances":len(inst),"curves":len(cert),"verified_scalars":len(rows)}
for bits in (40,44,48):
    ids=[i for i,d in enumerate(inst) if d['bits']==bits]
    a0=sum(rows[(i,0)][0] for i in ids)/len(ids); a1=sum(rows[(i,1)][0] for i in ids)/len(ids)
    s0=sum(rows[(i,0)][1] for i in ids)/len(ids); s1=sum(rows[(i,1)][1] for i in ids)/len(ids)
    out[str(bits)]={"n":len(ids),"add_speedup":round(a0/a1,3),"time_speedup":round(s0/s1,3)}
out["seconds"]=round(time.time()-t0,1)
print(json.dumps(out))
