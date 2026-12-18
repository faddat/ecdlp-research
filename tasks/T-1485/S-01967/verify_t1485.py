# Stdlib-only verifier for T-1485 (class-walk jump-table sweep): certifies the 60 j=0 curves, checks Q=[k]P for 600 instances,
# checks every uncensored reported scalar, recomputes paired speedups. One JSON line.
import base64, io
def rows_iter():
    raw=gzip.decompress(base64.b64decode("".join(open("results.b64").read().split())))
    return raw.decode().splitlines()
import json, math, os, gzip, time, collections
os.chdir(os.path.dirname(os.path.abspath(__file__)))
t0=time.time(); I=json.load(open("inst_min.json")); C=I["curves"]
import gen
inst_full=[]
for _b in (40,44,48):
    inst_full += gen.make_instances(_b,20,10,777+_b)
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
for c in C:
    p,b,r=c['p'],c['b'],c['r']; P=tuple(c['P'])
    assert is_prime(p) and p%12==7 and is_prime(r) and (P[1]**2-P[0]**3-b)%p==0 and mul(r,P,p) is None
    assert (c['beta']**2+c['beta']+1)%p==0 and (c['lam']**2+c['lam']+1)%r==0 and mul(c['lam'],P,p)==(c['beta']*P[0]%p,P[1])
Qs=[mul(k,tuple(C[ci]['P']),C[ci]['p']) for ci,k in I["inst"]]
assert all(Qs[i]==tuple(inst_full[i]['Q']) for i in range(len(Qs)))
G=collections.defaultdict(lambda:{0:{},1:{}}); nver=0; ncens=0
for l in rows_iter():
    t=l.split(); i=int(t[0]); v=int(t[1]); k=int(t[8]); c=C[I["inst"][i][0]]
    if k<0: ncens+=1
    else:
        assert k==I["inst"][i][1] and mul(k,tuple(c['P']),c['p'])==Qs[i]; nver+=1
    G[(c['bits'],int(t[2]),int(t[3]))][v][i]=(int(t[4]),int(t[5]))
out={"ok":True,"curves":len(C),"instances":len(I["inst"]),"uncensored_scalars_verified":nver,"censored_runs":ncens,"cells":{}}
for key in sorted(G):
    ids=sorted(set(G[key][0])&set(G[key][1])); n=len(ids); assert n>=100,(key,n)
    a0=sum(G[key][0][i][0] for i in ids); a1=sum(G[key][1][i][0] for i in ids); cy=sum(G[key][1][i][1] for i in ids)
    out["cells"]["%d|%d|%d"%key]={"n":n,"speedup":round(a0/a1,3),"cyc_per_1e5":round(1e5*cy/a1,1)}
out["seconds"]=round(time.time()-t0,1); print(json.dumps(out))
