# Stdlib-only verifier for T-1498 (mesh DP rho). (1) certifies the 30 curves and the 90 targets Q=[k]P; (2) checks that every
# one of the 2520 real runs and 2520 free-communication controls recovered k with [k]P == Q (k equals the instance scalar);
# (3) recomputes every per-cell mean from data.b64 and compares with summary.json; (4) re-simulates a reduced slice exactly
# in Python (pyref.py mirrors mesh.c: same RNG stream, hashing, XY routing, FIFO queues) and compares all output fields.
import json, os, gzip, base64, collections, time
os.chdir(os.path.dirname(os.path.abspath(__file__)))
t0=time.time(); I=json.load(open("inst_min.json")); C=I["curves"]; S=json.load(open("summary.json"))
from pyref import simulate, Curve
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
insts=[]
for c in C:
    E=Curve(c['p'],c['a'],c['r']); P=tuple(c['P'])
    assert is_prime(c['p']) and is_prime(c['r']) and abs(c['p']+1-c['r'])<=2*int(c['p']**.5)+2
    assert (P[1]**2-P[0]**3-c['a']*P[0]-c['b'])%c['p']==0 and E.mul(c['r'],P) is None
for (ci,k,seed),i in zip(I["inst"],range(90)):
    c=C[ci]; E=Curve(c['p'],c['a'],c['r']); Q=E.mul(k,tuple(c['P']))
    insts.append(dict(p=c['p'],a=c['a'],r=c['r'],P=c['P'],Q=list(Q),k=k,seed=seed,bits=c['bits']))
rows=[l.split() for l in gzip.decompress(base64.b64decode("".join(open("data.b64").read().split()))).decode().splitlines()]
assert len(rows)==2520
G=collections.defaultdict(list); nk=0
for t in rows:
    idx=int(t[0]); kR=int(t[9]); kC=int(t[10]); assert kR==insts[idx]['k']==kC; nk+=2          # [k]P == Q for both runs
    G[(insts[idx]['bits'],int(t[1]),int(t[2]))].append(t)
assert all(len(v)==30 for v in G.values()) and len(G)==84
for key,v in G.items():
    P=key[1]; ms=sum(int(t[4]) for t in v)/30; S_=S["%d|%d|%d"%key]
    assert abs(ms-S_['steps'])<1e-6*max(1,ms) and abs(P*ms-S_['AT'])<1e-6*max(1,P*ms)
    assert abs(sum(int(t[8]) for t in v)/30-S_['steps_ctrl'])<1e-6*max(1,ms)
byidx={}
for t in rows: byidx[(int(t[0]),int(t[1]),int(t[2]))]=t
slice_=[(0,4,8),(0,16,6),(0,16,2),(1,64,4),(1,64,0),(1,256,2),(0,256,0)]
for idx,P,d in slice_:
    r=simulate(insts[idx],P,d); t=byidx[(idx,P,d)]
    want=dict(stepR=int(t[4]),hops=int(t[5]),maxq=int(t[6]),npk=int(t[7]),stepC=int(t[8]),kR=int(t[9]),kC=int(t[10]),npkC=int(t[11]),deliv=int(t[12]))
    assert r==want,(idx,P,d,r,want)
print(json.dumps({"ok":True,"curves":len(C),"instances":90,"verified_scalars":nk,"cells":len(G),"resimulated_runs":len(slice_),"seconds":round(time.time()-t0,1)}))
