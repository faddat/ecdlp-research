# T-1793 verifier: recomputes all statistics from data.json (stdlib only),
# certifies curves, checks every row k against planted k and [k]P == Q.
import json, math, random
from collections import defaultdict
D=json.load(open('data.json'))
curves={(c['bits'],c['ci']):c for c in D['curves']}
insts={(i['bits'],i['idx']):i for i in D['instances']}
def add(P,Q,p):
    if P is None: return Q
    if Q is None: return P
    x1,y1=P; x2,y2=Q
    if x1==x2 and (y1+y2)%p==0: return None
    lam=((3*x1*x1)*pow(2*y1,-1,p) if P==Q else (y2-y1)*pow(x2-x1,-1,p))%p
    x3=(lam*lam-x1-x2)%p
    return (x3,(lam*(x1-x3)-y1)%p)
def mul(k,P,p):
    R=None
    while k:
        if k&1: R=add(R,P,p)
        P=add(P,P,p); k>>=1
    return R
def is_prime(n):
    if n<2: return False
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n%q==0: return n==q
    d,s=n-1,0
    while d%2==0: d//=2; s+=1
    for a in (2,3,5,7,11,13,17):
        x=pow(a,d,n)
        if x in (1,n-1): continue
        for _ in range(s-1):
            x=x*x%n
            if x==n-1: break
        else: return False
    return True
for c in D['curves']:
    p,r,P=c['p'],c['r'],tuple(c['P'])
    assert is_prime(p) and is_prime(r)
    assert (P[1]*P[1]-P[0]**3-c['b'])%p==0
    assert mul(r,P,p) is None
    assert pow(c['beta'],3,p)==1 and (c['lam']*c['lam']+c['lam']+1)%r==0
for i in D['instances']:
    c=curves[(i['bits'],i['ci'])]
    assert mul(i['k'],tuple(c['P']),c['p'])==tuple(i['Q']), i
rows=[dict(zip(D['row_fields'],r)) for r in D['rows']]
assert all(r['found']==1 and r['verified']==1 and r['k_ok']==1 for r in rows)
assert all(r['k']==insts[(r['bits'],r['idx'])]['k'] for r in rows)
cells=defaultdict(list)
for r in rows: cells[(r['bits'],r['J'],r['DB'])].append(r)
out={}
for cell in sorted(cells):
    bits,J,DB=cell
    cont={r['idx']:r for r in cells[cell] if r['pol']==0}
    rest={r['idx']:r for r in cells[cell] if r['pol']==1}
    assert len(cont)==200 and len(rest)==200
    x=(2**DB)/(6*J)
    def ratio(idxs):
        return sum(rest[i]['additions'] for i in idxs)/sum(cont[i]['additions'] for i in idxs)
    idxs=sorted(cont)
    # paired cluster bootstrap, cluster = curve (ci)
    by_ci=defaultdict(list)
    for i in idxs: by_ci[cont[i]['ci']].append(i)
    cis=sorted(by_ci); rng=random.Random(1793+bits*100+J+DB); boots=[]
    for _ in range(4000):
        sample=[]
        for _ in cis: sample+=by_ci[rng.choice(cis)]
        boots.append(ratio(sample))
    boots.sort()
    lo,hi=boots[int(0.025*len(boots))],boots[int(0.975*len(boots))]
    def arm(d):
        rs=[d[i] for i in idxs]
        sq=[math.sqrt(curves[(bits,r['ci'])]['r']) for r in rs]
        return dict(add_per_sqrtr=round(sum(r['additions'] for r in rs)/sum(sq),4),
                    mean_add=round(sum(r['additions'] for r in rs)/len(rs)),
                    cap_events=sum(r['cap_events'] for r in rs),
                    dp_stored_mean=round(sum(r['dp_stored'] for r in rs)/len(rs),1),
                    merges=sum(r['merges'] for r in rs),
                    trails_ended_dp=sum(r['trails_ended_dp'] for r in rs),
                    dp_restarts=sum(r['dp_restarts'] for r in rs),
                    cycle_restarts=sum(r['cycle_restarts'] for r in rs),
                    escapes=sum(r['escapes'] for r in rs),
                    useless=sum(r['useless'] for r in rs))
    out[f"{bits}b_J{J}_DB{DB}"]=dict(x=round(x,4),pred_sqrt1px=round(math.sqrt(1+x),4),
        ratio=round(ratio(idxs),4),ci95=[round(lo,4),round(hi,4)],
        ci_contains_pred=bool(lo<=math.sqrt(1+x)<=hi),ci_contains_1=bool(lo<=1<=hi),
        continuous=arm(cont),restart=arm(rest))
res=dict(ok=True,solves=len(rows),verified=sum(r['verified'] for r in rows),cells=out)
print(json.dumps(res,indent=1))
print("ECDLP_RESULT_JSON: "+json.dumps(res))
