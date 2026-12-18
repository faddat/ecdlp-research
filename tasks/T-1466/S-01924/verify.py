import json, math, os, statistics
from collections import defaultdict
data=json.load(open('data.json' if os.path.exists('data.json') and 'timing' in json.load(open('data.json')) else 'data1466.json'))
curves=data['curves']
def isprime(n):
    if n<2: return False
    for q in [2,3,5,7,11,13,17,19,23,29,31,37]:
        if n%q==0: return n==q
    d=n-1;s=0
    while d%2==0: d//=2;s+=1
    for a in [2,325,9375,28178,450775,9780504,1795265022]:
        if a%n==0: continue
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
    x1,y1=P;x2,y2=Q
    if x1==x2 and (y1+y2)%p==0: return None
    lam=((3*x1*x1)*pow(2*y1,-1,p) if P==Q else (y2-y1)*pow(x2-x1,-1,p))%p
    x3=(lam*lam-x1-x2)%p; return (x3,(lam*(x1-x3)-y1)%p)
def mul(k,P,p):
    R=None
    while k:
        if k&1: R=add(R,P,p)
        P=add(P,P,p); k>>=1
    return R
cert=0
for cv in curves:
    p,b,r,P=cv['p'],cv['b'],cv['r'],tuple(cv['P'])
    assert cv['a']==0 and p%3==1 and isprime(p) and isprime(r)
    assert (P[1]**2-(P[0]**3+b))%p==0 and mul(r,P,p) is None
    assert abs(cv['N']-(p+1))<=2*math.isqrt(p)+1 and cv['N']==cv['cof']*r
    if cv['arm']=='sparse': assert p==(1<<cv['bits'])-cv['c'] and cv['c']<1000
    cert+=1
# shipped vector samples + counts
vec_checked=0
for cv in curves:
    key=f"{cv['bits']}_{cv['arm']}"
    for arm in ('sparse','generic','mont'):
        k=f"{key}_{arm}"
        if k not in data['vectors']: continue
        assert all(a*b%cv['p']==rr for a,b,rr in data['vectors'][k])
        vec_checked+=data['vectors'][k+'_checked']
# scalar muls
sm=0
for cv in curves:
    key=f"{cv['bits']}_{cv['arm']}"
    for arm in ('sparse','generic','mont'):
        k=f"{key}_{arm}"
        if k not in data['scalarmul']: continue
        rec=data['scalarmul'][k]
        assert list(mul(rec['n'],tuple(cv['P']),cv['p']))==rec['Q']
        sm+=1
g=defaultdict(list)
for t in data['timing']: g[(t['bits'],t['curve_arm'],t['mode'])].append(t['ns_per_op'])
med={k:statistics.median(v) for k,v in g.items()}
if os.environ.get('TABLE'):
    for k in sorted(g):
        v=sorted(g[k]); print(k,"median %.2f q1 %.2f q3 %.2f min %.2f max %.2f"%(med[k],v[1],v[5],v[0],v[-1]))
out={"ok":True,"curves_certified":cert,"vectors_checked_in_collection":vec_checked,"scalarmul_checked":sm,
     "timing_records":len(data['timing'])}
for bits in (36,40,44):
    out[f"b{bits}_mul_sparse_ns"]=round(med[(bits,'sparse','mul_sparse')],2)
    out[f"b{bits}_mul_generic_ns"]=round(med[(bits,'sparse','mul_generic')],2)
    out[f"b{bits}_mul_mont_sparsecurve_ns"]=round(med[(bits,'sparse','mul_mont')],2)
    out[f"b{bits}_mul_mont_genericcurve_ns"]=round(med[(bits,'generic','mul_mont')],2)
    out[f"b{bits}_sparse_vs_generic"]=round(med[(bits,'sparse','mul_generic')]/med[(bits,'sparse','mul_sparse')],2)
    out[f"b{bits}_sparse_vs_mont"]=round(med[(bits,'sparse','mul_mont')]/med[(bits,'sparse','mul_sparse')],2)
    out[f"b{bits}_dbl_sparse_ns"]=round(med[(bits,'sparse','dbl_sparse')],2)
    out[f"b{bits}_dbl_mont_ns"]=round(med[(bits,'generic','dbl_mont')],2)
    out[f"b{bits}_add_sparse_ns"]=round(med[(bits,'sparse','add_sparse')],2)
    out[f"b{bits}_add_mont_ns"]=round(med[(bits,'generic','add_mont')],2)
print(json.dumps(out))
