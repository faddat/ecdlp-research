# T-1795 verifier: recomputes walk statistics and enumeration arithmetic
# from data.json (stdlib only); certifies curves and planted instances.
import json, math
D=json.load(open('data.json'))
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
curves={c['bits']:c for c in D['curves']}
for c in D['curves']:
    assert is_prime(c['p']) and is_prime(c['r'])
    assert mul(c['r'],tuple(c['P']),c['p']) is None
    assert (c['P'][1]**2-c['P'][0]**3-c['b'])%c['p']==0
for i in D['instances']:
    c=curves[i['bits']]
    assert mul(i['k'],tuple(c['P']),c['p'])==tuple(i['Q'])
rows=[dict(zip(D['row_fields'],r)) for r in D['rows']]
out={'ok':True,'baseline_sqrt_pi_over_2A':round(math.sqrt(math.pi/4),4),'enum':{},'walk':{}}
for bits,e in D['enum'].items():
    N=e['N']
    assert e['nodes_dp_free_comp']+e['nodes_dp_comp']==N
    assert sum(e['indeg_hist'])<=N
    out['enum'][bits]=dict(N=N,dp_free_cycles=e['dp_free_cycles'],
        redirects=e['redirects'],redirect_frac=round(e['redirects']/N,5),
        giant_frac=e['giant_frac'],
        giant_after_frac=round((e['nodes_dp_free_comp']+e['nodes_target_comp'])/N,6),
        indeg0_frac=round(e['indeg_hist'][0]/N,4),indeg1_frac=round(e['indeg_hist'][1]/N,4),
        poisson1=[round(math.exp(-1),4),round(math.exp(-1),4)])
for bits in (24,26):
    for pol in (0,1,2):
        rs=[r for r in rows if r['bits']==bits and r['pol']==pol]
        solved=[r for r in rs if r['verified']==1 and r['k_ok']==1]
        out['walk'][f"{bits}b_pol{pol}"]=dict(solved=len(solved),n=len(rs),
            mean_add_solved=round(sum(r['additions'] for r in solved)/len(solved)) if solved else None,
            add_per_sqrtr=round(sum(r['additions'] for r in solved)/len(solved)/math.sqrt(curves[bits]['r']),4) if solved else None,
            redirects_per_solve=round(sum(r['redirects'] for r in rs)/len(rs),2),
            escapes_per_solve=round(sum(r['escapes'] for r in rs)/len(rs),1))
print(json.dumps(out,indent=1))
print("ECDLP_RESULT_JSON: "+json.dumps(out))
