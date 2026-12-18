#!/usr/bin/env python3
"""T-1283 stdlib verifier: certify the three small j=0 curves, replay every exact
Grover state-vector simulation, and check the t50/t99/gate ledgers."""
import json, math

def is_prime(n):
    if n < 2: return False
    d=n-1;s=0
    while d%2==0: d//=2;s+=1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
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
    x1,y1=P; x2,y2=Q
    if x1==x2:
        if (y1+y2)%p==0: return None
        m=(3*x1*x1)*pow(2*y1,-1,p)%p
    else: m=(y2-y1)*pow(x2-x1,-1,p)%p
    x3=(m*m-x1-x2)%p
    return (x3,(m*(x1-x3)-y1)%p)

def mul(k,P,p):
    R=None
    while k:
        if k&1: R=add(R,P,p)
        P=add(P,P,p); k>>=1
    return R

def main():
    import t1283_grover_sim as G
    D=json.load(open('t1283_results.json'))
    total=0
    for cn,cv in D['curves'].items():
        p,b,r,P=cv['p'],cv['b'],cv['r'],tuple(cv['P'])
        assert is_prime(p) and is_prime(r) and p%3==1
        assert (P[1]**2-(P[0]**3+b))%p==0
        assert mul(r,P,p) is None
        Q=mul(cv['n'],P,p); assert Q is not None
        assert mul(r,Q,p) is None
        for row in cv['rows']:
            S=row['S']; a=cv['n']%(1<<S); M=(r-1-a)//(1<<S)+1
            assert row['a']==a and row['M']==M
            mark=(cv['n']-a)//(1<<S)
            g=G.grover_cell(M,mark)
            assert row['q']==g['q'] and row['N']==g['N']
            assert row['t50']==g['t50'] and row['t99']==g['t99']
            assert abs(row['p99']-g['p99'])<1e-12 and abs(row['best_p']-g['best_p'])<1e-12
            assert row['norm_error']<1e-9
            assert row['T_classical_union']==G.classical_bound(r,S)
            assert row['layers99']==2*row['t99']+1
            assert row['gates99']==row['q']+row['t99']*(4*row['q']+2)
            # exact Grover amplitude at t99
            theta=math.asin(1/math.sqrt(row['N']))
            pform=math.sin((2*row['t99']+1)*theta)**2
            assert abs(pform-row['p99'])<1e-9
            total+=1
    print(json.dumps({'ok':True,'curves':len(D['curves']),'rows':total,
                      'grover_replayed':True,'curves_certified':True},separators=(',',':')),
          end='')

if __name__=='__main__': main()
