#!/usr/bin/env python3
"""T-1722 brute-force cross-check: class-closed pattern counts.
Stdlib only. Enumerates all patterns (indices in [M], signs +/-1),
suffix coefficients, per-index sums. Odd m in {3,5,7} must give 0;
even m=2,4 sanity vs S-02180 formulas 2M and 12M^2-6M."""
import itertools, json
def count(M,m):
    total=0
    for idx in itertools.product(range(M),repeat=m):
        for signs in itertools.product((1,-1),repeat=m):
            coeff=[]
            for i in range(m):
                c=1
                for j in range(i,m): c*=signs[j]
                coeff.append(c)
            if all(sum(coeff[i] for i in range(m) if idx[i]==j)==0
                   for j in range(M)):
                total+=1
    return total
def main():
    table={}
    checks=[]
    for M in (2,3,4):
        table[str(M)]={}
        for m in (3,5,7):
            c=count(M,m); table[str(M)][str(m)]=c; checks.append(c==0)
        c2=count(M,2); c4=count(M,4)
        table[str(M)]['2']=c2; table[str(M)]['4']=c4
        checks.append(c2==2*M and c4==12*M*M-6*M)
    ok=all(checks) and len(checks)>0
    out={"task":"T-1722","ok":ok,"table":table}
    print(json.dumps(out,indent=1))
    print("ECDLP_RESULT_JSON: "+json.dumps(out))
    if not ok: raise SystemExit(1)
if __name__=="__main__": main()
