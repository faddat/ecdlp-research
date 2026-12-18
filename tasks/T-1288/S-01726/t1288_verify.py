#!/usr/bin/env python3
"""Stdlib exact small-r optimum checker for T-1288 / R22.2 (T<=2 grid)."""
import json, math, random

RS=(7,13,19,31,37)
SS=tuple(range(0,6)); TS=(0,1,2)

def uk6(T):
    # closed form of checked Uk(6,T,1,0)=1+6*C(T,2)
    return 1+6*(T*(T-1)//2)

def g6(r):
    assert r%6==1 and all(r%d for d in range(2,int(r**.5)+1))
    lam=next(x for x in range(2,r) if (x*x+x+1)%r==0)
    Z=sorted({(s*lam**k)%r for s in (1,r-1) for k in (0,1,2)})
    assert len(Z)==6 and 1 in Z and r-1 in Z
    return Z

def classmap(r,Z):
    return tuple(min((z*v)%r for z in Z) for v in range(r))

def form_sig(r,cm,c0,c1):
    return tuple(cm[(c0+c1*n)%r] for n in range(r))

def main():
    # R22.1 finite bound coefficient, exact for T=0,1,2.
    assert [uk6(T) for T in TS]==[1,1,7]
    all_rows=[]; gaps=0; agree=0; sat=0
    for r in RS:
        Z=g6(r); cm=classmap(r,Z)
        # all r^2 affine forms: distinct orbit-class signatures; this is the exhaustive
        # query-space enumeration for T=2's first and second oracle query.
        sigs={form_sig(r,cm,c0,c1) for c0 in range(r) for c1 in range(r)}
        # T=0/1: one leaf per tree, max one secret. T=2: first query has one answer;
        # second partitions by equality of orbit-class signatures => at most 2 leaves.
        one_tree={0:1,1:1,2:(2 if len(sigs)>1 else 1)}
        assert one_tree[2]==2
        for S in SS:
            for T in TS:
                exact=min(r,(2**S)*one_tree[T])     # 2^S advice trees, disjoint leaf guesses
                bound=2**S*uk6(T)
                clipped=min(r,bound); gap=max(0,clipped-exact); agree += (gap==0); gaps += (gap>0)
                if clipped==r: sat += 1
                all_rows.append([r,S,T,exact,bound,clipped,gap])

    # Certified constructive pair covering: for any two secrets a != b,
    # q1(n)=0 and q2(n)=n-a sends a to response 0 and b to response 1.
    for r in RS:
        Z=g6(r); cm=classmap(r,Z); a=0; b=1
        for a in range(r):
            for b in range(r):
                if a==b: continue
                # T=2 response with q1(n)=0, q2(n)=n-a
                ra = cm[(0)%r]==cm[(a-a)%r]   # True -> response 0
                rb = cm[(b-a)%r]==cm[0]       # must be False -> response 1
                assert ra and not rb
    out={"ok":True,"cells":len(all_rows),"r_values":list(RS),"S_values":list(SS),"T_values":list(TS),
         "one_tree_exact":{"0":1,"1":1,"2":2},
         "agree_cells_clipped":agree,"gap_cells":gaps,"saturated_cells":sat,
         "max_gap":max(row[6] for row in all_rows),
         "S0_baseline":[[r,T,min(r,uk6(T)),min(r,(2**0)*{0:1,1:1,2:2}[T])] for r in RS for T in TS],
         "components":"exact=min(r,2^S*T!); bound=2^S*Uk6(T); S/T separate",
         "rows":all_rows}
    print(json.dumps(out,separators=(',',':')))
if __name__=='__main__': main()
