#!/usr/bin/env python3
"""R34.2 exact small-r DP for faulty-addition (Ulam consistency) game.
N=C(T+2,2) equality tests from T generic additions, at most f adversarial
wrong answers. K = maximum number of candidate secrets simultaneously
guaranteed: a strategy tree of depth N whose every leaf consistent with a
candidate (within f lies) is labelled with that candidate.
State: histogram of the K candidates by lies used 0..f. Query class i:
YES: queried stays i, all others +1 lie (dropped above f).
NO: queried +1, others stay. Feasible iff some query class makes both
branches feasible; leaf feasible iff at most 1 candidate remains.
Tie-breaking: smallest query class. Pure stdlib, exact integers."""
import json, time
from functools import lru_cache
from math import comb
def branches(hist,i,f):
    yes=[0]*(f+1); yes[i]+=1
    for j in range(f+1):
        cnt=hist[j]-(1 if j==i else 0)
        if j+1<=f: yes[j+1]+=cnt
    no=list(hist); no[i]-=1
    if i+1<=f: no[i+1]+=1
    return tuple(yes),tuple(no)
def make_feasible(f):
    @lru_cache(maxsize=None)
    def feas(rem,hist):
        total=sum(hist)
        if total<=1: return True
        if rem==0: return False
        # volume pruning: sum_j hist[j]*V(rem,f-j) <= 2^rem
        vol=sum(hist[j]*sum(comb(rem,t) for t in range(f-j+1)) for j in range(f+1))
        if vol>2**rem: return False
        for i in range(f+1):
            if hist[i]==0: continue
            yes,no=branches(hist,i,f)
            if feas(rem-1,yes) and feas(rem-1,no): return True
        return False
    return feas
def strategy_tree(rem,hist,f):
    if sum(hist)<=1: return "leaf"+str(hist)
    feas=make_feasible(f)
    for i in range(f+1):
        if hist[i]:
            y,n=branches(hist,i,f)
            if feas(rem-1,y) and feas(rem-1,n):
                return f"q{i}[Y:{strategy_tree(rem-1,y,f)}|N:{strategy_tree(rem-1,n,f)}]"
    return "infeasible"
def main():
    t0=time.time();rows=[]
    for r in (5,7,11,13):
        for T in (1,2,3,4):
            N=comb(T+2,2)
            for f in (0,1,2):
                feas=make_feasible(f)
                K=max(k for k in range(r+1) if feas(N,tuple([k]+[0]*f)))
                V=sum(comb(N,i) for i in range(f+1))
                shoup=min(r,N+1)
                assert K<=shoup and K*V<=2**N
                if f==0: assert K==shoup
                rows.append({"r":r,"T":T,"N":N,"f":f,"K":K,"shoup":shoup,
                             "V":V,"volume_bound_floor":(2**N)//V})
                print(json.dumps(rows[-1]))
    print("tree T=2 f=1 K=3:",strategy_tree(6,(3,0),1))
    print("seconds",round(time.time()-t0,2))
    print("ECDLP_RESULT_JSON: "+json.dumps({"ok":True,"cells":len(rows),
      "K_by_r_T_f":[[[x["K"] for x in rows if x["r"]==r and x["T"]==T] for T in (1,2,3,4)] for r in (5,7,11,13)]}))
if __name__=="__main__": main()
