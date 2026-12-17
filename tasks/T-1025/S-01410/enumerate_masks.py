#!/usr/bin/env python3
"""Exhaustive collision-mask census (supporting audit, pure stdlib)."""
import itertools, json, math
from pathlib import Path
OUT=Path(__file__).resolve().parent

def masks_for(r,T):
    forms=[(a,b) for a in range(r) for b in range(r)]
    inv=[0]+[pow(i,-1,r) for i in range(1,r)]
    masks=set()
    for comb in itertools.combinations(forms,T):
        mask=0
        for i in range(T):
            a,b=comb[i]
            for j in range(i):
                c,d=comb[j]
                if a!=c:
                    mask |= 1<<((d-b)*inv[(a-c)%r] % r)
        masks.add(mask)
    return masks

def main():
    rows=[]
    for r,T in [(5,1),(5,2),(5,3),(5,4),(7,1),(7,2),(7,3),(7,4),(11,1),(11,2),(11,3),(13,1),(13,2),(13,3)]:
        ms=masks_for(r,T)
        hist={str(k):sum(1 for m in ms if m.bit_count()==k) for k in sorted(set(m.bit_count() for m in ms))}
        # Compare with all point subsets up to C(T,2), the generic maximum.
        B=T*(T-1)//2
        allcnt=sum(math.comb(r,k) for k in range(min(r,B)+1))
        row={'r':r,'T':T,'arrangements_C':math.comb(r*r,T),'distinct_collision_masks':len(ms),
             'mask_size_hist':hist,'subsets_at_or_below_C_of_T_2':allcnt,
             'covers_all_subsets_le_C':len(ms)==allcnt}
        rows.append(row); print(row,flush=True)
    (OUT/'enumeration_audit.json').write_text(json.dumps({'rows':rows},indent=1))
if __name__=='__main__': main()
