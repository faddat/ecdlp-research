#!/usr/bin/env python3
import json,math,re
src=open('T1359_SeedBound.lean',encoding='utf8').read()
# strip Lean comments for the safety scan
stripped=re.sub(r'/-.*?-/','',src,flags=re.S)
stripped=re.sub(r'--.*','',stripped)
for bad in ['sorry','axiom ','native_decide','admit','unsafe']:
    assert bad not in stripped, bad
names=['Uk_one_two','tree_success_shoup','seed_success_card_le','seed_success_card_le_simple','seed_probability_bound','small_instances']
for n in names: assert ('theorem '+n) in src
B=lambda s,T: 2**s*(1+math.comb(T+2,2))
vals={(0,1):4,(1,1):8,(1,2):14,(2,2):28,(1,3):22,(4,4):256,(0,2):7}
for st,v in vals.items(): assert B(*st)==v
rows=[(7,0,1),(31,1,2),(31,2,2),(101,1,3),(1009,4,4)]
for r,s,T in rows: assert B(s,T)<=r
assert B(0,1)==1+math.comb(3,2)
assert B(1,2)==2*(1+math.comb(4,2))
assert 1+2**1*math.comb(4,2) <= B(1,2)
print(json.dumps({'ok':True,'lean_theorems_checked':names,'small_instances':[[s,T,B(s,T)] for s,T in vals],
 'r_rows':[[r,s,T,B(s,T)] for r,s,T in rows],'forbidden_lean_tokens':'none'},separators=(',',':')))
