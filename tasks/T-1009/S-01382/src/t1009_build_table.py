import json,math
base='dsflash-ed1c55/'
C=json.load(open(base+'t1009_all_certificates.json'))
rows=[]; bell=[0,1,2,5,15]
for e in C:
 r,k,t,p=e['r'],e['k'],e['t'],e['patterns']; d=2**k; Cc=t*(t-1)//2
 bound=min(r,d*Cc+1)
 proven='certificate attains all r patterns' if p==r else ('affine pair-count bound attained' if k==0 else ('Bell partition bound attained' if p==min(r,bell[t]) else 'exhaustive t=4 search'))
 rows.append(dict(r=r,k=k,t=t,patterns=p,den=r,optimum_num=p,optimum_den=r,degree_bound_patterns=bound,degree_bound_tight=(p==bound),proven_by=proven,degree_bound_rational=f'{bound}/{r}' if bound<r else '1'))
rows.sort(key=lambda x:(x['r'],x['k'],x['t']))
# unresolved only cell
m=json.load(open(base+'t1009_k2_multianneal_results.json'))[0]
W={'r':13,'k':2,'t':4,'patterns':m['best'],'den':13,'u':m['u'],'v':m['v'],'label_coeffs':m['C'],'certificate_type':'two_product_span','note':'valid lower-bound witness, not an optimality claim; search found no 12th or 13th pattern and no exhaustive upper-bound proof was completed'}
out={'rows':rows,'capped_cells':[{'r':13,'k':2,'cap_t':3,'lowest_tested_non_success_t':4,'best_found_patterns_at_t4':11,'upper_trivial':13}],'unresolved_witness':W,'bell':bell,'definitions':{'k':'total pointwise multiplication gates shared by the label construction','t':'number of labels','score':'number of distinct equality patterns; success numerator over denominator r'}}
json.dump(out,open(base+'t1009_optima.json','w'),indent=1)
print('rows',len(rows),'tight',sum(x['degree_bound_tight'] for x in rows),'not tight',sum(not x['degree_bound_tight'] for x in rows))
for r in [5,7,11,13]:
 for k in [0,1,2]:
  g=[x for x in rows if x['r']==r and x['k']==k]
  print(r,k,[x['patterns'] for x in g])
# proof metadata
import re
log=open(base+'t1009_exhaust_k1_t4.log').read()
vals=[]
for mm in re.finditer(r'RESULT r (\d+) max_t4_k1 (\d+)',log): vals.append((int(mm.group(1)),int(mm.group(2))))
proof={'r11':{'p3_5_triples':145200,'orbits':1452,'max_patterns_after_any_fourth':8},'r13':{'p3_5_triples':446160,'orbits':3099,'max_patterns_after_any_fourth':8},'p3_le4_upper':10,'exact_t4':{'r11':10,'r13':10},'log_results':vals}
json.dump(proof,open(base+'t1009_exhaust_k1_t4_results.json','w'),indent=1)
