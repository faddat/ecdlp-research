import itertools,json,time
def pc(labels,r):
 vals=[tuple(f[n] for f in labels) for n in range(r)]
 return len(set(tuple(next((j for j in range(i) if v[j]==v[i]),i) for i in range(len(v))) for v in vals))
r=5
quads=[tuple((a*n*n+b*n+c)%r for n in range(r)) for a in range(r) for b in range(r) for c in range(r)]
assert len(set(quads))==r**3
best=0; cnt=0; t0=time.time()
for comb in itertools.combinations(quads,3):
    s=pc(comb,r)
    if s>best: best=s
    if s==5: cnt+=1
print('crosscheck r5 k1 t3 max',best,'triples_achieving',cnt,'triples_total',317750,'sec',round(time.time()-t0,1))
r=7
aff=[tuple((a*n+b)%r for n in range(r)) for a in range(r) for b in range(r)]
best2=0; cnt2=0
for comb in itertools.combinations(aff,4):
 s=pc(comb,r)
 if s>best2: best2=s
 if s==7: cnt2+=1
print('crosscheck r7 k0 t4 max',best2,'quadruples_achieving',cnt2,'quadruples_total',211876)
json.dump({'r5_k1_t3':{'max':best,'achieving':cnt,'total':317750},'r7_k0_t4':{'max':best2,'achieving':cnt2,'total':211876}},open('t1009_crosscheck_results.json','w'))
