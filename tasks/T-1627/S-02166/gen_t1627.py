# gen_t1627.py: prime-order j=0 curves y^2=x^3+b, p = 7 mod 12, 20 curves x 10 targets per size at 44/48/52 bits
import json
exec(open('gen_j0.py').read().split('if __name__')[0])
allv=[]
for bits in (44,48,52): allv+=make_instances(bits,20,10,1627000+bits)
json.dump(allv,open("instances.json","w"))
with open("instances.txt","w") as f:
    for i,d in enumerate(allv):
        f.write("%d %d %d %d %d %d %d %d %d %d %d\n"%(i,d['p'],d['b'],d['r'],d['P'][0],d['P'][1],d['Q'][0],d['Q'][1],d['beta'],d['lam'],d['seed']))
print(len(allv))
