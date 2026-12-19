# gen_t1690.py: 30 prime-order j=0 curves y^2=x^3+b at 44 bits (p = 7 mod 12, CM by Z[omega], cofactor 1), 8 random targets each = 240 instances
import json
exec(open('gen_j0.py').read().split('if __name__')[0])
allv=make_instances(44,30,8,1690044)
json.dump(allv,open("instances.json","w"))
with open("instances.txt","w") as f:
    for i,d in enumerate(allv):
        f.write("%d %d %d %d %d %d %d %d %d %d %d\n"%(i,d['p'],d['b'],d['r'],d['P'][0],d['P'][1],d['Q'][0],d['Q'][1],d['beta'],d['lam'],d['seed']))
print(len(allv))
