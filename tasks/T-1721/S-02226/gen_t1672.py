# gen_t1672.py: 30 certified 44-bit general prime-order curves y^2=x^3+ax+b, 8 random targets each = 240 instances
import json
exec(open('gen.py').read().split('if __name__')[0])
allv=make(44,30,8,1672044)
json.dump(allv,open("instances.json","w"),separators=(',',':'))
with open("instances.txt","w") as f:
    for i,d in enumerate(allv):
        f.write("%d %d %d %d %d %d %d %d %d %d\n"%(i,d['p'],d['a'],d['r'],d['P'][0],d['P'][1],d['Q'][0],d['Q'][1],d['seed'],d['b']))
print(len(allv))
