# gen_t1610.py: 10 random prime-order curves y^2=x^3+ax+b per size x 20 targets (600 instances) -> instances.json/.txt
import json
exec(open('gen.py').read().split('if __name__')[0])
allv=[]
for bits in (40,44,48): allv+=make(bits,10,20,6100+bits)
json.dump(allv,open("instances.json","w"),separators=(',',':'))
with open("instances.txt","w") as f:
    for i,d in enumerate(allv):
        f.write("%d %d %d %d %d %d %d %d %d %d\n"%(i,d['p'],d['a'],d['r'],d['P'][0],d['P'][1],d['Q'][0],d['Q'][1],d['seed'],d['b']))
