import random
exec(open('gen_base.py').read().split('if __name__')[0])
from gen_lib import mul
rng=random.Random(173148)
lines=[];i=0
for ci in range(20):
    c=curve(48,rng); p,r,P=c['p'],c['r'],c['P']
    for t in range(10):
        n=rng.randrange(1,r); Q=mul(n,P,0,p)
        lines.append("%d %d %d %d %d %d %d %d %d %d"%(i,p,0,r,P[0],P[1],Q[0],Q[1],rng.randrange(1<<62),1)); i+=1
open('inst48.txt','w').write('\n'.join(lines)+'\n'); print(len(lines))
