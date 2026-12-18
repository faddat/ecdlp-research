# gen_t1667.py: sessions for multi-target DP rho: per size 10 random prime-order curves y^2=x^3+ax+b, 3 target sets of 64 targets each
# -> 30 sessions per size (sessions.txt for the engine, sessions.json with planted scalars)
import json
exec(open('gen.py').read().split('if __name__')[0])
sess=[]
for bits in (40,44):
    rng=random.Random(1667000+bits)
    for ci in range(10):
        c=gen_curve(bits,rng)
        for si in range(3):
            ks=[rng.randrange(1,c['r']) for _ in range(64)]
            Qs=[mul(k,c['P'],c['a'],c['p']) for k in ks]
            sess.append(dict(bits=bits,curve=ci,p=c['p'],a=c['a'],b=c['b'],r=c['r'],P=list(c['P']),Qs=[list(q) for q in Qs],ks=ks,seed=rng.randrange(1,2**62)))
json.dump(sess,open('sessions.json','w'),separators=(',',':'))
with open('sessions.txt','w') as f:
    for i,d in enumerate(sess):
        f.write("%d %d %d %d %d %d %d %d 64 %s\n"%(i,d['p'],d['a'],d['b'],d['r'],d['P'][0],d['P'][1],d['seed']," ".join("%d %d"%(q[0],q[1]) for q in d['Qs'])))
print(len(sess))
