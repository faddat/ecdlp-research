import json,random,math
seeds=json.load(open('t1254_curve_seeds.json'))
# import helpers from generator
from gen_t1254_curves import is_prime, sqrt_mod, add, mul

def find_beta(p):
    for g in range(2,1000):
        b=pow(g,(p-1)//3,p)
        if b!=1: return b
def find_lam(r):
    for g in range(2,1000):
        w=pow(g,(r-1)//3,r)
        if w!=1 and (w*w+w+1)%r==0: return w
    raise Exception('no lam')
def find_beta_lam(p,r,P):
    beta=find_beta(p); lam=find_lam(r)
    if mul(lam,P,p)!=(beta*P[0]%p,P[1]%p):
        lam=(lam*lam)%r
        if mul(lam,P,p)!=(beta*P[0]%p,P[1]%p):
            raise Exception('phi mismatch')
    return beta,lam
res={}; 
for ks,rows in seeds.items():
    rows=[r for r in rows]; res[ks]=[]
    for si,s in enumerate(rows):
        p=s['p']; r0=s['r']; b0=s['b0']; P0=tuple(s['P0']); c=s['c']
        beta,lam=find_beta_lam(p,r0,P0)
        rng=random.Random(11000+int(ks)*100+si)
        seen=set()
        for i in range(10):
            while True:
                u=rng.randrange(1,p)
                b=b0*pow(u,6,p)%p
                if b not in seen: seen.add(b); break
            P=(u*u%p*P0[0]%p, pow(u,3,p)*P0[1]%p)
            assert (P[1]*P[1]-(P[0]**3+b))%p==0
            assert mul(r0,P,p) is None
            res[ks].append({'bits':int(ks),'p':p,'c':c,'r':r0,'b':b,'P':[P[0],P[1]],'beta':beta,'lam':lam,'t':p+1-r0,'bclass':pow(b,(p-1)//6,p)})
    print(ks,len(res[ks]),'distinct p',len(set(x['p'] for x in res[ks])),'distinct t',len(set(x['t'] for x in res[ks])),'distinct bclass values',len(set(x['bclass'] for x in res[ks])))
json.dump(res,open('t1254_curves.json','w'))
print('saved')
