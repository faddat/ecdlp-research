import sys,time,random,json
sys.path.insert(0,'.')
from s4lib import *
from gen_curves import make, lam_omega
def valid_x(rnd,p,b):
    while True:
        x=rnd.randrange(1,p); P=point_of_x(x,p,b)
        if P and P[1]: return x
def closed_fb(rnd,p,b,om,m):
    fb=set()
    while len(fb)<m:
        x=valid_x(rnd,p,b); orb={x,x*om%p,x*om*om%p}
        if len(orb)==3 and not (orb&fb): fb|=orb
    return sorted(fb)
def plant(rnd,fb,p,b):
    while True:
        xs=[rnd.choice(fb) for _ in range(3)]
        pts=[point_of_x(x,p,b) for x in xs]
        pts=[(x,y if rnd.random()<.5 else (p-y)%p) for x,y in pts]
        R=ec_add(ec_add(pts[0],pts[1],p),pts[2],p)
        if R is not None: return R[0]
def nsol(S,fb,c,om,p):
    tg=[c,c*om%p,c*om*om%p]; n=0
    for a in fb:
        for bb in fb:
            for cc in fb:
                for t in tg:
                    if peval(S,[a,bb,cc,t],p)==0: n+=1
    return n
if __name__=="__main__":
    c=make(12,5); p,b=c['p'],c['b']; c['lam'],c['omega']=lam_omega(c); om=c['omega']
    rnd=random.Random(3)
    S=s4_poly(p,b); m=6
    fb=closed_fb(rnd,p,b,om,m); cc=plant(rnd,fb,p,b)
    print(fb,cc, 'nsol',nsol(S,fb,cc,om,p))
    alg=Alg(p,fb,pow(cc,3,p))
    t=time.time(); rb=rows_by_degree(alg,S); print('rows',time.time()-t,{d:len(v) for d,v in rb.items()})
    # sector split
    idx={}
    for w in range(3):
        batches=[]
        for d in sorted(rb):
            rows=[v for mon,v in rb[d] if weight(mon)==w]
            batches.append(rows)
        t=time.time(); rk=ranks_py(batches,p); print('sector',w,rk,time.time()-t)
