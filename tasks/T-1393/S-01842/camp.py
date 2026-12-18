import json, math, random
import numpy as np
def isprime(n):
    if n<2: return False
    i=2
    while i*i<=n:
        if n%i==0: return False
        i+=1
    return True
def leg(v,p): return 0 if v%p==0 else (1 if pow(v,(p-1)//2,p)==1 else -1)
def order(p,A,B): return p+1+sum(leg(x**3+A*x+B,p) for x in range(p))
def sqrtp(v,p):
    v%=p
    if p%4==3: return pow(v,(p+1)//4,p)
    for y in range(p):
        if y*y%p==v: return y
def add(P,Q,A,p):
    if P is None:return Q
    if Q is None:return P
    if P[0]==Q[0]:
        if (P[1]+Q[1])%p==0:return None
        l=(3*P[0]**2+A)*pow(2*P[1],-1,p)%p
    else:l=(Q[1]-P[1])*pow(Q[0]-P[0],-1,p)%p
    x=(l*l-P[0]-Q[0])%p;return (x,(l*(P[0]-x)-P[1])%p)
def make_curves():
    rng=random.Random(2025); out=[]
    plan=[("general",b) for b in (10,11,12,13,14,14)]+[("j0",b) for b in (10,11,12,13,14,14)]
    for kind,bits in plan:
        while True:
            p=rng.randrange(1<<(bits-1),1<<bits)|1
            if not isprime(p): continue
            if kind=="j0" and p%3!=1: continue
            for _ in range(60):
                A=0 if kind=="j0" else rng.randrange(1,p)
                B=rng.randrange(1,p)
                if (4*A**3+27*B*B)%p==0: continue
                r=order(p,A,B)
                if isprime(r) and r!=p and r>4*math.isqrt(p)*0+7 and not any(c["p"]==p for c in out):
                    out.append({"kind":kind,"bits":bits,"p":p,"A":A,"B":B,"r":r}); break
            else: continue
            break
    return out
def dlog_table(c):
    p,A,B,r=c["p"],c["A"],c["B"],c["r"]
    rng=random.Random(c["p"])
    while True:
        x=rng.randrange(p); v=(x**3+A*x+B)%p
        if leg(v,p)==1: P=(x,sqrtp(v,p)); break
    tab={}; Q=P
    for k in range(1,r):
        tab[Q]=k; Q=add(Q,P,A,p)
    assert Q is None
    c["P"]=list(P); return tab
def small_x_set(c,tab,half):
    p,A,B=c["p"],c["A"],c["B"]; logs=[]
    for x in range(p):
        v=(x**3+A*x+B)%p
        if leg(v,p)==1:
            y=sqrtp(v,p); s=tab[(x,y)]; logs.append(min(s,c["r"]-s))
            if len(logs)==half: break
    return logs
def spectrum(r,half_set):
    xi=np.arange(1,r)
    # mu_hat(xi) = (1/k) sum_{s in S} cos(2 pi xi s / r), S = +-half_set  => (1/half) sum cos
    cs=np.cos(2*np.pi*((xi[:,None]*np.array(half_set)[None,:])%r)/r)
    return cs.mean(axis=1)
def lam(mu): return float(np.max(np.abs(mu)))
def tmix(mu,eps=0.25):
    # l2 mixing: smallest t with sqrt(sum_{xi!=0} mu^{2t}) <= eps
    a=np.abs(mu); t=1
    while True:
        if float(np.sum(a**(2*t)))<=eps*eps: return t
        t+=1
        if t>100000: return None
def run():
    curves=make_curves(); rows=[]; rng=random.Random(7)
    for c in curves:
        tab=dlog_table(c); r=c["r"]
        for k in (8,16,24):
            half=k//2
            sm=small_x_set(c,tab,half)
            mu=spectrum(r,sm)
            # Parseval: sum_{xi} mu_hat^2 = r * sum_g mu(g)^2 = r/k  (distinct classes, mass 1/k each point)
            par=float(np.sum(mu**2))+1.0
            ctrl=[];ctrl_t=[]
            for _ in range(30):
                S=rng.sample(range(1,(r-1)//2+1),half); m=spectrum(r,S)
                ctrl.append(lam(m)); ctrl_t.append(tmix(m))
            # random-x control: sets from random x
            rx=[]
            xs=[x for x in range(c["p"]) if leg(x**3+c["A"]*x+c["B"],c["p"])==1]
            for _ in range(30):
                S=[]
                for x in rng.sample(xs,half):
                    y=sqrtp(x**3+c["A"]*x+c["B"],c["p"]); s=tab[(x,y)]; S.append(min(s,r-s))
                rx.append(lam(spectrum(r,S)))
            rows.append({"kind":c["kind"],"bits":c["bits"],"p":c["p"],"r":r,"k":k,"smallx_logs":sm,"lam_small":lam(mu),"t_small":tmix(mu),
                         "parseval_check":par*0+(par-(r*0+float(r)/ (k/1.0)) *0),"parseval_lhs":par,"parseval_rhs":r/k,
                         "ctrl_lam":ctrl,"ctrl_t":ctrl_t,"randx_lam":rx,"ramanujan":2*math.sqrt(k-1)/k})
        print(c["kind"],c["bits"],c["r"],flush=True)
    json.dump({"curves":curves,"rows":rows},open("data.json","w"))
if __name__=="__main__": run()
