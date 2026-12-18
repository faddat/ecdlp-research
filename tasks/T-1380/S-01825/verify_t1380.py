#!/usr/bin/env python3
"""T-1380: j=0 pseudo-Mersenne prime-order trace/kappa census, k=45..63.
p=2^k-c, odd c<=63, p prime, p=1 mod 3. Six twist traces from
4p=t0^2+3v0^2 (Thue lattice reduction). Prime-order twist classes get
explicit b (sextic representative g^i) and P with [r]P=O.
kappa=ord_r(p) exact via Pollard-rho factorization of r-1.
Pure stdlib, deterministic seeds."""
import json, math, random, time
def is_prime(n):
    if n<2: return False
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n%q==0: return n==q
    d=n-1;s=0
    while d%2==0: d//=2;s+=1
    for a in (2,325,9375,28178,450775,9780504,1795265022):  # deterministic <2^64
        if a%n==0: continue
        x=pow(a,d,n)
        if x in (1,n-1): continue
        for _ in range(s-1):
            x=x*x%n
            if x==n-1: break
        else: return False
    return True
def cornacchia(p):
    # 4p = t^2+3v^2 via Thue: sqrt(-3) mod p, lattice (p,0),(s,1), norm x^2+3y^2
    s=pow(-3,(p+1)//4,p) if p%4==3 else None
    if s is None or s*s%p!=(-3)%p:
        # Tonelli-Shanks generic
        if pow(-3,(p-1)//2,p)!=1: return None
        q=p-1;e=0
        while q%2==0: q//=2;e+=1
        z=2
        while pow(z,(p-1)//2,p)!=p-1: z+=1
        M=e;c=pow(z,q,p);t=pow(-3,q,p);R=pow(-3,(q+1)//2,p)
        while t!=1:
            i=1;tt=t*t%p
            while tt!=1: tt=tt*tt%p;i+=1
            b=pow(c,1<<(M-i-1),p);M=i;c=b*b%p;t=t*c%p;R=R*b%p
        s=R
    assert s*s%p==(-3)%p
    v1=(p,0);v2=(s,1)
    def norm(v): return v[0]*v[0]+3*v[1]*v[1]
    for _ in range(500):
        if norm(v2)<norm(v1): v1,v2=v2,v1
        mu=round((v1[0]*v2[0]+3*v1[1]*v2[1])/norm(v1))
        if mu==0: break
        v2=(v2[0]-mu*v1[0],v2[1]-mu*v1[1])
    for v in (v1,v2,(v1[0]+v2[0],v1[1]+v2[1]),(v1[0]-v2[0],v1[1]-v2[1]),
              (2*v1[0]+v2[0],2*v1[1]+v2[1]),(v1[0]+2*v2[0],v1[1]+2*v2[1])):
        # combinations give norm 4p or p; scale check
        if norm(v)==4*p: return abs(v[0]),abs(v[1])
        if norm(v)==p:
            t,vv=abs(v[0]),abs(v[1])
            # (2t)^2+3(2v)^2=4p
            return 2*t,2*vv
    return None
def ec_add(P,Q,p):
    if P is None: return Q
    if Q is None: return P
    x1,y1=P;x2,y2=Q
    if x1==x2 and (y1+y2)%p==0: return None
    lam=(3*x1*x1*pow(2*y1,-1,p) if P==Q else (y2-y1)*pow(x2-x1,-1,p))%p
    x3=(lam*lam-x1-x2)%p
    return (x3,(lam*(x1-x3)-y1)%p)
def ec_mul(k,P,p):
    R=None
    while k:
        if k&1: R=ec_add(R,P,p)
        P=ec_add(P,P,p);k>>=1
    return R
def pollard(n,rng):
    if n%2==0: return 2
    if n%3==0: return 3
    while True:
        x=rng.randrange(2,n);c=rng.randrange(1,n);y=x;d=1
        while d==1:
            x=(x*x+c)%n;y=(y*y+c)%n;y=(y*y+c)%n
            d=math.gcd(abs(x-y),n)
        if d!=n: return d
def factor(n,rng,out=None):
    if out is None: out={}
    if n==1: return out
    if is_prime(n): out[n]=out.get(n,0)+1;return out
    d=pollard(n,rng);factor(d,rng,out);factor(n//d,rng,out);return out
def ord_mod(a,r,rng):
    if r==2: return 1
    fac=factor(r-1,rng);ord_=r-1
    for q,e in fac.items():
        for _ in range(e):
            if ord_%q==0 and pow(a,ord_//q,r)==1: ord_//=q
            else: break
    assert pow(a,ord_,r)==1
    return ord_
def prim_root(p,rng):
    fac=factor(p-1,rng)
    g=2
    while True:
        if all(pow(g,(p-1)//q,p)!=1 for q in fac): return g
        g+=1
def find_point(p,b,r,rng):
    for _ in range(200):
        x=rng.randrange(p);rhs=(pow(x,3,p)+b)%p
        if rhs==0: continue
        if pow(rhs,(p-1)//2,p)!=1: continue
        # sqrt via Tonelli (p may be 1 mod 4)
        if p%4==3: y=pow(rhs,(p+1)//4,p)
        else:
            q=p-1;e=0
            while q%2==0: q//=2;e+=1
            z=2
            while pow(z,(p-1)//2,p)!=p-1: z+=1
            M=e;c=pow(z,q,p);t=pow(rhs,q,p);y=pow(rhs,(q+1)//2,p)
            while t!=1:
                i=1;tt=t*t%p
                while tt!=1: tt=tt*tt%p;i+=1
                bb=pow(c,1<<(M-i-1),p);M=i;c=bb*bb%p;t=t*c%p;y=y*bb%p
        if y*y%p!=rhs: continue
        P=(x,y)
        if ec_mul(r,P,p) is None: return P
    return None
def main():
    t0=time.time();rng=random.Random(1380)
    cand=primes=elig=0;classes=[];traces_all=[]
    for k in range(45,64):
        for c in range(1,64,2):
            cand+=1;p=(1<<k)-c
            if not is_prime(p): continue
            primes+=1
            if p%3!=1: continue
            elig+=1
            cv=cornacchia(p)
            assert cv is not None,(k,c,p)
            t0_,v0=cv
            assert t0_*t0_+3*v0*v0==4*p
            traces=set()
            for t in (t0_,-t0_):
                traces.add(t)
            for s1 in (1,-1):
                for s2 in (1,-1):
                    num=s1*t0_+s2*3*v0
                    if num%2==0: traces.add(num//2)
            traces=sorted(traces)
            assert len(traces)==6,(k,c,traces,t0_,v0)
            traces_all += traces
            prime_orders=[(t,p+1-t) for t in traces if is_prime(p+1-t)]
            if not prime_orders: continue
            g=prim_root(p,rng)
            used=set()
            for t,r in prime_orders:
                found=None
                for i in range(6):
                    if i in used: continue
                    b=pow(g,i,p)
                    P=find_point(p,b,r,rng)
                    if P is not None:
                        found=(i,b,P);used.add(i);break
                assert found is not None,(k,c,t,r)
                i,b,P=found
                kap=ord_mod(p%r,r,rng)
                classes.append({"k":k,"c":c,"p":p,"t":t,"r":r,"b":b,"i":i,
                                "Px":P[0],"Py":P[1],"kappa":kap})
    anom=[x for x in classes if x["t"]==1]
    kaps=[x["kappa"] for x in classes]
    summary={"candidates":cand,"prime_p":primes,"eligible_p_1mod3":elig,
      "prime_order_classes":len(classes),
      "t_eq_1":len(anom),
      "min_abs_t_prime_order":min(abs(x["t"]) for x in classes) if classes else None,
      "min_kappa":min(kaps) if kaps else None,
      "kappa_lt_20":sum(1 for x in kaps if x<20),
      "kappa_lt_30":sum(1 for x in kaps if x<30),
      "kappa_le_100":sum(1 for x in kaps if x<=100)}
    print(json.dumps(summary))
    small=sorted(classes,key=lambda x:x["kappa"])[:10]
    for x in small: print("small-kappa",json.dumps(x))
    print("seconds",round(time.time()-t0,1))
    print("ECDLP_RESULT_JSON: "+json.dumps({"ok":True,**summary}))
    json.dump(classes,open("/tmp/t1380_classes.json","w"))
if __name__=="__main__": main()
