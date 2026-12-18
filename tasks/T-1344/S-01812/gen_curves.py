# Generate certified j=0 prime-order curves y^2 = x^3 + b over F_p (p = 1 mod 3), 24/28/32/36 bits.
import json, random, sys
def is_prime(n):
    if n < 2: return False
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % q == 0: return n == q
    d = n-1; s = 0
    while d % 2 == 0: d//=2; s+=1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x = pow(a,d,n)
        if x in (1,n-1): continue
        for _ in range(s-1):
            x = x*x % n
            if x == n-1: break
        else: return False
    return True
def add(P,Q,p):
    if P is None: return Q
    if Q is None: return P
    if P[0]==Q[0]:
        if (P[1]+Q[1])%p==0: return None
        l = 3*P[0]*P[0]*pow(2*P[1],-1,p)%p
    else: l=(Q[1]-P[1])*pow(Q[0]-P[0],-1,p)%p
    x=(l*l-P[0]-Q[0])%p
    return (x,(l*(P[0]-x)-P[1])%p)
def mul(k,P,p):
    R=None
    while k:
        if k&1: R=add(R,P,p)
        P=add(P,P,p); k>>=1
    return R
def sqrt_mod(a,p):
    a%=p
    if a==0: return 0
    if pow(a,(p-1)//2,p)!=1: return None
    q=p-1;s=0
    while q%2==0:q//=2;s+=1
    z=2
    while pow(z,(p-1)//2,p)!=p-1:z+=1
    m=s;c=pow(z,q,p);t=pow(a,q,p);r=pow(a,(q+1)//2,p)
    while t!=1:
        i=0;tt=t
        while tt!=1: tt=tt*tt%p;i+=1
        b=pow(c,1<<(m-i-1),p);m=i;c=b*b%p;t=t*c%p;r=r*b%p
    return r
def traces(p):
    # 4p = A^2 + 3 B^2; the six traces are +-A, +-(A+3B)/2, +-(A-3B)/2
    from math import isqrt
    res=set()
    for B in range(1, isqrt(4*p//3)+1):
        A2=4*p-3*B*B
        A=isqrt(A2)
        if A*A==A2:
            for t in (A,-A,(A+3*B)//2,-(A+3*B)//2,(A-3*B)//2,-(A-3*B)//2):
                if (t*t-4*p)<0: res.add(t)
            return sorted(res)
    return []
def make(bits, seed):
    rnd=random.Random(seed)
    while True:
        p=rnd.randrange(1<<(bits-1),1<<bits)|1
        if p%3!=1 or not is_prime(p): continue
        # find A,B by Cornacchia-free search: sqrt(-3) mod p
        s=sqrt_mod(-3,p)
        # find A,B with A^2+3B^2=4p using lattice reduction of (p,0),(s... ) simple: Cornacchia on x^2+3y^2=4p
        # use Cornacchia for x^2+3y^2 = m, m=4p: r0 = sqrt(-3) mod 4p style via brute: use gcd method
        from math import isqrt
        r0=s if s%2==1 else p-s  # odd root mod p
        # Cornacchia for x^2+3y^2=p
        a,b=p,r0
        lim=isqrt(p)
        while b>lim: a,b=b,a%b
        c2=p-b*b
        if c2%3: continue
        y2=c2//3; y=isqrt(y2)
        if y*y!=y2: continue
        x=b  # p = x^2+3y^2 -> 4p = (2x)^2+3(2y)^2
        A,B=2*x,2*y
        assert A*A+3*B*B==4*p
        for t in sorted({A,-A,(A+3*B)//2,-(A+3*B)//2,(A-3*B)//2,-(A-3*B)//2}):
            r=p+1-t
            if not is_prime(r) or r%3!=1: continue
            # find b with order r
            for _ in range(400):
                bb=rnd.randrange(1,p)
                x0=rnd.randrange(p); y0=rnd.randrange(1,p)
                # point with given y: x^3 = y^2 - b -> choose y,b then x = cube root; simpler pick x,b -> y^2
                x0=rnd.randrange(1,p)
                y2=(x0**3+bb)%p
                y0=sqrt_mod(y2,p)
                if y0 is None or y0==0: continue
                P=(x0,y0)
                if mul(r,P,p) is None:
                    return dict(bits=bits,p=p,b=bb,r=r,P=list(P),t=t)
def lam_omega(c):
    p,r,P,b=c['p'],c['r'],tuple(c['P']),c['b']
    s=sqrt_mod(-3,r)
    lam1=(-1+s)*pow(2,-1,r)%r
    # omega: cube root of unity in F_p
    g=2
    while True:
        w=pow(g,(p-1)//3,p)
        if w!=1: break
        g+=1
    for lam in (lam1, (-1-lam1)%r):
        for om in (w, w*w%p):
            Q=mul(lam,P,p)
            if Q==(om*P[0]%p,P[1]): return lam,om
    raise Exception('no match')
if __name__=="__main__":
    out=[]
    for bits,seed in ((24,1),(28,2),(32,3),(36,4)):
        c=make(bits,seed); c['lam'],c['omega']=lam_omega(c); out.append(c)
        print(bits,c['p'],c['r'],c['lam'],c['omega'],flush=True)
    json.dump(out,open('curves.json','w'),indent=1)
