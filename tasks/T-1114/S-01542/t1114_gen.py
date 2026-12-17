import random, math, time

def is_prime(n):
    if n < 2: return False
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % q == 0: return n == q
    d = n-1; s=0
    while d%2==0: d//=2; s+=1
    for a in (2,3,5,7,11,13,17):
        if a >= n: continue
        x=pow(a,d,n)
        if x==1 or x==n-1: continue
        for _ in range(s-1):
            x=x*x%n
            if x==n-1: break
        else: return False
    return True

def next_prime_below(n, mod3=None):
    x=n-1
    if x%2==0: x-=1
    while x>2:
        if (mod3 is None or x%3==mod3) and is_prime(x): return x
        x-=2
    return None

def curve_order(p,a,b):
    # Legendre sum
    t=p+1
    e=(p-1)//2
    for x in range(p):
        f=(x*x%p*x + a*x + b)%p
        t += 0 if f==0 else (1 if pow(f,e,p)==1 else -1)
    return t

def sqrt_mod(f,p):
    # Tonelli-Shanks
    if f==0: return 0
    q=p-1; s=0
    while q%2==0: q//=2; s+=1
    if s==1: return pow(f,(p+1)//4,p)
    z=2
    while pow(z,(p-1)//2,p)!=p-1: z+=1
    m=s; c=pow(z,q,p); tt=pow(f,q,p); r=pow(f,(q+1)//2,p)
    while tt!=1:
        i=1; t2=tt*tt%p
        while t2!=1: t2=t2*t2%p; i+=1
        bb=pow(c,1<<(m-i-1),p)
        m=i; c=bb*bb%p; tt=tt*c%p; r=r*bb%p
    return r

def ec_add(P,Q,a,p):
    if P is None: return Q
    if Q is None: return P
    x1,y1=P; x2,y2=Q
    if x1==x2:
        if (y1+y2)%p==0: return None
        lam=(3*x1*x1+a)*pow(2*y1,-1,p)%p
    else:
        lam=(y2-y1)*pow(x2-x1,-1,p)%p
    x3=(lam*lam-x1-x2)%p
    return (x3,(lam*(x1-x3)-y1)%p)

def ec_mul(k,P,a,p):
    R=None; Q=P
    while k:
        if k&1: R=ec_add(R,Q,a,p)
        Q=ec_add(Q,Q,a,p); k>>=1
    return R

def bsgs(P,R,a,p,r):
    m=math.isqrt(r)+1
    table={}
    cur=None
    for j in range(m):
        table.setdefault(cur,j)
        cur=ec_add(cur,P,a,p)
    step=ec_mul(m,P,a,p)
    neg=(step[0],(-step[1])%p) if step is not None else None
    gamma=R
    for i in range(m+1):
        if gamma in table:
            d=i*m+table[gamma]
            if d<r: return d
        if gamma is None: break
        gamma=ec_add(gamma,neg,a,p)
    raise ValueError('dlog not found')

def gen_curves_for_bit(bits, n_per_family=10, seed=1114):
    rng=random.Random(seed+bits)
    p=next_prime_below(1<<bits, 1)
    print('bits',bits,'p',p,'p%3',p%3,flush=True)
    out=[]
    # general family
    trials=0
    while sum(1 for c in out if c['family']=='general')<n_per_family:
        a=rng.randrange(1,p); b=rng.randrange(1,p); trials+=1
        N=curve_order(p,a,b)
        if is_prime(N):
            out.append({'family':'general','bits':bits,'p':p,'a':a,'b':b,'r':N})
            print('general',len(out), 'a',a,'b',b,'r',N,'trials',trials,flush=True)
    # j=0 family
    trials=0
    while sum(1 for c in out if c['family']=='j0')<n_per_family:
        b=rng.randrange(1,p); trials+=1
        N=curve_order(p,0,b)
        if is_prime(N):
            out.append({'family':'j0','bits':bits,'p':p,'a':0,'b':b,'r':N})
            print('j0',len(out),'b',b,'r',N,'trials',trials,flush=True)
    return out

if __name__=='__main__':
    import json
    o=gen_curves_for_bit(12,2)
    print(json.dumps(o)[:500])
