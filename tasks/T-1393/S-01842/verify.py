import json, math, random, statistics as st, sys, time
def isprime(n):
    if n<2: return False
    i=2
    while i*i<=n:
        if n%i==0: return False
        i+=1
    return True
def leg(v,p):
    v%=p
    return 0 if v==0 else (1 if pow(v,(p-1)//2,p)==1 else -1)
def order(p,A,B): return p+1+sum(leg(x**3+A*x+B,p) for x in range(p))
def sqrtp(v,p):
    v%=p
    if p%4==3: return pow(v,(p+1)//4,p)
    for y in range(p):
        if y*y%p==v: return y
def add(P,Q,A,p):
    if P is None: return Q
    if Q is None: return P
    if P[0]==Q[0]:
        if (P[1]+Q[1])%p==0: return None
        l=(3*P[0]**2+A)*pow(2*P[1],-1,p)%p
    else: l=(Q[1]-P[1])*pow(Q[0]-P[0],-1,p)%p
    x=(l*l-P[0]-Q[0])%p
    return (x,(l*(P[0]-x)-P[1])%p)
# curves: (kind,p,A,B,r,Px,Py); embedded from the experiment, re-certified here
CURVES=json.load(open("curves.json"))
def lam_of(r,S,cost):
    # mu_hat(xi)=(1/|S|) sum cos(2 pi xi s/r), xi=1..r-1 ; S = half set (negation closure implied)
    best=0.0; sq=0.0; a=[]
    h=len(S)
    for xi in range(1,r):
        v=sum(cost[(xi*s)%r] for s in S)/h
        a.append(abs(v)); sq+=v*v
    return max(a),sq,a
def tmix(a,eps=0.25):
    t=1
    while True:
        if sum(x**(2*t) for x in a)<=eps*eps: return t
        t+=1
t0=time.time(); rng=random.Random(11)
out={"curves":0,"cells":0,"parseval_ok":True}
ratios=[];tratios=[];cellsz=[]
for c in CURVES:
    kind,p,A,B,r,Px,Py=c
    assert isprime(p) and isprime(r) and (4*A**3+27*B*B)%p!=0
    if kind=="j0": assert A==0 and p%3==1
    assert order(p,A,B)==r and (Py*Py-Px**3-A*Px-B)%p==0
    out["curves"]+=1
    P=(Px,Py); tab={}; Q=P
    for k in range(1,r): tab[Q]=k; Q=add(Q,P,A,p)
    assert Q is None
    cost=[math.cos(2*math.pi*i/r) for i in range(r)]
    xs=[];
    for x in range(p):
        v=(x**3+A*x+B)%p
        if leg(v,p)==1: xs.append((x,sqrtp(v,p)))
    for k in (16,):
        half=k//2
        sm=[min(tab[xy],r-tab[xy]) for xy in xs[:half]]
        ls,sq,a=lam_of(r,sm,cost)
        out["parseval_ok"]&= abs(sq+1-r/(2*half))<1e-6*r
        cl=[];ct=[]
        for _ in range(30):
            S=rng.sample(range(1,(r-1)//2+1),half)
            l2,_,a2=lam_of(r,S,cost); cl.append(l2); ct.append(tmix(a2))
        ratios.append(ls/st.median(cl)); tratios.append(tmix(a)/st.median(ct)); out["cells"]+=1
out["median_lambda_ratio"]=round(st.median(ratios),3)
out["max_lambda_ratio"]=round(max(ratios),3)
out["cells_above_1.10"]=sum(x>1.10 for x in ratios)
out["median_tmix_ratio"]=round(st.median(tratios),3)
out["cells_tmix_slower_15pct"]=sum(x>1.15 for x in tratios)
# one-sided sign test that small-x lambda is larger: P(X>=pos), X~Bin(n,1/2)
n=len(ratios);pos=sum(x>1 for x in ratios)
out["sign_pos"]=pos;out["sign_p_larger"]=round(sum(math.comb(n,i) for i in range(pos,n+1))/2**n,3)
out["verdict"]="supports" if out["median_lambda_ratio"]<1.10 and out["sign_p_larger"]>=0.01 and out["median_tmix_ratio"]<1.15 else "refutes"
out["seconds"]=round(time.time()-t0,1)
print(json.dumps(out))
