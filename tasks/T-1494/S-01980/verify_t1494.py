# Stdlib-only verifier for T-1494. Rebuilds every curve and the data (x(nP), n mod p) for n=1..(r-1)/2, then
#  (a) recomputes A(t) = max agreement of a polynomial with at most t nonzero coefficients (exponents 0..p-2) EXACTLY in Python for the
#      eight curves with p<=19 (all t up to h), and for t<=2 on the four larger curves,
#  (b) checks every certificate (support + coefficients) reported by the C search reproduces the claimed agreement,
#  (c) checks that each curve is a prime-order curve with the stated j=0 / j!=0 type.
import json, itertools, os, time
os.chdir(os.path.dirname(os.path.abspath(__file__)))
t0=time.time(); R=json.load(open("results.json"))
def is_prime(n): return n>1 and all(n%q for q in range(2,int(n**.5)+1))
def add(P,Q,a,p):
    if P is None: return Q
    if Q is None: return P
    if P[0]==Q[0]:
        if (P[1]+Q[1])%p==0: return None
        l=(3*P[0]*P[0]+a)*pow(2*P[1],-1,p)%p
    else: l=(Q[1]-P[1])*pow(Q[0]-P[0],-1,p)%p
    x=(l*l-P[0]-Q[0])%p; return (x,(l*(P[0]-x)-P[1])%p)
def data(j):
    p,a,b,r=j['p'],j['a'],j['b'],j['r']
    pts=[(x,y) for x in range(p) for y in range(p) if (y*y-(x**3+a*x+b))%p==0]
    assert 1+len(pts)==r and is_prime(r) and (4*a**3+27*b*b)%p!=0 and (a==0)==(j['kind']=="j0")
    for P in pts:                       # r prime: any point has order r
        Rr=None
        for n in range(1,r+1): Rr=add(Rr,P,a,p)
        assert Rr is None; break
    Rr=None; xs=[]
    for n in range(1,(r-1)//2+1): Rr=add(Rr,P,a,p); xs.append((Rr[0],n%p))
    assert len({x for x,_ in xs})==len(xs)==j['h']
    return xs
def Amax(p,xs,t):
    h=len(xs); E=p-1; PW=[[pow(x,s,p) for s in range(E)] for x,_ in xs]; G=[g for _,g in xs]; best=0
    for S in itertools.combinations(range(E),t):
        for Rw in itertools.combinations(range(h),t):
            M=[[PW[i][s] for s in S]+[G[i]] for i in Rw]; ok=True
            for c in range(t):
                piv=next((r for r in range(c,t) if M[r][c]),None)
                if piv is None: ok=False;break
                M[c],M[piv]=M[piv],M[c]; iv=pow(M[c][c],-1,p); M[c]=[v*iv%p for v in M[c]]
                for r in range(t):
                    if r!=c and M[r][c]:
                        f=M[r][c]; M[r]=[(v-f*w)%p for v,w in zip(M[r],M[c])]
            if not ok: continue
            co=[M[i][t] for i in range(t)]
            ag=sum(1 for i in range(h) if sum(co[k]*PW[i][S[k]] for k in range(t))%p==G[i])
            if ag>best: best=ag
    return best
def agree(p,xs,cert):
    return sum(1 for x,g in xs if sum(c*pow(x,s,p) for s,c in cert)%p==g)
out={"ok":True,"curves":0,"exact_all_t":0,"certificates":0}
for key,v in R.items():
    j=v['job']; xs=data(j); p=j['p']; h=j['h']; out["curves"]+=1
    prev=0; Cmax={}
    for t,A,cert in v['rows']:
        Cmax[t]=max(prev,A); prev=Cmax[t]
        if cert:
            assert len(cert)==t and len({s for s,_ in cert})==t and all(0<=s<p-1 and 0<c<p or c==0 for s,c in cert)
            assert agree(p,xs,cert)==A,(key,t); out["certificates"]+=1
    full=(p<=19)
    top=h if full else 2
    pv=0
    for t in range(1,top+1):
        a=max(pv,Amax(p,xs,t)); pv=a
        assert a==Cmax[t],(key,t,a,Cmax[t])
    out["exact_all_t"]+=1 if full else 0
    assert max(Cmax)>=(h if full else 4)-0 or Cmax[max(Cmax)]==h
out["seconds"]=round(time.time()-t0,1); print(json.dumps(out))
