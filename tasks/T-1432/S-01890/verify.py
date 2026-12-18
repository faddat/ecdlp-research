#!/usr/bin/env python3
"""Stdlib verifier for T-1432: DP density sweep. Recertifies curves, checks every solve, recomputes aggregates."""
import json, math, random, os
H = os.path.dirname(os.path.abspath(__file__))
W = 64
def isprime(n):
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
def add(P,Q,a,p):
    if P is None: return Q
    if Q is None: return P
    if P[0]==Q[0]:
        if (P[1]+Q[1])%p==0: return None
        l=(3*P[0]*P[0]+a)*pow(2*P[1],-1,p)%p
    else:
        l=(Q[1]-P[1])*pow(Q[0]-P[0],-1,p)%p
    x=(l*l-P[0]-Q[0])%p
    return (x,(l*(P[0]-x)-P[1])%p)
def mul(k,P,a,p):
    R=None
    while k:
        if k&1: R=add(R,P,a,p)
        P=add(P,P,a,p); k>>=1
    return R
curves={}
ncert=0
for b in (44,48):
    for i,c in enumerate(json.load(open(os.path.join(H,"curves%d.json"%b)))):
        p,a,bb,r,P=c["p"],c["a"],c["b"],c["r"],tuple(c["P"])
        ok=(isprime(p) and isprime(r) and (4*a**3+27*bb*bb)%p!=0 and a%p and bb%p
            and (P[1]**2-P[0]**3-a*P[0]-bb)%p==0 and abs(p+1-r)**2<=4*p and r>4*math.isqrt(p)+2
            and mul(r,P,a,p) is None and p.bit_length()==b)
        assert ok,(b,i)
        curves[(b,i)]=c; ncert+=1
D=json.load(open(os.path.join(H,"data.json")))
rows=D["rows"]
nver=0
for bits,d,ci,n,found,rd,rc,st,hc in rows:
    c=curves[(bits,ci)];p,a,P=c["p"],c["a"],tuple(c["P"])
    assert mul(found,P,a,p)==mul(n,P,a,p) and 0<n<c["r"] and rc<=rd and hc==1
    nver+=1
cells={}
for bits,d,ci,n,found,rd,rc,st,hc in rows:
    sq=math.sqrt(curves[(bits,ci)]["r"])
    cells.setdefault((bits,d),[]).append((rd*W/sq, rc*W/sq, (rd-rc)*W/(W*2**d), st/sq, st, ci))
def boot(v,seed,B=1000):
    rng=random.Random(seed);n=len(v);m=[]
    for _ in range(B):
        m.append(sum(v[int(rng.random()*n)] for _ in range(n))/n)
    m.sort();return m[int(.025*B)],m[int(.975*B)]
mean=lambda v:sum(v)/len(v)
out={"ok":True,"curves_certified":ncert,"solves_verified":nver,"min_instances_per_cell":min(len(v) for v in cells.values()),"cells":len(cells)}
res={}
for (bits,d),v in sorted(cells.items()):
    T=[x[0] for x in v];C=[x[1] for x in v];Wa=[x[2] for x in v];S=[x[4] for x in v]
    res[(bits,d)]=dict(T=mean(T),Tci=boot(T,bits*100+d),C=mean(C),Wa=mean(Wa),Waci=boot(Wa,bits*100+d+1),S=mean(S),Sci=boot(S,bits*100+d+2),sq=mean([curves[(bits,x[5])]["r"]**.5 for x in v]))
# fit: T*sqrt(r) = alpha*1.2533... free fit  y=t_detect/sqrt(r)  =  alpha + beta * (W 2^d/sqrt(r))   (per solve OLS)
fits={}
for bits in (44,48):
    X=[];Y=[]
    for (b,d),v in cells.items():
        if b!=bits: continue
        for x in v:
            sq=curves[(bits,x[5])]["r"]**.5
            X.append(W*2**d/sq);Y.append(x[0])
    n=len(X);mx=mean(X);my=mean(Y)
    sxx=sum((x-mx)**2 for x in X);beta=sum((x-mx)*(y-my) for x,y in zip(X,Y))/sxx;alpha=my-beta*mx
    ssr=sum((y-alpha-beta*x)**2 for x,y in zip(X,Y));sst=sum((y-my)**2 for y in Y)
    # fixed-alpha model alpha=sqrt(pi/2)
    A=math.sqrt(math.pi/2)
    b0=sum(x*(y-A) for x,y in zip(X,Y))/sum(x*x for x in X)
    # cell-mean residuals of the fixed-alpha model
    rs=[]
    for (b,d),r_ in res.items():
        if b==bits: rs.append(r_["T"]-(A+b0*W*2**d/r_["sq"]))
    # bootstrap beta by resampling solves
    rng=random.Random(bits);bs=[]
    for _ in range(300):
        idx=[int(rng.random()*n) for _ in range(n)];xs=[X[i] for i in idx];ys=[Y[i] for i in idx]
        m1=mean(xs);m2=mean(ys);bs.append(sum((x-m1)*(y-m2) for x,y in zip(xs,ys))/sum((x-m1)**2 for x in xs))
    bs.sort()
    fits[bits]=dict(alpha=alpha,beta=beta,r2=1-ssr/sst,beta_lo=bs[7],beta_hi=bs[292],b0=b0,maxres=max(abs(x) for x in rs),rmsres=(mean([x*x for x in rs]))**.5)
    sq=mean([res[k]["sq"] for k in res if k[0]==bits])
    ds=sorted(k[1] for k in res if k[0]==bits)
    for c in (0,16,256):
        best=min(ds,key=lambda d:res[(bits,d)]["T"]+c*res[(bits,d)]["S"]/res[(bits,d)]["sq"])
        out["b%d_emp_opt_d_c%d"%(bits,c)]=best
        if c: out["b%d_model_opt_d_c%d"%(bits,c)]=round(.5*math.log2(c*A*sq/(b0*W)),1) if False else round(.5*math.log2(c*A*sq/(b0*W)),1)
    out["b%d_log2_sqrt_r"%bits]=round(math.log2(sq),2)
    out["b%d_alpha"%bits]=round(alpha,2);out["b%d_beta"%bits]=round(beta,2);out["b%d_beta_ci_lo"%bits]=round(bs[7],2);out["b%d_beta_ci_hi"%bits]=round(bs[292],2)
    out["b%d_r2"%bits]=round(1-ssr/sst,2);out["b%d_beta_fixedalpha"%bits]=round(b0,2)
    out["b%d_rms_cellres"%bits]=round(fits[bits]["rmsres"],2)
    # stored vs A*sqrt(r)/2^d (global ratio) and wasted/(W 2^d)
    out["b%d_stored_ratio_d_min"%bits]=round(res[(bits,ds[0])]["S"]/(A*res[(bits,ds[0])]["sq"]/2**ds[0]),2)
    out["b%d_stored_ratio_d_max"%bits]=round(res[(bits,ds[-1])]["S"]/(A*res[(bits,ds[-1])]["sq"]/2**ds[-1]),2)
    out["b%d_wasted_over_W2d_d_min"%bits]=round(res[(bits,ds[0])]["Wa"],2)
    out["b%d_wasted_over_W2d_d_max"%bits]=round(res[(bits,ds[-1])]["Wa"],2)
    out["b%d_T_d_min"%bits]=round(res[(bits,ds[0])]["T"],2)
    out["b%d_T_d_max"%bits]=round(res[(bits,ds[-1])]["T"],2)
if os.environ.get("TABLE"):
    for k,v in sorted(res.items()):
        print(k,"T %.3f [%.3f,%.3f] Tcoll %.3f wasted/(W2^d) %.2f [%.2f,%.2f] stored %.0f [%.0f,%.0f]"%(v["T"],*v["Tci"],v["C"],v["Wa"],*v["Waci"],v["S"],*v["Sci"]))
    print(json.dumps({k:{a:round(b,4) for a,b in v.items()} for k,v in fits.items()}))
print(json.dumps(out,sort_keys=True,separators=(",",":")))
