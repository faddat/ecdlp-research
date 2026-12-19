#!/usr/bin/env python3
"""T-1857 verifier: certifies the curves, checks every solve [k]P==Q, fits adds = beta0_A + kappa_{A,w} * w * 2^DB per automorphism order A and walker count w, with curve-cluster bootstrap CIs."""
import os,zlib,base64,json,math,random
here=os.path.dirname(os.path.abspath(__file__))
txt=zlib.decompress(base64.b64decode(open(os.path.join(here,'data.b64')).read())).decode().split('\n')
def add(P,Q,p):
    if P is None: return Q
    if Q is None: return P
    if P[0]==Q[0]:
        if (P[1]+Q[1])%p==0: return None
        l=3*P[0]*P[0]*pow(2*P[1],-1,p)%p
    else: l=(Q[1]-P[1])*pow(Q[0]-P[0],-1,p)%p
    x=(l*l-P[0]-Q[0])%p; return (x,(l*(P[0]-x)-P[1])%p)
def mul(k,P,p):
    R=None
    while k:
        if k&1: R=add(R,P,p)
        P=add(P,P,p); k>>=1
    return R
def isprime(n):
    if n<2: return False
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n%q==0: return n==q
    d=n-1;s=0
    while d%2==0: d//=2;s+=1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x=pow(a,d,n)
        if x in (1,n-1): continue
        for _ in range(s-1):
            x=x*x%n
            if x==n-1: break
        else: return False
    return True
inst={40:{},44:{}};rows=[];sec=None
for ln in txt:
    if not ln: continue
    if ln[0]=='@': sec=ln[1:].split(); continue
    t=[int(x) for x in ln.split()]
    if sec[0]=='inst': inst[int(sec[1])][t[0]]=t
    else: rows.append((int(sec[1]),int(sec[2]),int(sec[3]),int(sec[4]),t))
cert={}
for bits in inst:
    for idx,f in inst[bits].items():
        _,p,b,r,px,py,qx,qy,beta,lam,seed=f
        if (p,b) not in cert:
            assert isprime(p) and p%12==7 and isprime(r) and abs(p+1-r)<=2*math.isqrt(p)+2
            assert (py*py-px**3-b)%p==0 and mul(r,(px,py),p) is None
            assert pow(beta,3,p)==1 and beta!=1 and pow(lam,3,r)==1 and lam!=1
            assert mul(lam,(px,py),p) in ((beta*px%p,py),(beta*beta%p*px%p,py))
            cert[(p,b)]=len(cert)
        assert (qy*qy-qx**3-b)%p==0
AOF={0:1,2:2,1:6}
cell={};ver=0;unsolved=0;seen=set()
for bits,var,w,DB,f in rows:
    idx,_,J,esc,DBr,r,adds,escs,rs,dps,badc,secs,found=f[:13]
    assert J==256 and esc==2 and DBr==DB
    key=(bits,var,w,DB,idx)
    assert key not in seen; seen.add(key)
    _,p,b,rr,px,py,qx,qy,beta,lam,seed=inst[bits][idx]
    assert rr==r
    cens=1 if found<0 else 0
    if cens: unsolved+=1
    else:
        assert mul(found,(px,py),p)==(qx,qy); ver+=1
    cell.setdefault((bits,AOF[var],w,DB),[]).append(dict(cu=cert[(p,b)],adds=adds,r=r,idx=idx,cens=cens))   # censored runs enter at their cap (lower bound)
rnd=random.Random(1857)
def mean(rs): return sum(z['adds'] for z in rs)/len(rs)
def lsq(xs,ys):
    n=len(xs); mx=sum(xs)/n; my=sum(ys)/n; sxx=sum((x-mx)**2 for x in xs)
    return my-sum((x-mx)*(y-my) for x,y in zip(xs,ys))/sxx*mx, sum((x-mx)*(y-my) for x,y in zip(xs,ys))/sxx
def fit(cm,bits,A,wfit=(16,64)):
    # intercept and kappa for w in wfit from the joint LS; kappa for the other w from the through-origin LS of (cell mean - beta0) on w*2^DB
    b0,ks=fit_joint(cm,bits,A,wfit)
    for w in sorted({w for (b,a,ww,d) in cm if b==bits and a==A for w in (ww,)}):
        if w in wfit: continue
        xs=[w*2.0**d for (b,a_,ww,d) in sorted(cm) if b==bits and a_==A and ww==w]; ys=[cm[(bits,A,w,d)]-b0 for (b,a_,ww,d) in sorted(cm) if b==bits and a_==A and ww==w]
        ks[w]=sum(x*y for x,y in zip(xs,ys))/sum(x*x for x in xs)
    return b0,ks
def fit_joint(cm,bits,A,wfit):
    # joint fit over w for this A: adds = beta0 + kappa_w * w*2^DB (one intercept, one slope per w), by alternating exact LS (small problem): solve normal equations
    ws=sorted(wfit)
    cells=[(w,d,cm[(bits,A,w,d)]) for (b,a,w,d) in sorted(cm) if b==bits and a==A and w in wfit]
    # unknowns: beta0, kappa_w (len(ws)); design matrix rows
    k=1+len(ws); M=[[0.0]*k for _ in range(k)]; v=[0.0]*k
    for w,d,y in cells:
        row=[0.0]*k; row[0]=1.0; row[1+ws.index(w)]=w*2.0**d
        for i in range(k):
            v[i]+=row[i]*y
            for j in range(k): M[i][j]+=row[i]*row[j]
    # gaussian elimination
    n=k; Aug=[M[i][:]+[v[i]] for i in range(n)]
    for i in range(n):
        piv=max(range(i,n),key=lambda r_:abs(Aug[r_][i])); Aug[i],Aug[piv]=Aug[piv],Aug[i]
        for r_ in range(i+1,n):
            f_=Aug[r_][i]/Aug[i][i]
            for c in range(i,n+1): Aug[r_][c]-=f_*Aug[i][c]
    x=[0.0]*n
    for i in range(n-1,-1,-1): x[i]=(Aug[i][n]-sum(Aug[i][j]*x[j] for j in range(i+1,n)))/Aug[i][i]
    return x[0],dict(zip(ws,x[1:]))
def means_of(sel): return {k:mean(v) for k,v in sel.items()}
def resample(bits):
    cs=sorted({z['cu'] for k,v in cell.items() if k[0]==bits for z in v})
    pick=[rnd.choice(cs) for _ in cs]; sel={}
    for k,v in cell.items():
        if k[0]!=bits: continue
        d={}
        for z in v: d.setdefault(z['cu'],[]).append(z)
        sel[k]=[z for c in pick for z in d.get(c,[])]
    return sel
print('verified',ver,'unsolved',unsolved,'curves',len(cert))
out={}
for bits in (40,44):
    if not any(k[0]==bits for k in cell): continue
    sq=2.0**(bits/2)
    bs=[]
    for _ in range(1000):
        sel=resample(bits); cm=means_of(sel); r={}
        for A in (1,2,6):
            b0,ks=fit(cm,bits,A); r[A]=(b0,ks)
        bs.append(r)
    cm=means_of({k:v for k,v in cell.items() if k[0]==bits})
    print('--- %d bits: adds/solve cell means (rows: A, w; columns: DB ascending), theta = w*2^DB/sqrt(r)'%bits)
    for A in (1,2,6):
        for w in (4,16,64):
            dbs=sorted(d for (b,a,ww,d) in cm if b==bits and a==A and ww==w)
            print('  A=%d w=%2d'%(A,w),' '.join('DB%d:%.3fM(th %.2f)%s'%(d,cm[(bits,A,w,d)]/1e6,w*2.0**d/sq,('[cens %d/%d]'%(sum(z['cens'] for z in cell[(bits,A,w,d)]),len(cell[(bits,A,w,d)])) if any(z['cens'] for z in cell[(bits,A,w,d)]) else '')) for d in dbs))
    print('fit adds = beta0_A + kappa_{A,w}*w*2^DB:  beta0/sqrt(r) [CI] and kappa [CI] (intercept and kappa for w=16,64 from the joint fit; kappa for w=4 from the through-origin fit with that intercept; w=4 cells with censoring are lower bounds; kappa=1 means the end-game term is exactly w*2^DB additions)')
    for A in (1,2,6):
        b0,ks=fit(cm,bits,A)
        lo=sorted(b[A][0] for b in bs); line='  A=%d beta0/sqrt(r)=%.3f [%.3f,%.3f] (sqrt(pi/2A)=%.3f)'%(A,b0/sq,lo[25]/sq,lo[974]/sq,math.sqrt(math.pi/(2*A)))
        for w in sorted(ks):
            v=sorted(b[A][1][w] for b in bs); line+=' | w=%d kappa=%.3f [%.3f,%.3f]'%(w,ks[w],v[25],v[974]); out['%d_A%d_w%d'%(bits,A,w)]=round(ks[w],3)
        print(line)
    print('A-dependence of kappa (same w): kappa(A)-kappa(A=2) [CI]')
    for w in (4,16,64):
        for A in (1,6):
            d=sorted(b[A][1][w]-b[2][1][w] for b in bs)
            print('  w=%d A=%d minus A=2: %.3f [%.3f,%.3f]'%(w,A,fit(cm,bits,A)[1][w]-fit(cm,bits,2)[1][w],d[25],d[974]))
print(json.dumps({'curves':len(cert),'verified':ver,'unsolved':unsolved,'cells':len(cell)},sort_keys=True))
