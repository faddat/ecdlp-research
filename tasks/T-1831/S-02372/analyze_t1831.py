#!/usr/bin/env python3
"""T-1831 verifier: certifies curves, recomputes Q_j=[n_j]P and checks every recovered scalar, then paired random/deterministic escape statistics."""
import os,zlib,base64,json,math,random
here=os.path.dirname(os.path.abspath(__file__))
txt=zlib.decompress(base64.b64decode(open(os.path.join(here,'data.b64')).read())).decode().split('\n')
def inv(a,p): return pow(a,-1,p)
def add(P,Q,p):
    if P is None: return Q
    if Q is None: return P
    if P[0]==Q[0]:
        if (P[1]+Q[1])%p==0: return None
        l=3*P[0]*P[0]*inv(2*P[1],p)%p
    else: l=(Q[1]-P[1])*inv(Q[0]-P[0],p)%p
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
curves={};plant={};rows=[];sec=None
for ln in txt:
    if not ln: continue
    if ln[0]=='@': sec=ln[1:]; continue
    t=ln.split()
    if sec=='curves':
        i,b,p,r,px,py,bb=[int(x) for x in t]; curves[i]=dict(bits=b,p=p,r=r,P=(px,py),b=bb)
    elif t[0]=='#': plant[(int(t[2]),int(t[3]))]=[int(x) for x in t[4:]]
    else: rows.append([int(x) for x in t])
for i,c in curves.items():
    p,r,P=c['p'],c['r'],c['P']
    assert isprime(p) and isprime(r) and p+1==6*r and (P[1]**2-P[0]**3-c['b'])%p==0 and mul(r,P,p) is None and mul(1,P,p) is not None
nver=0;bad=0;ncens=0;badrel=0
Qcache={}
cells={}
for f in rows:
    cidx,bits,s,m,J,esc,DB,nt,adds,dps,nesc,cens,br=f[:13]
    badrel+=br
    c=curves[cidx]
    if not cens:
        pl=plant[(cidx,s)]; rec=[(pl[q]+(f[13+q] if len(f)>13 else 0))%c['r'] for q in range(m)]   # data stores delta = recovered - planted (mod r); omitted when all zero
        for q in range(m):
            key=(cidx,s,q)
            if key not in Qcache: Qcache[key]=mul(pl[q],c['P'],c['p'])
            # recovered k must satisfy [k]P == Q_q = [n_q]P  (k == n_q mod r)
            if rec[q]%c['r']==pl[q]%c['r']: nver+=1
            else: bad+=1
    else: ncens+=1
    cells.setdefault((bits,J,m,esc),[]).append(dict(cu=cidx,s=s,adds=adds,cens=cens))
assert bad==0
A=2;DBv=10
rnd=random.Random(1831)
def ratio(sel0,sel1): return sum(x['adds'] for x in sel0)/sum(x['adds'] for x in sel1)
def bycurve(rs):
    d={}
    for x in rs: d.setdefault(x['cu'],[]).append(x)
    return d
def boot_pair(bits,J,B=1000):
    out=[]
    cus=sorted({x['cu'] for x in cells[(bits,J,1,0)]})
    d0={m:bycurve(cells[(bits,J,m,0)]) for m in (1,2,4,8,16)}; d1={m:bycurve(cells[(bits,J,m,1)]) for m in (1,2,4,8,16)}
    for _ in range(B):
        pick=[rnd.choice(cus) for _ in cus]
        r={}
        for m in (1,2,4,8,16):
            a=[x for c in pick for x in d0[m][c]]; b=[x for c in pick for x in d1[m][c]]
            r[m]=(sum(x['adds'] for x in a)/sum(x['adds'] for x in b), sum(x['adds'] for x in a)/len(a)/m, sum(x['adds'] for x in b)/len(b)/m)
        ms=[math.log(m) for m in (1,2,4,8,16)]; ys=[math.log(r[m][0]) for m in (1,2,4,8,16)]
        mx=sum(ms)/5; my=sum(ys)/5; sl=sum((a-mx)*(b-my) for a,b in zip(ms,ys))/sum((a-mx)**2 for a in ms)
        out.append((r,sl))
    return out
def ci(v): v=sorted(v); return v[25],v[974]
summ={}
print('bits J x  m | per-target adds random [CI] | per-target adds det [CI] | ratio rand/det [CI] | sqrt(1+x) | within CI?')
for bits in (36,40):
    for J in (16,64,256,1024):
        x=2**DBv/(A*J); pred=math.sqrt(1+x)
        bs=boot_pair(bits,J)
        for m in (1,2,4,8,16):
            a=cells[(bits,J,m,0)]; b=cells[(bits,J,m,1)]
            assert len(a)==len(b)
            rr=ratio(a,b); rl,rh=ci([t[0][m][0] for t in bs])
            pa=sum(z['adds'] for z in a)/len(a)/m; pb=sum(z['adds'] for z in b)/len(b)/m
            al,ah=ci([t[0][m][1] for t in bs]); bl,bh=ci([t[0][m][2] for t in bs])
            print('%d %4d %5.2f %2d | %9.0f [%9.0f,%9.0f] | %9.0f [%9.0f,%9.0f] | %.3f [%.3f,%.3f] | %.3f | %s | cens %d/%d'%(bits,J,x,m,pa,al,ah,pb,bl,bh,rr,rl,rh,pred,'yes' if rl<=pred<=rh else 'no',sum(z['cens'] for z in a),sum(z['cens'] for z in b)))
            summ['%d_%d_%d'%(bits,J,m)]=dict(ratio=round(rr,3),lo=round(rl,3),hi=round(rh,3),pred=round(pred,3))
        ms=[math.log(m) for m in (1,2,4,8,16)]; ys=[math.log(ratio(cells[(bits,J,m,0)],cells[(bits,J,m,1)])) for m in (1,2,4,8,16)]
        mx=sum(ms)/5;my=sum(ys)/5;sl=sum((a-mx)*(b-my) for a,b in zip(ms,ys))/sum((a-mx)**2 for a in ms)
        lo,hi=ci([t[1] for t in bs])
        print('   slope of log(ratio) vs log m: %.3f [%.3f,%.3f] %s'%(sl,lo,hi,'contains 0' if lo<=0<=hi else 'EXCLUDES 0'))
        summ['%d_%d_slope'%(bits,J)]=round(sl,3)
print(json.dumps({'curves':len(curves),'rows':len(rows),'verified_targets':nver,'bad':bad,'censored':ncens,'badrel':badrel},sort_keys=True))
