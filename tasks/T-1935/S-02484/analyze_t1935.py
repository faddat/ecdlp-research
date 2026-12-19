#!/usr/bin/env python3
"""T-1935 verifier: certifies curves, checks every solve [k]P==Q, recomputes the paired neg/G6 fresh-entry ratio R_W(J) with cluster bootstrap over curves and scores three closed forms."""
import os,sys,zlib,base64,json,math,random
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
inst={};rows=[];sec=None
for ln in txt:
    if not ln: continue
    if ln[0]=='@': sec=ln[1:].split(); continue
    t=ln.split()
    if sec[0]=='rows': t[11]='0'
    f=[int(x) for x in t]
    if sec[0]=='inst': inst[(int(sec[1]),f[0])]=f
    else: rows.append((int(sec[1]),f))
# certify
certc=set();bad=0;ncert=0;nver=0
for (bits,idx),f in sorted(inst.items()):
    _,p,b,r,px,py,qx,qy,beta,lam,seed=f
    key=(bits,p,b)
    if key not in certc:
        certc.add(key)
        assert isprime(p) and p%12==7 and isprime(r) and abs(p+1-r)<=2*math.isqrt(p)+2
        P=(px,py); assert (py*py-px**3-b)%p==0 and mul(r,P,p) is None and P!=None
        assert pow(beta,3,p)==1 and beta!=1 and pow(lam,3,r)==1 and lam!=1
        L=mul(lam,P,p); assert L in ((beta*px%p,py),(beta*beta%p*px%p,py))
        ncert+=1
    assert (qy*qy-qx**3-b)%p==0
cells={}
for bits,f in rows:
    idx,var,J,esc,DB,r,adds,escs,rs,dps,badc,secs,found=f[:13]
    _,p,b,rr,px,py,qx,qy,*_=inst[(bits,idx)]
    assert rr==r and var in (1,2) and DB==10
    ok = found>=0 and mul(found,(px,py),p)==(qx,qy)
    nver+=ok
    lags=f[13:24]; dh=f[24:41]
    assert sum(dh)==lags[0]
    cells.setdefault((var,J,esc),[]).append(dict(idx=idx,curve=idx//10,ok=ok,adds=adds,r=r,l2=lags[0],dh=dh,escs=escs,found=found))

rnd=random.Random(1935)
Ws=(0,1,2,3,4,6)
def rate(rs,W):
    ad=sum(x['adds'] for x in rs); l2=sum(x['l2'] for x in rs); ch=sum(sum(x['dh'][:W]) for x in rs)
    return (l2-ch)/ad
def R(neg,g6,W): return rate(neg,W)/rate(g6,W)
FORMS={'F1_3(1-1/2J)^2':lambda J:3*(1-1/(2*J))**2,'F2_3(1-2.5/J)/(1-0.5/J)':lambda J:3*(1-2.5/J)/(1-0.5/J),'F3_3(1-1/2J)/(1-1/6J)':lambda J:3*(1-1/(2*J))/(1-1/(6*J))}
nver=sum(x['ok'] for rs in cells.values() for x in rs)
print('R_W(J) = rate(neg, lag-2 events with distance d>W since previous escape) / rate(G6, same), per addition; W=0 is the raw ratio; 44 bits, DB=10, 200 paired instances (20 curves) per cell; 95% cluster bootstrap over curves (1000)')
out={}
for esc in (1,2):
    for J in (32,512):
        neg=cells[(2,J,esc)]; g6=cells[(1,J,esc)]
        ids=sorted(set(x['idx'] for x in neg)&set(x['idx'] for x in g6)); assert len(ids)==200
        cur={}
        for x in neg: cur.setdefault(x['curve'],[[],[]])[0].append(x)
        for x in g6: cur.setdefault(x['curve'],[[],[]])[1].append(x)
        ks=sorted(cur)
        bs={W:[] for W in Ws}
        for _ in range(1000):
            samp=[cur[rnd.choice(ks)] for _ in ks]
            n=[x for c in samp for x in c[0]]; g=[x for c in samp for x in c[1]]
            for W in Ws: bs[W].append(R(n,g,W))
        line=[]
        for W in Ws:
            v=sorted(bs[W]); r0=R(neg,g6,W); line.append('W=%d: %.4f [%.4f,%.4f]'%(W,r0,v[25],v[974]))
            out['R_e%d_J%d_W%d'%(esc,J,W)]=round(r0,4)
        print('esc=%d J=%3d  %s | A_neg %.3f A_g6 %.3f'%(esc,J,' '.join(line),sum(x['adds'] for x in neg)/(J*sum(x['l2'] for x in neg)),sum(x['adds'] for x in g6)/(J*sum(x['l2'] for x in g6))))
        print('        forms at J=%d: '%J+'  '.join('%s=%.4f'%(k,f(J)) for k,f in FORMS.items()))
print('curves certified',ncert,'solves verified',nver,'of',len(rows))
last={'curves':ncert,'verified':nver,'rows':len(rows),'R32_e2_W1':out['R_e2_J32_W1'],'R32_e2_W2':out['R_e2_J32_W2'],'R32_e1_W2':out['R_e1_J32_W2'],'R512_e2_W2':out['R_e2_J512_W2']}
print(json.dumps(last,sort_keys=True))
