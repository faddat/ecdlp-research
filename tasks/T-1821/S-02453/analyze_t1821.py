#!/usr/bin/env python3
"""T-1821 verifier: certifies curves, checks every solve [k]P==Q, recomputes lag-2 window statistics with cluster bootstrap over curves."""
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
    assert rr==r and var==1 and DB==8
    ok = found>=0 and mul(found,(px,py),p)==(qx,qy)
    nver+=ok
    lags=f[13:24]; dh=f[24:41]
    assert sum(dh)==lags[0]
    cells.setdefault((bits,J,esc),[]).append(dict(idx=idx,curve=idx//10,ok=ok,adds=adds,r=r,l2=lags[0],dh=dh,escs=escs,found=found))
rnd=random.Random(1821)
Ws=(1,2,3,4,6,8,12,16)
def stat(rs,J):
    ad=sum(x['adds'] for x in rs); l2=sum(x['l2'] for x in rs)
    out={'A_raw':ad/(J*l2)}
    for W in Ws:
        ch=sum(sum(x['dh'][:W]) for x in rs); fr=l2-ch
        rho=1/(6*J)
        out['chain%d'%W]=ch/l2
        out['A_f%d'%W]=ad/(J*fr)
        out['law%d'%W]=(fr/ad)/((1/(6*J))*(1-rho)**(W-1))
    out['adds_per_sqrt_r_over_A']=sum(x['adds']/math.sqrt(x['r']/6) for x in rs)/len(rs)
    return out
def boot(rs,J,B=1000):
    cs={}
    for x in rs: cs.setdefault(x['curve'],[]).append(x)
    ks=sorted(cs); bs=[]
    for _ in range(B):
        samp=[x for _ in ks for x in cs[rnd.choice(ks)]]
        bs.append(stat(samp,J))
    return bs
res={}
print('cell bits J esc  n solved | A_raw  [CI] | A_fresh1 | A_fresh16 | chained fraction W=1,2,4,16 | law ratio W=1,4,16 [CI] | adds/sqrt(r/6)')
for (bits,J,esc),rs in sorted(cells.items()):
    s=stat(rs,J); bs=boot(rs,J)
    def ci(k): v=sorted(b[k] for b in bs); return v[25],v[974]
    line='%d %3d %d  %d %d | %.3f [%.3f,%.3f] | %.3f | %.3f | %.4f %.4f %.4f %.4f | %.3f [%.3f,%.3f] %.3f [%.3f,%.3f] %.3f [%.3f,%.3f] | %.3f'%(
        bits,J,esc,len(rs),sum(x['ok'] for x in rs),s['A_raw'],*ci('A_raw'),s['A_f1'],s['A_f16'],s['chain1'],s['chain2'],s['chain4'],s['chain16'],
        s['law1'],*ci('law1'),s['law4'],*ci('law4'),s['law16'],*ci('law16'),s['adds_per_sqrt_r_over_A'])
    print(line)
    res['%d_%d_%d'%(bits,J,esc)]=dict(n=len(rs),solved=sum(x['ok'] for x in rs),A_raw=round(s['A_raw'],3),A_f1=round(s['A_f1'],3),A_f16=round(s['A_f16'],3),chain1=round(s['chain1'],4),chain16=round(s['chain16'],4),law1=round(s['law1'],3),law16=round(s['law16'],3))
# paired escape-rule ratio of mean adds
print('chained fraction (lag-2 events within W steps of previous escape / all lag-2 events), cluster bootstrap')
for (bits,J,esc),rs in sorted(cells.items()):
    s=stat(rs,J); bs=boot(rs,J)
    def ci(k): v=sorted(b[k] for b in bs); return v[25],v[974]
    print(bits,J,esc,' '.join('W=%d: %.4f [%.4f,%.4f]'%(W,s['chain%d'%W],*ci('chain%d'%W)) for W in (1,2,4,8,16)))
print('paired ratio adds(index+1)/adds(random), cluster bootstrap')
for bits in (44,48):
    for J in (64,256):
        a={x['idx']:x for x in cells[(bits,J,1)]}; b={x['idx']:x for x in cells[(bits,J,2)]}
        ids=sorted(set(a)&set(b))
        def rat(sel):
            return sum(b[i]['adds'] for i in sel)/sum(a[i]['adds'] for i in sel)
        cur={}
        for i in ids: cur.setdefault(i//10,[]).append(i)
        ks=sorted(cur); bs=sorted(rat([i for _ in ks for i in cur[rnd.choice(ks)]]) for _ in range(1000))
        print(bits,J,'n pairs',len(ids),'ratio %.3f [%.3f,%.3f]'%(rat(ids),bs[25],bs[974]))
print('curves certified',ncert,'solves verified',nver,'of',len(rows))
print('RESULT',json.dumps({'curves':ncert,'verified':nver,'rows':len(rows),'cells':len(cells)},sort_keys=True))
