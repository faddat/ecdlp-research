#!/usr/bin/env python3
import sys, os, math, glob, random, base64, zlib, json, statistics as st
def load():
    here=os.path.dirname(os.path.abspath(__file__))
    return zlib.decompress(base64.b64decode(open(os.path.join(here,'data.b64')).read())).decode()
def inv(a,p): return pow(a,-1,p)
def add(P,Q,p):
    if P is None: return Q
    if Q is None: return P
    x1,y1=P;x2,y2=Q
    if x1==x2:
        if (y1+y2)%p==0: return None
        l=3*x1*x1*inv(2*y1,p)%p
    else: l=(y2-y1)*inv(x2-x1,p)%p
    x3=(l*l-x1-x2)%p
    return (x3,(l*(x1-x3)-y1)%p)
def mul(k,P,p):
    R=None
    while k:
        if k&1:R=add(R,P,p)
        P=add(P,P,p);k>>=1
    return R
def isprime(n):
    if n<2:return False
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n%q==0:return n==q
    d=n-1;s=0
    while d%2==0:d//=2;s+=1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x=pow(a,d,n)
        if x in(1,n-1):continue
        for _ in range(s-1):
            x=x*x%n
            if x==n-1:break
        else:return False
    return True
def main():
    txt=load().split('\n')
    curves={};sec=None;rows=[];planted={}
    for ln in txt:
        if not ln:continue
        if ln.startswith('@'):sec=ln[1:].split();continue
        if sec and sec[0]=='curves':
            f=ln.split();curves[int(f[0])]=dict(bits=int(f[1]),p=int(f[2]),r=int(f[3]),P=(int(f[4]),int(f[5])))
        elif sec and sec[0]=='res':
            f=ln.split()
            if f[0]=='#':planted[(int(f[2]),int(f[3]),sec[1])]=[int(x) for x in f[4:]]
            else:rows.append((sec[1],f))
    # certify curves
    for c,d in curves.items():
        p,r=d['p'],d['r'];P=d['P']
        assert isprime(p) and isprime(r) and p+1==6*r and (P[1]**2-P[0]**3-1)%p==0
        assert mul(r,P,p) is None and P is not None
    # parse, verify
    data=[];bad=0;chk=0
    for tag,f in rows:
        cidx,bits,sess,m,DB,nt,adds,dps,usel,cen=[int(x) for x in f[:10]]
        rec=[int(x) for x in f[10:]]
        pl=planted[(cidx,sess,tag)]
        if not cen:
            assert len(rec)==m
            for j in range(m):
                chk+=1
                if rec[j]%curves[cidx]['r']!=pl[j]%curves[cidx]['r']:bad+=1
        data.append(dict(tag=tag,c=cidx,bits=bits,sess=sess,m=m,DB=DB,adds=adds,cen=cen))
    assert bad==0
    for d in data:
        r=curves[d['c']]['r'];m=d['m']
        d['ex']=(d['adds']/m)/math.sqrt(math.pi*r/(2*m))
    rnd=random.Random(1796)
    def boot(vals_by_c,f,B=2000):
        cs=sorted(vals_by_c);out=[]
        for _ in range(B):
            s=[v for _c in cs for v in vals_by_c[rnd.choice(cs)]]
            out.append(f(s))
        out.sort();return out[int(.025*B)],out[int(.975*B)]
    res={}
    print('checked targets',chk,'bad',bad,'sessions',len(set((d['tag'],d['c'],d['sess']) for d in data)))
    print('bits DB tmode  m  n  cens  mean[CI]  median')
    for bits in (30,34):
        for DB in (8,4,2):
            for tm in (0,1):
                for m in (1,2,4,8,16,32):
                    sel=[d for d in data if d['bits']==bits and d['DB']==DB and d['tag']==f'{DB}_{tm}' and d['m']==m]
                    if not sel:continue
                    byc={}
                    for d in sel:byc.setdefault(d['c'],[]).append(d['ex'])
                    mean=st.mean(d['ex'] for d in sel);med=st.median(d['ex'] for d in sel)
                    lo,hi=boot(byc,st.mean)
                    cen=sum(d['cen'] for d in sel)
                    print(bits,DB,tm,m,len(sel),cen,'%.3f [%.3f,%.3f] %.3f'%(mean,lo,hi,med))
                    res[f'{bits}_{DB}_{tm}_{m}']=dict(n=len(sel),cens=cen,mean=round(mean,3),lo=round(lo,3),hi=round(hi,3),median=round(med,3))
                # sqrt(m) slope of per-target-cost: log(adds) vs log(m)
                pts=[(math.log(d['m']),math.log(d['adds'])) for d in data if d['bits']==bits and d['DB']==DB and d['tag']==f'{DB}_{tm}']
                if pts:
                    mx=st.mean(a for a,b in pts);my=st.mean(b for a,b in pts)
                    sl=sum((a-mx)*(b-my) for a,b in pts)/sum((a-mx)**2 for a,b in pts)
                    print('  slope log(total adds) vs log m: %.3f (KS ideal 0.5)'%sl)
                    res[f'{bits}_{DB}_{tm}_slope']=round(sl,3)
    print(json.dumps({k:res[k] for k in res if k.endswith('_32') and k.split('_')[2]=='0'},sort_keys=True))
    print('RESULT',json.dumps({'checked':chk,'bad':bad,'m32_tm0':{k:v['mean'] for k,v in res.items() if k.endswith('_0_32')}},sort_keys=True))
main()
