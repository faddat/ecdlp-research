#!/usr/bin/env python3
"""T-1731 verifier: certifies curves, checks every solve [k]P==Q, computes c0 = adds/(sqrt(1+x) sqrt(r)) per cell with curve-cluster bootstrap, the point-functional constant, and the 48 vs 44-bit comparison."""
import os,zlib,base64,json,math,random
here=os.path.dirname(os.path.abspath(__file__))
txt=zlib.decompress(base64.b64decode(open(os.path.join(here,'data.b64')).read())).decode().split('\n')
def add(P,Q,a,p):
    if P is None: return Q
    if Q is None: return P
    if P[0]==Q[0]:
        if (P[1]+Q[1])%p==0: return None
        l=(3*P[0]*P[0]+a)*pow(2*P[1],-1,p)%p
    else: l=(Q[1]-P[1])*pow(Q[0]-P[0],-1,p)%p
    x=(l*l-P[0]-Q[0])%p; return (x,(l*(P[0]-x)-P[1])%p)
def mul(k,P,a,p):
    R=None
    while k:
        if k&1: R=add(R,P,a,p)
        P=add(P,P,a,p); k>>=1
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
inst={'48':{},'44':{}};rows=[];sec=None
for ln in txt:
    if not ln: continue
    if ln[0]=='@': sec=ln[1:].split(); continue
    t=ln.split()
    if sec[0].startswith('inst'): inst[sec[0][4:]][int(t[0])]=[int(x) for x in t]
    else: t[10]='0'; rows.append((sec[1],sec[2],[int(x) for x in t]))
cert={};
for size in inst:
    for idx,f in inst[size].items():
        _,p,a,r,px,py,qx,qy,seed,b=f
        if (size,p,a,b) not in cert:
            assert isprime(p) and isprime(r) and any(abs(p+1-h*r)<=2*math.isqrt(p)+2 for h in range(1,8))
            assert (py*py-px**3-a*px-b)%p==0 and mul(r,(px,py),a,p) is None
            cert[(size,p,a,b)]=len(cert)
        assert (qy*qy-qx**3-a*qx-b)%p==0
cell={};ver=0;ncap=0;seen=set()
XG={8:(256,12),16:None}
for size,arm,f in rows:
    idx=f[0]; NJL,esc,DB=f[1],f[2],f[3]
    # 44-bit rows files are shared across DB: keep only rows whose DB matches the arm label
    if size=='44':
        want=int(arm[1:]); 
        if DB!=want: continue
        kind='R' if arm[0]=='R' else 'D'
        if (kind=='R' and esc!=0) or (kind=='D' and esc!=1): continue
    key=(size,arm,idx)
    if key in seen: continue
    seen.add(key)
    _,p,a,r,px,py,qx,qy,seed,b=inst[size][idx]
    assert f[4]==r
    k=f[11]
    if k<0: ncap+=1; continue
    assert mul(k,(px,py),a,p)==(qx,qy); ver+=1
    cell.setdefault((size,arm),[]).append(dict(cu=cert[(size,p,a,b)],adds=f[5],r=r,esc=f[6]))
XOF={'R8':8,'R16a':16,'R16b':16,'R32':32,'D8':8,'D16a':16,'D16b':16,'D32':32,'R10':2,'R12':8,'R14':32,'D10':2,'D12':8,'D14':32}
rnd=random.Random(1731)
def c0(rs,x): return sum(z['adds']/math.sqrt(z['r']) for z in rs)/len(rs)/math.sqrt(1+x)
def cpt(rs): return sum(z['adds']/math.sqrt(z['r']) for z in rs)/len(rs)
def bootvals(rs,fn,B=1000,raw=False):
    cs={}
    for z in rs: cs.setdefault(z['cu'],[]).append(z)
    ks=sorted(cs); out=[]
    for _ in range(B):
        out.append(fn([z for _ in ks for z in cs[rnd.choice(ks)]]))
    if not raw: out.sort()
    return out
S=math.sqrt(math.pi/4)
print('verified',ver,'cap-bound/unsolved',ncap,'curves',len(cert))
print('size arm x n c0=adds/(sqrt(1+x)sqrt r) [CI] | |c0-0.8862|')
res={}
for size in ('44','48'):
    for arm in sorted([a for (s,a) in cell if s==size and a[0]=='R'],key=lambda a:(XOF[a],a)):
        x=XOF[arm]; rs=cell[(size,arm)]
        v=c0(rs,x); bs=bootvals(rs,lambda s:c0(s,x))
        print(size,arm,x,len(rs),'%.3f [%.3f,%.3f] | %.3f'%(v,bs[25],bs[974],abs(v-S)))
        res[size+arm]=round(v,3)
for size in ('44','48'):
    arms=[ar for (sz,ar) in cell if sz==size and ar[0]=='R']
    allr=[dict(z,x=XOF[ar]) for ar in arms for z in cell[(size,ar)]]
    f=lambda s:sum(z['adds']/math.sqrt(z['r'])/math.sqrt(1+z['x']) for z in s)/len(s)
    bs=bootvals(allr,f); print('pooled c0 over the %d random-escape cells at %s bits: %.3f [%.3f,%.3f]  (sqrt(pi/4)=%.4f %s)'%(len(arms),size,f(allr),bs[25],bs[974],S,'inside CI' if bs[25]<=S<=bs[974] else 'outside CI'))
print('point-functional (index+1) constant adds/sqrt(r) [CI] (paired arm, same instances)')
for size in ('44','48'):
    for arm in sorted([a for (s,a) in cell if s==size and a[0]=='D'],key=lambda a:(XOF[a],a)):
        rs=cell[(size,arm)]; v=cpt(rs); bs=bootvals(rs,cpt)
        print(size,arm,XOF[arm],len(rs),'%.3f [%.3f,%.3f]'%(v,bs[25],bs[974]))
print('size trend at matched x (44 -> 48): c0 difference with independent cluster bootstrap')
for x44,x48,l44,l48 in ((8,8,'R12','R8'),(32,32,'R14','R32')):
    a=cell[('44',l44)]; b=cell[('48',l48)]
    ba=bootvals(a,lambda s:c0(s,x44),raw=True); bb=bootvals(b,lambda s:c0(s,x48),raw=True)
    d=[y-x for x,y in zip(ba,bb)]; d.sort()
    # distance to sqrt(pi/4)
    da=[abs(x-S) for x in ba]; db=[abs(y-S) for y in bb]; dd=sorted(y-x for x,y in zip(da,db))
    print('x=%d c0(48)-c0(44) = %.3f [%.3f,%.3f]; |c0-sqrt(pi/4)| change (48 minus 44) = %.3f [%.3f,%.3f]'%(x44,c0(b,x48)-c0(a,x44),d[25],d[974],abs(c0(b,x48)-S)-abs(c0(a,x44)-S),dd[25],dd[974]))
print(json.dumps({'curves':len(cert),'verified':ver,'unsolved':ncap,'cells':len(cell)},sort_keys=True))
