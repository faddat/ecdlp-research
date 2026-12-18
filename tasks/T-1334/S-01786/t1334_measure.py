#!/usr/bin/env python3
"""T-1334: multiplicative-subgroup x-coordinate factor bases vs random controls.
Pure-stdlib measurement code: exact integer additive energy / S3 counts via big-int
convolution; Fourier peak/L2 via an in-file Bluestein FFT. Deterministic seeds.
"""
import json,math,cmath,random,time,sys,array
from collections import Counter

# ---------- elliptic curve ----------
def add(P,Q,a,p):
    if P is None:return Q
    if Q is None:return P
    x1,y1=P;x2,y2=Q
    if (x1-x2)%p==0:
        if (y1+y2)%p==0:return None
        lam=(3*x1*x1+a)*pow(2*y1%p,-1,p)%p
    else:lam=(y2-y1)*pow((x2-x1)%p,-1,p)%p
    x3=(lam*lam-x1-x2)%p;return x3,(lam*(x1-x3)-y1)%p

def mul(k,P,a,p):
    R=None
    while k:
        if k&1:R=add(R,P,a,p)
        P=add(P,P,a,p);k>>=1
    return R

def is_prime(n):
    if n<2:return False
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n%q==0:return n==q
    d=n-1;s=0
    while d%2==0:d//=2;s+=1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        if a>=n:continue
        x=pow(a,d,n)
        if x in (1,n-1):continue
        for _ in range(s-1):
            x=x*x%n
            if x==n-1:break
        else:return False
    return True

def factor_unique(n):
    out=[];q=2
    while q*q<=n:
        if n%q==0:
            out.append(q)
            while n%q==0:n//=q
        q+=1 if q==2 else 2
    if n>1:out.append(n)
    return out

def primitive_root(p):
    n=p-1;fs=factor_unique(n)
    for g in range(2,p):
        if all(pow(g,n//q,p)!=1 for q in fs):return g
    raise Exception('no primitive root')

# ---------- FFT (Bluestein for odd prime length) ----------
def _pre_tw(n,invert=False):
    out=[];length=2
    while length<=n:
        ang=(2*math.pi/length)*(1 if invert else -1)
        z=complex(math.cos(ang),math.sin(ang));arr=[];w=1
        for _ in range(length//2):arr.append(w);w*=z
        out.append(arr);length<<=1
    return out

def _fft(a,twiddles,invert=False):
    n=len(a);j=0
    for i in range(1,n):
        bit=n>>1
        while j&bit:j^=bit;bit>>=1
        j^=bit
        if i<j:a[i],a[j]=a[j],a[i]
    length=2;st=0
    while length<=n:
        half=length>>1;tw=twiddles[st]
        for i in range(0,n,length):
            for j in range(half):
                u=a[i+j];v=a[i+j+half]*tw[j]
                a[i+j]=u+v;a[i+j+half]=u-v
        length<<=1;st+=1
    if invert:
        inv=1.0/n
        for i in range(n):a[i]*=inv

class Bluestein:
    def __init__(self,n):
        self.n=n;L=1
        while L<2*n-1:L<<=1
        self.L=L;self.twF=_pre_tw(L);self.twI=[[z.conjugate() for z in st] for st in self.twF]
        B=[0j]*L
        for j in range(-n+1,n):
            ang=math.pi*((j*j)%(2*n))/n
            B[j+n-1]=complex(math.cos(ang),math.sin(ang))
        _fft(B,self.twF)
        self.B=B
        self.c=[complex(math.cos(-math.pi*((j*j)%(2*n))/n),math.sin(-math.pi*((j*j)%(2*n))/n)) for j in range(n)]
    def transform(self,S):
        n=self.n;L=self.L;c=self.c
        A=[0j]*L
        for j in S:A[j]=c[j]
        _fft(A,self.twF)
        B=self.B
        for i in range(L):A[i]*=B[i]
        _fft(A,self.twI,invert=True)
        return [A[k+n-1]*c[k] for k in range(n)]

# ---------- exact convolution on Z_r ----------
def conv_exact(S,r):
    """Return c[p]=#ordered pairs in S^2 summing to p, q[p]=#ordered triples.
    Uses 4-byte packed integer coefficients; all coefficients < 2^32 here."""
    N=len(S)
    if sys.byteorder!='little':raise RuntimeError('little endian expected')
    buf=bytearray(4*r)
    for s in S:buf[4*s]=1
    A=int.from_bytes(buf,'little')
    P=A*A
    ar=array.array('I');ar.frombytes(P.to_bytes(4*(2*r-1),'little'))
    c=[ar[i]+(ar[i+r] if i+r<2*r-1 else 0) for i in range(r)]
    assert sum(c)==N*N
    E=sum(v*v for v in c)
    C=array.array('I',c).tobytes()
    Q=int.from_bytes(C,'little')*A
    qa=array.array('I');qa.frombytes(Q.to_bytes(4*(2*r-1),'little'))
    q=[qa[i]+(qa[i+r] if i+r<2*r-1 else 0) for i in range(r)]
    assert sum(q)==N*N*N
    return c,q,E

def stats(S,r,blue):
    N=len(S)
    c,q,E=conv_exact(S,r)
    F=blue.transform(set(S))
    assert abs(F[0].real-N)<1e-5 and abs(F[0].imag)<1e-5
    mags=[abs(F[t]) for t in range(1,r)]
    mint=1+max(range(r-1),key=lambda i:mags[i])
    minf=mags[mint-1]
    l2sq=sum(x*x for x in mags)
    pars=abs(l2sq-N*(r-N))/(N*(r-N))
    assert pars<1e-7,pars
    # FFT fourth-moment check against exact E: sum |F|^4 / r = E
    e_fft=sum(abs(z)**4 for z in F)/r
    e_rel=abs(e_fft-E)/E
    assert e_rel<1e-6,(E,e_fft,e_rel)
    s3max=max(q);s3min=min(q);cov=sum(1 for x in q if x>0)
    mean=N**3/r
    return {'N':N,'E':E,'eta':(E-3*N*N+3*N)/(N**4/r),
      'E_over_random':E*r/N**4,'M_inf':minf,'M_inf_arg':mint,
      'M_inf_norm':minf/math.sqrt(2*N*(1-N/r)*math.log((r-1)/2)),
      'L2_sq':N*(r-N),'parseval_rel_err':pars,'fft4_vs_E_rel_err':e_rel,
      's3_max':s3max,'s3_min':s3min,'s3_ratio':s3max*r/(N**3),
      's3_coverage':cov,'s3_coverage_frac':cov/r,
      's3_L2_sq':sum((x-mean)**2 for x in q)}

# ---------- data-generation ----------
def make_logs(c,lam_needed=True):
    p=c['p'];a=c['a'];r=c['r'];P=tuple(c['P']);M=c['M']
    g=primitive_root(p);n=p-1
    h=pow(g,n//M,p);Hs={pow(h,k,p) for k in range(M)}
    zeta=pow(g,n//3,p) if c['j0'] else None
    S=[];R=None;lam=None
    for k in range(1,r):
        R=add(R,P,a,p)
        if R[0] in Hs:S.append(k)
        if c['j0'] and R==(zeta*P[0]%p,P[1]):lam=k
    Ss=set(S);assert all((r-s)%r in Ss for s in S)
    if c['j0']:
        assert lam is not None and lam!=1 and pow(lam,3,r)==1
        assert all((lam*s)%r in Ss for s in S) and all((lam*lam*s)%r in Ss for s in S)
    return {'g':g,'h':h,'S':S,'N':len(S),'lam':lam}

def make_orbits(lam,r):
    seen=set();orbs=[]
    for x in range(1,r):
        if x in seen:continue
        o=tuple(sorted({x*pow(lam,i,r)%r for i in range(3)}|{(-x*pow(lam,i,r))%r for i in range(3)}))
        if len(o)!=6:raise AssertionError(('orbit',len(o),x))
        orbs.append(o);seen.update(o)
    assert len(orbs)==(r-1)//6
    return orbs

def make_control(kind,r,N,lam,orbs,rng):
    if kind=='plain':return sorted(rng.sample(range(1,r),N))
    if kind=='G2':
        half=rng.sample(range(1,(r-1)//2+1),N//2)
        return sorted([x for a in half for x in (a,r-a)])
    if kind=='G6':
        ch=rng.sample(orbs,N//6);return sorted(x for o in ch for x in o)
    raise ValueError(kind)

def main():
    t0=time.time()
    curves=json.load(open('t1334_curves.json')); out={'curves':[],'grid':{'bits':[10,11,12,13,14,16]}}
    for ci,c in enumerate(curves):
        p=c['p'];a=c['a'];b=c['b'];r=c['r'];P=tuple(c['P']);M=c['M']
        assert is_prime(p) and is_prime(r) and p%3==1
        assert (4*pow(a,3,p)+27*b*b)%p!=0
        assert (P[1]*P[1]-P[0]**3-a*P[0]-b)%p==0
        assert mul(r,P,a,p) is None
        assert abs(p+1-r)<=2*math.isqrt(p)+2 and 4*math.isqrt(p)+2<r
        assert (p-1)%M==0 and c['j0'] in (True,False)
        if c['j0']:assert M%3==0
        L=make_logs(c);S=L['S'];N=len(S);lam=L['lam']
        assert N%2==0
        if c['j0']:assert N%6==0 and 3%3==0 and M%3==0
        blue=Bluestein(r)
        rec={'bits':c['bits'],'j0':c['j0'],'p':p,'a':a,'b':b,'r':r,'M':M,'N':N,'lam':lam,
             'g':L['g'],'h':L['h'],'S':S,'F':stats(S,r,blue),'controls':[]}
        rng=random.Random(0x13340000+97*c['bits']+(1 if c['j0'] else 0))
        if c['j0']:
            specs=[('G6',24),('G2',4),('plain',2)];orbs=make_orbits(lam,r)
        else:
            specs=[('G2',24),('plain',6)];orbs=None
        for kind,num in specs:
            for i in range(num):
                seed=rng.randrange(1,2**31)
                rr=random.Random(seed);C=make_control(kind,r,N,lam,orbs,rr)
                st=stats(C,r,blue);st['kind']=kind;st['seed']=seed
                rec['controls'].append(st)
        out['curves'].append(rec)
        print('curve',c['bits'],c['j0'],'N',N,'Feta',round(rec['F']['eta'],3),'elapsed',round(time.time()-t0,1),flush=True)
    json.dump(out,open('t1334_results.json','w'),separators=(',',':'))
    print('WROTE',len(out['curves']),'curves',sum(len(c['controls']) for c in out['curves']),'controls',round(time.time()-t0,1),'s')
if __name__=='__main__':main()
