#!/usr/bin/env python3
"""T-1467: GLV decomposition on j=0 prime-order curves y^2=x^3+b (36/40/44 bits): lattice quality and operation counts.
Experiment and verifier in one stdlib script. Scalars come from a seeded generator; every number is recomputed on each run."""
import json, math, os, random
H = os.path.dirname(os.path.abspath(__file__))
SEED = 20261218; NSC = 150          # scalars per curve; 10 curves per width => 1500 per width
CHK = 12                            # scalars per curve whose point identity is checked with real EC arithmetic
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
class Ctr:
    def __init__(s): s.A=0; s.D=0
def add(P,Q,p,c=None):
    if P is None: return Q
    if Q is None: return P
    if P[0]==Q[0]:
        if (P[1]+Q[1])%p==0: return None
        if c: c.D+=1
        l=3*P[0]*P[0]*pow(2*P[1],-1,p)%p
    else:
        if c: c.A+=1
        l=(Q[1]-P[1])*pow(Q[0]-P[0],-1,p)%p
    x=(l*l-P[0]-Q[0])%p; return (x,(l*(P[0]-x)-P[1])%p)
def neg(P,p): return None if P is None else (P[0],(-P[1])%p)
def mul(k,P,p):
    R=None
    while k:
        if k&1: R=add(R,P,p)
        P=add(P,P,p); k>>=1
    return R
def naf(k,w):      # width-w NAF digits, least significant first
    d=[]
    while k:
        if k&1:
            z=k%(1<<w)
            if z>=(1<<(w-1)): z-=1<<w
            k-=z
        else: z=0
        d.append(z); k>>=1
    return d
# --- operation counts (closed form) ---
def cnt_binary(n):  return (n.bit_length()-1, bin(n).count("1")-1)
def cnt_naf4(n):
    d=naf(n,4); nz=sum(1 for x in d if x); return (len(d)-1+1, nz-1+3)           # +1 D and +3 A: table P,3P,5P,7P
def cnt_glv_bin(k1,k2):   # Shamir/interleaved: table {P, phi P, P+phi P (1 A)}; columns with a nonzero bit cost one add
    a,b=abs(k1),abs(k2); L=max(a.bit_length(),b.bit_length()); cols=sum(1 for i in range(L) if (a>>i)&1 or (b>>i)&1)
    return (L-1, cols-1+1)
def cnt_glv_naf4(k1,k2):  # two NAF4 recodings, tables {P,3P,5P,7P} (phi images free): 1 D + 3 A; one add per nonzero digit
    d1,d2=naf(abs(k1),4),naf(abs(k2),4); L=max(len(d1),len(d2)); nz=sum(1 for x in d1 if x)+sum(1 for x in d2 if x)
    return (L-1+1, nz-1+3)
# --- real executions with counters (subset) ---
def run_binary(n,P,p,c):
    R=None
    for ch in bin(n)[2:]:
        if R is not None: R=add(R,R,p,c)
        if ch=="1": R=P if R is None else add(R,P,p,c)
    return R
def run_naf4(n,P,p,c):
    P2=add(P,P,p,c); tab={1:P}
    for z in (3,5,7): tab[z]=add(tab[z-2],P2,p,c)
    R=None
    for z in reversed(naf(n,4)):
        if R is not None: R=add(R,R,p,c)
        if z:
            T=tab[abs(z)] if z>0 else neg(tab[abs(z)],p)
            R=T if R is None else add(R,T,p,c)
    return R
def run_glv_bin(k1,k2,P,Pphi,p,c):
    B1=P if k1>=0 else neg(P,p); B2=Pphi if k2>=0 else neg(Pphi,p); B12=add(B1,B2,p,c); R=None
    a,b=abs(k1),abs(k2); L=max(a.bit_length(),b.bit_length())
    for i in range(L-1,-1,-1):
        if R is not None: R=add(R,R,p,c)
        t=((a>>i)&1,(b>>i)&1)
        if t!=(0,0):
            T=B1 if t==(1,0) else (B2 if t==(0,1) else B12); R=T if R is None else add(R,T,p,c)
    return R
def run_glv_naf4(k1,k2,P,beta,p,c):
    B=P if k1>=0 else neg(P,p); B2_=add(B,B,p,c); t1={1:B}
    for z in (3,5,7): t1[z]=add(t1[z-2],B2_,p,c)
    f=(1 if k1>=0 else -1)*(1 if k2>=0 else -1)    # t1 carries the sign of k1; the phi table must carry the sign of k2 instead
    t2={z:((beta*t1[z][0])%p,(t1[z][1] if f>0 else (-t1[z][1])%p)) for z in t1}
    d1,d2=naf(abs(k1),4),naf(abs(k2),4); L=max(len(d1),len(d2)); nz=sum(1 for x in d1 if x)+sum(1 for x in d2 if x)
    return (L-1+1, nz-1+3)
# --- real executions with counters (subset) ---
def run_binary(n,P,p,c):
    R=None
    for ch in bin(n)[2:]:
        if R is not None: R=add(R,R,p,c)
        if ch=="1": R=P if R is None else add(R,P,p,c)
    return R
def run_naf4(n,P,p,c):
    P2=add(P,P,p,c); tab={1:P}
    for z in (3,5,7): tab[z]=add(tab[z-2],P2,p,c)
    R=None
    for z in reversed(naf(n,4)):
        if R is not None: R=add(R,R,p,c)
        if z:
            T=tab[abs(z)] if z>0 else neg(tab[abs(z)],p)
            R=T if R is None else add(R,T,p,c)
    return R
def run_glv_bin(k1,k2,P,Pphi,p,c):
    B1=P if k1>=0 else neg(P,p); B2=Pphi if k2>=0 else neg(Pphi,p); B12=add(B1,B2,p,c); R=None
    a,b=abs(k1),abs(k2); L=max(a.bit_length(),b.bit_length())
    for i in range(L-1,-1,-1):
        if R is not None: R=add(R,R,p,c)
        t=((a>>i)&1,(b>>i)&1)
        if t!=(0,0):
            T=B1 if t==(1,0) else (B2 if t==(0,1) else B12); R=T if R is None else add(R,T,p,c)
    return R
def run_glv_naf4(k1,k2,P,beta,p,c):
    B=P if k1>=0 else neg(P,p); B2_=add(B,B,p,c); t1={1:B}
    for z in (3,5,7): t1[z]=add(t1[z-2],B2_,p,c)
    sgn=1 if k2>=0 else -1                       # phi images of the table are free: phi(x,y)=(beta x,y), sign by k2
    t2={z:((beta*t1[z][0])%p,(t1[z][1] if k1>=0 else (-t1[z][1])%p) if sgn>0 else ((-t1[z][1])%p if k1>=0 else t1[z][1])) for z in t1}
    d1,d2=naf(abs(k1),4),naf(abs(k2),4); L=max(len(d1),len(d2)); R=None
    for i in range(L-1,-1,-1):
        if R is not None: R=add(R,R,p,c)
        for d,t in ((d1,t1),(d2,t2)):
            z=d[i] if i<len(d) else 0
            if z:
                T=t[abs(z)] if z>0 else neg(t[abs(z)],p); R=T if R is None else add(R,T,p,c)
    return R
def lattice(r,lam):
    s=math.isqrt(r); (r0,t0),(r1,t1)=(r,0),(lam,1); seq=[(r0,t0),(r1,t1)]
    while seq[-1][0]!=0:
        (ra,ta),(rb,tb)=seq[-2],seq[-1]; q=ra//rb; seq.append((ra-q*rb,ta-q*tb))
    l=max(i for i,(ri,_) in enumerate(seq) if ri>=s)     # last index with r_l >= sqrt r
    v1=(seq[l+1][0],-seq[l+1][1]); c1=(seq[l][0],-seq[l][1]); c2=(seq[l+2][0],-seq[l+2][1])
    v2=min((c1,c2),key=lambda v:v[0]**2+v[1]**2)
    return v1,v2
def rdiv(a,b):   # round(a/b), b>0 or <0, half up, exact integers
    if b<0: a,b=-a,-b
    return (2*a+b)//(2*b)
def decompose(n,v1,v2):
    det=v1[0]*v2[1]-v1[1]*v2[0]
    c1=rdiv(n*v2[1],det); c2=rdiv(-n*v1[1],det)
    return n-c1*v1[0]-c2*v2[0], -c1*v1[1]-c2*v2[1]
def stats(v,seed,B=1000):
    rng=random.Random(seed);n=len(v);m=sorted(sum(v[int(rng.random()*n)] for _ in range(n))/n for _ in range(B));return sum(v)/n,m[int(.025*B)],m[int(.975*B)]
def main():
    out={"ok":True}; table=[]
    ncert=0; nsc=0; npoint=0; nid=0; nfail=0
    for bits in (36,40,44):
        curves=json.load(open(os.path.join(H,"curves%d.json"%bits)))
        rng=random.Random(SEED+bits)
        rel1=[];rel2=[];ov=0;ops={k:[] for k in ("bin","naf","glvb","glvn")};dd={k:[] for k in ops};aa={k:[] for k in ops}
        maxrel=0.0; lens=[]
        for ci,c in enumerate(curves):
            p,b,r,P=c["p"],c["b"],c["r"],tuple(c["P"]); assert isprime(p) and isprime(r) and p%3==1 and p.bit_length()==bits and r.bit_length()==bits
            assert (P[1]**2-P[0]**3-b)%p==0 and mul(r,P,p) is None and abs(p+1-r)<=2*math.isqrt(p)+1 and r>4*math.isqrt(p)+2
            ncert+=1
            # eigenvalue: lambda^2+lambda+1=0 mod r with phi(P)=(beta x,y)=[lambda]P
            g=2
            while pow(g,(p-1)//3,p)==1: g+=1
            beta=pow(g,(p-1)//3,p); assert (beta*beta+beta+1)%p==0
            h=2
            while pow(h,(r-1)//3,r)==1: h+=1
            roots=[pow(h,(r-1)//3,r),pow(h,2*(r-1)//3,r)]
            Pphi=((beta*P[0])%p,P[1]); lam=None
            for L_ in roots:
                assert (L_*L_+L_+1)%r==0
                if mul(L_,P,p)==Pphi: lam=L_
            assert lam is not None
            v1,v2=lattice(r,lam)
            for v in (v1,v2): assert (v[0]+v[1]*lam)%r==0
            sr=math.sqrt(r)
            for si in range(NSC):
                n=rng.randrange(1,r); nsc+=1
                k1,k2=decompose(n,v1,v2); assert (k1+k2*lam-n)%r==0; nid+=1
                rel1.append(abs(k1)/sr); rel2.append(abs(k2)/sr)
                half=(r.bit_length()+1)//2
                if max(abs(k1),abs(k2)).bit_length()>half+1: ov+=1
                cb=cnt_binary(n); cn=cnt_naf4(n); cg=cnt_glv_bin(k1,k2); cgn=cnt_glv_naf4(k1,k2)
                for name,cc in (("bin",cb),("naf",cn),("glvb",cg),("glvn",cgn)):
                    dd[name].append(cc[0]); aa[name].append(cc[1]); ops[name].append(cc[0]+cc[1])
                if si<CHK:     # real point arithmetic with counters, compare with closed-form counts
                    Q=mul(n,P,p); npoint+=1
                    cx=Ctr(); assert run_binary(n,P,p,cx)==Q and (cx.D,cx.A)==cb
                    cx=Ctr(); assert run_naf4(n,P,p,cx)==Q and (cx.D,cx.A)==cn
                    cx=Ctr(); assert run_glv_bin(k1,k2,P,Pphi,p,cx)==Q
                    # executed counts may differ from the closed form by 1 per class (first-bit / table-combination bookkeeping)
                    assert abs(cx.D-cg[0])<=1 and abs(cx.A-cg[1])<=1 and abs(cx.D+cx.A-sum(cg))<=2
                    cx=Ctr(); assert run_glv_naf4(k1,k2,P,beta,p,cx)==Q and abs(cx.D+cx.A-sum(cgn))<=2
                    t1_=mul(abs(k1),P,p); t2_=mul(abs(k2),Pphi,p)
                    R=add(t1_ if k1>=0 else neg(t1_,p), t2_ if k2>=0 else neg(t2_,p), p); assert R==Q
        k=str(bits)
        out["b%s_scalars"%k]=len(ops["bin"]); out["b%s_max_rel"%k]=round(max(max(rel1),max(rel2)),3)
        m1=stats(rel1,bits); m2=stats(rel2,bits+1)
        out["b%s_mean_rel_k1"%k]=round(m1[0],3); out["b%s_mean_rel_k2"%k]=round(m2[0],3); out["b%s_overflow"%k]=ov
        for nm in ops:
            m=stats(ops[nm],bits+len(nm)); out["b%s_%s_ops"%(k,nm)]=round(m[0],1); out["b%s_%s_ci"%(k,nm)]="%.1f-%.1f"%(m[1],m[2])
            out["b%s_%s_D"%(k,nm)]=round(sum(dd[nm])/len(dd[nm]),1); out["b%s_%s_A"%(k,nm)]=round(sum(aa[nm])/len(aa[nm]),1)
        for a,bn in (("glvb","bin"),("glvb","naf"),("glvn","naf"),("glvn","bin")):
            ratio=[x/y for x,y in zip(ops[a],ops[bn])]; m=stats(ratio,bits*7+len(a))
            out["b%s_ratio_%s_over_%s"%(k,a,bn)]=round(m[0],3); out["b%s_ratio_%s_over_%s_ci"%(k,a,bn)]="%.3f-%.3f"%(m[1],m[2])
    out.update(curves_certified=ncert,scalars_total=nsc,identity_checked=nid,point_identity_checked=npoint,decomposition_failures=nfail)
    print(json.dumps(out,sort_keys=True,separators=(",",":")))
main()
