#!/usr/bin/env python3
"""T-1481: measured addition/doubling-count leakage of unblinded balanced-GLV Shamir double-and-add on j=0 prime-order curves.
Modes: (default) verify = recompute and print one JSON line; `build` = run C exhaustive enumeration (enum.c) and write data.json."""
import json, math, os, random, sys, base64, gzip, subprocess
H = os.path.dirname(os.path.abspath(__file__))
SEED = 20261218; NREAL = 700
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
def rdiv(a,b):
    if b<0: a,b=-a,-b
    return (2*a+b)//(2*b)
def lattice(r,lam):
    s=math.isqrt(r); seq=[(r,0),(lam,1)]
    while seq[-1][0]!=0:
        (ra,ta),(rb,tb)=seq[-2],seq[-1]; q=ra//rb; seq.append((ra-q*rb,ta-q*tb))
    l=max(i for i,(ri,_) in enumerate(seq) if ri>=s)
    v1=(seq[l+1][0],-seq[l+1][1]); c1=(seq[l][0],-seq[l][1]); c2=(seq[l+2][0],-seq[l+2][1])
    v2=min((c1,c2),key=lambda v:v[0]**2+v[1]**2)
    return v1,v2
def decompose(n,v1,v2):
    det=v1[0]*v2[1]-v1[1]*v2[0]
    c1=rdiv(n*v2[1],det); c2=rdiv(-n*v1[1],det)
    return n-c1*v1[0]-c2*v2[0], -c1*v1[1]-c2*v2[1]
def setup(c):
    p,b,r,P=c["p"],c["b"],c["r"],tuple(c["P"])
    assert isprime(p) and isprime(r) and p%3==1 and (P[1]**2-P[0]**3-b)%p==0 and mul(r,P,p) is None and P!=None
    assert abs(p+1-r)<=2*math.isqrt(p)+1 and r>4*math.isqrt(p)+2     # prime N' in Hasse interval with N'>4 sqrt p => N'=#E
    g=2
    while pow(g,(p-1)//3,p)==1: g+=1
    beta=pow(g,(p-1)//3,p); assert (beta*beta+beta+1)%p==0
    h=2
    while pow(h,(r-1)//3,r)==1: h+=1
    Pphi=((beta*P[0])%p,P[1]); lam=None
    for L_ in (pow(h,(r-1)//3,r),pow(h,2*(r-1)//3,r)):
        assert (L_*L_+L_+1)%r==0
        if mul(L_,P,p)==Pphi: lam=L_
    assert lam is not None
    v1,v2=lattice(r,lam)
    for v in (v1,v2): assert (v[0]+v[1]*lam)%r==0
    return dict(p=p,b=b,r=r,P=P,beta=beta,lam=lam,Pphi=Pphi,v1=v1,v2=v2)
# ---- leak formula (the model): column i of the Shamir loop contains an addition iff bit i of |k1| or |k2| is set ----
def mask_of(k1,k2): return abs(k1)|abs(k2)
def formula(k1,k2):
    m=mask_of(k1,k2); L=m.bit_length()
    return (L-1, bin(m).count("1")-1)          # (doublings, main-loop additions); +1 constant table addition P+phi(P) outside the loop
# ---- real instrumented engine: unblinded balanced-GLV, Shamir interleaving, MSB first, 3-entry table {P,phi P,P+phi P} ----
def engine(k1,k2,S):
    p=S["p"]; P=S["P"]; Pphi=S["Pphi"]; pre=Ctr()
    B1=P if k1>=0 else neg(P,p); B2=Pphi if k2>=0 else neg(Pphi,p)
    B12=add(B1,B2,p,pre); c=Ctr(); R=None; a,b=abs(k1),abs(k2); L=max(a.bit_length(),b.bit_length()); trace=[]
    for i in range(L-1,-1,-1):
        if R is not None: R=add(R,R,p,c)
        t=((a>>i)&1,(b>>i)&1)
        if t!=(0,0):
            T=B1 if t==(1,0) else (B2 if t==(0,1) else B12); R=T if R is None else add(R,T,p,c); trace.append(1)
        else: trace.append(0)
    return R,c,pre,trace
def entropy_stats(h,r):       # h: dict class->count of the r-1 scalars
    tot=sum(h.values()); sq=sum(v*v for v in h.values()); H=-sum(v/tot*math.log2(v/tot) for v in h.values())
    return dict(classes=len(h),exp_cand=sq/tot,leak_bits=math.log2(tot)-math.log2(sq/tot),shannon_bits=H,max_cls=max(h.values()),singletons=sum(1 for v in h.values() if v==1),guess=len(h)/tot)
def classes_from_masks(mh):
    h0={};h1={};h2=dict(mh)
    for m,v in mh.items():
        L=m.bit_length(); A=bin(m).count("1")-1
        h1[(L-1,A)]=h1.get((L-1,A),0)+v; h0[(L-1)+A]=h0.get((L-1)+A,0)+v
    return h0,h1,h2
def load_curves(): return json.load(open(os.path.join(H,"curves.json")))
def build():
    out={}
    for c in load_curves():
        S=setup(c); r=S["r"]; v1,v2=S["v1"],S["v2"]
        o=subprocess.run([os.path.join(H,"enum"),str(r),str(v1[0]),str(v1[1]),str(v2[0]),str(v2[1]),"8"],capture_output=True,text=True,check=True).stdout
        mh={}
        for ln in o.split("\n"):
            if ln: a,b=ln.split(); mh[int(a)]=int(b)
        assert sum(mh.values())==r-1
        out[str(r)]=mh; print(r,len(mh),file=sys.stderr)
    json.dump(out,open(os.path.join(H,"masks_full.json"),"w"))
if __name__=="__main__" and len(sys.argv)>1 and sys.argv[1]=="build": build(); sys.exit(0)
FULL_R={170899,13647253,8525071,12566509,203743483}   # curves whose complete mask histogram is shipped in data.b64
PROBES=10
def probe_count(m,S):
    r"""exact number of n in [1,r-1] with leak mask m, by enumerating all (|k1|,|k2|) with |k1| OR |k2| == m, all signs, and testing Babai-cell membership"""
    r,lam,v1,v2=S["r"],S["lam"],S["v1"],S["v2"]; bits=[1<<i for i in range(m.bit_length()) if (m>>i)&1]; seen=set(); cnt=0
    import itertools
    # each set bit goes to a only, b only, or both
    for assign in itertools.product((1,2,3),repeat=len(bits)):
        a=b=0
        for bit,t in zip(bits,assign):
            if t&1: a|=bit
            if t&2: b|=bit
        for sa in ((1,-1) if a else (1,)):
            for sb in ((1,-1) if b else (1,)):
                k1,k2=sa*a,sb*b; n=(k1+k2*lam)%r
                if n and decompose(n,v1,v2)==(k1,k2): cnt+=1
    return cnt
def verify():
    d=json.loads(gzip.decompress(base64.b64decode(open(os.path.join(H,"data.b64")).read())))
    out={"ok":True}; curves=load_curves(); rng=random.Random(SEED)
    nreal=0; nbad=0; nexc=0; ncert=0; ntr=0; nprobe=0; nprobebad=0; nsamp=0; nsbad=0; nfullbad=0
    agg={}
    for c in curves:
        S=setup(c); ncert+=1; p,r,P,lam=S["p"],S["r"],S["P"],S["lam"]; bits=r.bit_length(); rk=str(r); D=d[rk]
        # --- real executions: engine counts == formula, [n]P == Q, trace == bits of mask ---
        if bits>18:
            for _ in range(NREAL):
                n=rng.randrange(1,r); k1,k2=decompose(n,S["v1"],S["v2"]); assert (k1+k2*lam-n)%r==0
                R,cc,pre,trace=engine(k1,k2,S); nreal+=1
                if R!=mul(n,P,p): nbad+=1
                if (cc.D,cc.A)!=formula(k1,k2) or pre.A!=1: nexc+=1
                m=mask_of(k1,k2)
                if trace!=[(m>>i)&1 for i in range(m.bit_length()-1,-1,-1)]: ntr+=1
        # --- class tables ---
        if r in FULL_R: mh={int(a):b for a,b in D["full"]}
        else: mh=None
        if mh is not None:
            assert sum(mh.values())==r-1
            h0,h1,h2=classes_from_masks(mh)
        else:
            h1={tuple(map(int,k.split(","))):v for k,v in D["t1"].items()}; assert sum(h1.values())==r-1
            h0={}
            for (dd,aa),v in h1.items(): h0[dd+aa]=h0.get(dd+aa,0)+v
            h2=None
        s0=entropy_stats(h0,r); s1=entropy_stats(h1,r)
        if h2 is not None: s2=entropy_stats(h2,r)
        else: s2=D["t2"]
        # --- exhaustive recomputation on the 18-bit curve: complete mask histogram equals the C enumeration ---
        if bits==18:
            hh={}
            for n in range(1,r):
                k1,k2=decompose(n,S["v1"],S["v2"]); m=mask_of(k1,k2); hh[m]=hh.get(m,0)+1
            if hh!=mh: nfullbad+=1
            out["exh18_classes"]=len(hh); out["exh18_exp_cand_t2"]=round(s2["exp_cand"],3); out["exh18_match"]=hh==mh
        # --- sampling cross-check of the T1 table (and of T2 when the full table is shipped) ---
        ns=20000; f1={}; tot2=0
        for _ in range(ns):
            n=rng.randrange(1,r); k1,k2=decompose(n,S["v1"],S["v2"]); m=mask_of(k1,k2); key=(m.bit_length()-1,bin(m).count("1")-1)
            f1[key]=f1.get(key,0)+1
            if mh is not None: tot2+=mh[m]
        nsamp+=ns
        for key,v in f1.items():
            e=ns*h1.get(key,0)/(r-1)
            if e>=30 and abs(v-e)>5*math.sqrt(e): nsbad+=1
            if h1.get(key,0)==0: nsbad+=1
        if mh is not None:
            est=tot2/ns; se=est*0.15/math.sqrt(ns)+1e-9
            if abs(est-s2["exp_cand"])>0.1*s2["exp_cand"]: nsbad+=1
        # --- exact probes: lattice-cell enumeration reproduces the C counts of specific masks ---
        for m,cnt in D["probes"]:
            nprobe+=1
            if probe_count(m,S)!=cnt: nprobebad+=1
            if mh is not None and mh.get(m,0)!=cnt: nprobebad+=1
        w=str(bits); tot=r-1
        if bits>18:
            agg.setdefault((w,"mean"),[]).append(dict(mD=sum(k[0]*v for k,v in h1.items())/tot,mA=sum(k[1]*v for k,v in h1.items())/tot,
                 sd_total=math.sqrt(sum((k[0]+k[1])**2*v for k,v in h1.items())/tot-(sum((k[0]+k[1])*v for k,v in h1.items())/tot)**2),max_cls=s2["max_cls"],exp_frac=s2["exp_cand"]/tot))
            for lv,s in (("t0",s0),("t1",s1),("t2",s2)):
                agg.setdefault((w,lv),[]).append(s)
    out.update(curves=ncert,real_scalars=nreal,real_ec_mismatch=nbad,count_formula_mismatch=nexc,trace_mismatch=ntr,probes=nprobe,probe_mismatch=nprobebad,
               samples=nsamp,sample_cell_outliers=nsbad,exh18_mismatch=nfullbad)
    for (w,lv),L in sorted(agg.items()):
        if lv=="mean":
            for key in ("mD","mA","sd_total","exp_frac"): out["w%s_%s"%(w,key)]=round(sum(s[key] for s in L)/len(L),4)
            continue
        for key in ("exp_cand","leak_bits","classes"):
            out["w%s_%s_%s"%(w,lv,key)]=round(sum(float(s[key]) for s in L)/len(L),3)
    out["ok"]= nbad==0 and nexc==0 and ntr==0 and nprobebad==0 and nsbad==0 and nfullbad==0
    print(json.dumps(out,sort_keys=True))
if __name__=="__main__": verify()
