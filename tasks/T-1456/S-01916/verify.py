import json, math, random, os, hashlib, struct, statistics
def load(name, alt):
    return json.load(open(name if os.path.exists(name) else alt))
curves=load('curves.json','curves1456.json')
if not isinstance(curves,dict): curves=json.load(open('curves1456.json'))
spots=load('spots.json','spots1456.json')
BASE={36:1.314,40:1.254,44:1.203}  # S-01910 hash DP-rho additions/sqrt(r), density A
Ts=[1,4,16,64,256]; Ms=[1<<10,1<<12,1<<14,1<<16]
def isprime(n):
    if n<2: return False
    for q in [2,3,5,7,11,13,17,19,23,29,31,37]:
        if n%q==0: return n==q
    d=n-1;s=0
    while d%2==0: d//=2;s+=1
    for a in [2,325,9375,28178,450775,9780504,1795265022]:
        if a%n==0: continue
        x=pow(a,d,n)
        if x in (1,n-1): continue
        for _ in range(s-1):
            x=x*x%n
            if x==n-1: break
        else: return False
    return True
def add(P,Q,p,a):
    if P is None: return Q
    if Q is None: return P
    x1,y1=P;x2,y2=Q
    if x1==x2 and (y1+y2)%p==0: return None
    lam=((3*x1*x1+a)*pow(2*y1,-1,p) if P==Q else (y2-y1)*pow(x2-x1,-1,p))%p
    x3=(lam*lam-x1-x2)%p; return (x3,(lam*(x1-x3)-y1)%p)
def mul(k,P,p,a):
    R=None
    while k:
        if k&1: R=add(R,P,p,a)
        P=add(P,P,p,a); k>>=1
    return R
cert=0
for bits in (36,40,44):
    for cv in curves[str(bits)]:
        p,a,b,r,P=cv['p'],cv['a'],cv['b'],cv['r'],tuple(cv['P'])
        assert isprime(p) and isprime(r) and (4*a**3+27*b*b)%p!=0
        assert (P[1]**2-(P[0]**3+a*P[0]+b))%p==0 and mul(r,P,p,a) is None
        assert abs(cv['N']-(p+1))<=2*math.isqrt(p)+1 and cv['N']==cv['cof']*r and r.bit_length()==bits
        cert+=1
# regenerate target stream (seed is the record; hash binds it to collection)
rng=random.Random(20261218)
sets={}  # (bits,T) -> list of (curve_idx,[n])
packed=bytearray(); total_targets=0; subset_checked=0
for bits in (36,40,44):
    for T in Ts:
        lst=[]
        for s in range(20):
            cv=curves[str(bits)][s%3]
            ns=[rng.randrange(1,cv['r']) for _ in range(T)]
            for n in ns: packed+=struct.pack('<Q',n)
            total_targets+=T
            if s<2:  # recheck [n]P=Q on first target of first 2 sets per (bits,T)
                Q=mul(ns[0],tuple(cv['P']),cv['p'],cv['a']); assert Q is not None
                subset_checked+=1
            lst.append((s%3,ns))
        sets[(bits,T)]=lst
stream_sha=hashlib.sha256(bytes(packed)).hexdigest()
for cand in ('data.b64','data1456.b64'):
    if os.path.exists(cand):
        import base64,gzip
        assert gzip.decompress(base64.b64decode(open(cand).read()))==bytes(packed)
        break
# spot checks: identity + [n]P=Q equals recorded Q (blind C recovery recorded in spots.json)
for sp in spots:
    cv=curves[str(sp['bits'])][sp['curve']]
    assert sp['j']+sp['M']*sp['k']==sp['n'] and 0<=sp['j']<sp['M']
    assert list(mul(sp['n'],tuple(cv['P']),cv['p'],cv['a']))==sp['Q']
def quantile(xs,q):
    xs=sorted(xs); i=min(len(xs)-1,max(0,int(q*len(xs)))); return xs[i]
rows={}
for bits in (36,40,44):
    rmed=statistics.median([cv['r'] for cv in curves[str(bits)]])
    for M in Ms:
        pre=(M-1)+int(math.log2(M))
        for T in Ts:
            per_set=[]; ks=[]; base_per=[]
            for ci,ns in sets[(bits,T)]:
                r=curves[str(bits)][ci]['r']
                klist=[n//M for n in ns]; ks+=klist
                per_set.append(pre/T+statistics.mean(klist))
                base_per.append(BASE[bits]*math.sqrt(r))
            total=statistics.mean(per_set); base=statistics.mean(base_per)
            online=statistics.mean(ks)
            brng=random.Random(1456+bits*100000+M+T)
            boots=[]
            for _ in range(1000):
                boots.append(statistics.mean([per_set[brng.randrange(20)] for _ in range(20)]))
            boots.sort()
            rows[(bits,M,T)]=dict(total=total,online=online,base=base,ratio=total/base,
                online_ratio=online/base,ci_lo=boots[25],ci_hi=boots[974],
                k_med=quantile(ks,0.5),k_p90=quantile(ks,0.9),pre=pre)
if os.environ.get('TABLE'):
    for bits in (36,40,44):
        rmed=statistics.median([cv['r'] for cv in curves[str(bits)]])
        print(f"bits={bits} sqrt(r_med)={math.sqrt(rmed):.0f} baseline={BASE[bits]}*sqrt(r)={BASE[bits]*math.sqrt(rmed):.0f} M_star={math.sqrt(rmed)/(2*BASE[bits]):.0f}")
        for M in Ms:
            for T in Ts:
                d=rows[(bits,M,T)]
                print(f" {bits} M=2^{int(math.log2(M))} T={T} online={d['online']:.0f} kmed={d['k_med']} kp90={d['k_p90']} total/target={d['total']:.0f} [{d['ci_lo']:.0f},{d['ci_hi']:.0f}] ratio_vs_rho={d['ratio']:.3f} online_ratio={d['online_ratio']:.3f}")
out={"ok":True,"cells":60,"targets":total_targets,"curves_certified":cert,
     "subset_Q_checked":subset_checked,"spots":len(spots),"stream_sha256":stream_sha}
for bits in (36,40,44):
    rmed=statistics.median([cv['r'] for cv in curves[str(bits)]])
    out[f"b{bits}_baseline_add"]=round(BASE[bits]*math.sqrt(rmed))
    out[f"b{bits}_M_star"]=round(math.sqrt(rmed)/(2*BASE[bits]))
    out[f"b{bits}_online_ratio_M16"]=round(rows[(bits,1<<16,256)]['online_ratio'],3)
    out[f"b{bits}_total_ratio_M16_T256"]=round(rows[(bits,1<<16,256)]['ratio'],3)
    out[f"b{bits}_total_ratio_M16_T1"]=round(rows[(bits,1<<16,1)]['ratio'],3)
    out[f"b{bits}_total_ratio_M10_T256"]=round(rows[(bits,1<<10,256)]['ratio'],3)
    out[f"b{bits}_M_opt_T256"]=round(math.sqrt(rmed*256/2))
    out[f"b{bits}_min_total_ratio_T256"]=round(math.sqrt(2/256)/BASE[bits],3)
print(json.dumps(out))
