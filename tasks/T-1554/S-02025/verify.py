#!/usr/bin/env python3
"""Stdlib verifier for T-1554: does the threshold s* of the jump-coefficient bit-length scale as half the group size in bits? Plain r-adding DP rho, J=64, 32/36/40/44 bits."""
import base64, gzip, json, math, os, random, zlib
H = os.path.dirname(os.path.abspath(__file__)); M64 = (1<<64)-1; RC = 11; SS = (1,2,3,4,5,6,8,12,16,20,24,0); SIZES = (32,36,40,44); CAPX = 8.0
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
def certify(c):
    p,b,r,P=c["p"],c["b"],c["r"],tuple(c["P"])
    assert isprime(p) and isprime(r) and p%3==1 and (P[1]**2-P[0]**3-b)%p==0
    assert abs(p+1-r)<=2*math.isqrt(p)+1 and r>4*math.isqrt(p)+2 and mul(r,P,p) is None
def stream(seed,t):
    s=[(seed*0xD1B54A32D192ED03 ^ ((t+1)*0x9E3779B97F4A7C15&M64))&M64]
    def sm():
        s[0]=(s[0]+0x9E3779B97F4A7C15)&M64; z=s[0]; z=((z^(z>>30))*0xBF58476D1CE4E5B9)&M64; z=((z^(z>>27))*0x94D049BB133111EB)&M64; return z^(z>>31)
    return sm
def pmul_ops(k): return k.bit_length()+bin(k).count("1")-1      # non-trivial group operations of double-and-add (the C engine's pmul): one doubling per bit, one addition per set bit except the first
def jump_scalars(r,seed,t,NJ,s):
    sm=stream(seed,t); n=1+sm()%(r-1); jm=(r-1) if (s==0 or s>=62) else min((1<<s)-1,r-1); J=[]
    for _ in range(NJ): J.append((1+sm()%jm,1+sm()%jm))
    return n,J
def mean(v): return sum(v)/len(v)
def cluster_ratio(num,den,groups,seed,B=1000):
    gl=sorted(groups); rng=random.Random(seed); out=[]
    for _ in range(B):
        sn=sd=0.0
        for _g in gl:
            m=groups[gl[int(rng.random()*len(gl))]]
            for _i in m:
                i=m[int(rng.random()*len(m))]; sn+=num[i]; sd+=den[i]
        out.append(sn/sd)
    out.sort(); return sum(num)/sum(den),out[int(.025*B)],out[int(.975*B)]
def sim24(c,seed,s,NJ=16,dpbits=5,W=4):
    """independent pure-Python plain r-adding DP rho (no batch inversion) with coefficients below 2^s; returns (n, found, additions + 11 per restart)"""
    p,r,P=c["p"],c["r"],tuple(c["P"]); rng=random.Random(seed); n=rng.randrange(1,r); Q=mul(n,P,p); jm=(r-1) if s==0 else min((1<<s)-1,r-1); J=[]
    for _ in range(NJ):
        ma,mb=1+rng.randrange(jm),1+rng.randrange(jm); J.append((add(mul(ma,P,p),mul(mb,Q,p),p),ma,mb))
    def fresh():
        a,b=rng.randrange(1,r),rng.randrange(1,r); return [add(mul(a,P,p),mul(b,Q,p),p),a,b,0]
    ws=[fresh() for _ in range(W)]; tab={}; cost=W*RC; mask=(1<<dpbits)-1
    while cost<60*math.sqrt(r):
        for i in range(W):
            X,a,b,st=ws[i]; M,ma,mb=J[(X[0]*0x9E3779B97F4A7C15&M64)*NJ>>64]
            if X[0]==M[0]: ws[i]=fresh(); cost+=RC; continue
            X=add(X,M,p); a=(a+ma)%r; b=(b+mb)%r; st+=1; cost+=1; ws[i]=[X,a,b,st]
            if X[0]&mask==0:
                if X in tab and tab[X][1]!=b:
                    a1,b1=tab[X]; k=(a1-a)*pow((b-b1)%r,-1,r)%r
                    if k==n: return n,n,cost
                else: tab[X]=(a,b)
                ws[i]=fresh(); cost+=RC
            elif st>8<<dpbits: ws[i]=fresh(); cost+=RC
    return n,None,cost
def main():
    curves={b:json.load(open(os.path.join(H,"curves%d.json"%b))) for b in SIZES}
    ncert=0
    for cl in curves.values():
        for c in cl: certify(c); ncert+=1
    D=json.loads(gzip.decompress(base64.b64decode(open(os.path.join(H,"data.b64")).read())))
    NJ=D["NJ"]; C=D["cols"]; cl=D["cell"]; rows=[]; pos=0
    for ck in sorted(cl,key=lambda q:tuple(map(int,q.split(",")))):
        bits,s=map(int,ck.split(",")); nt=cl[ck]["nt"]
        for curve in range(20):
            for inst in range(nt):
                ad=64*C["a64"][pos]; rows.append(dict(bits=bits,s=s,curve=curve,inst=inst,adds=ad,restarts=C["rd"][pos]+(ad>>cl[ck]["db"]),sv=C["sv"][pos])); pos+=1
    assert pos==len(C["a64"])==len(C["rd"])==len(C["sv"])
    # (1) regenerate every instance and every jump table scalar from the splitmix stream; recompute the precomputation operation count exactly
    npre=0; nn=0
    for x in rows:
        c=curves[x["bits"]][x["curve"]]; seed=1000*x["bits"]+x["curve"]+1; n,J=jump_scalars(c["r"],seed,x["inst"],NJ,x["s"])
        nn+=1
        x["pre"]=sum(pmul_ops(a)+pmul_ops(b)+1 for a,b in J); npre+=1
        if x["s"]: assert max(max(a,b) for a,b in J)<(1<<x["s"])
    for ck,c in cl.items():
        b_,s_=map(int,ck.split(",")); assert sum(x["pre"] for x in rows if x["bits"]==b_ and x["s"]==s_)==c["pre"]   # the C engine's counted group operations of the table build equal the recomputed count
    chk=0
    for x in rows[::97]:
        c=curves[x['bits']][x['curve']]; n,J=jump_scalars(c['r'],1000*x['bits']+x['curve']+1,x['inst'],NJ,x['s']); assert 0<n<c['r'] and mul(n,tuple(c['P']),c['p']) is not None; chk+=1
    out={"ok":True,"curves_certified":ncert,"solves":len(rows),"pre_counts_recomputed":npre,"planted_n_rechecked":chk}
    cells={}
    for x in rows: cells.setdefault((x["bits"],x["s"]),[]).append(x)
    for b in SIZES:
        fk={(x["curve"],x["inst"]) for x in cells[(b,0)]}; out["pairs_%d"%b]=len(fk)
        for s in SS: assert {(x["curve"],x["inst"]) for x in cells[(b,s)]}<=fk and len(cells[(b,s)])%20==0
    B=1000; sstar={}
    for b in SIZES:
        fullall={(x["curve"],x["inst"]):x for x in cells[(b,0)]}
        for s in SS:
            v=sorted(cells[(b,s)],key=lambda y:(y["curve"],y["inst"])); t="b%d_s%d"%(b,s); full=[fullall[(x["curve"],x["inst"])] for x in v]; groups={}
            for i,x in enumerate(v): groups.setdefault(x["curve"],[]).append(i)
            sq=[math.sqrt(curves[b][x["curve"]]["r"]) for x in v]; fa=[x["adds"]/q for x,q in zip(full,sq)]; fw=[(x["adds"]+RC*x["restarts"]+x["pre"])/q for x,q in zip(full,sq)]
            a=[x["adds"]/q for x,q in zip(v,sq)]; w=[(x["adds"]+RC*x["restarts"]+x["pre"])/q for x,q in zip(v,sq)]; out[t+"_pairs"]=len(v)
            out[t+"_adds_over_sqrtr"]=round(mean(a),4); out[t+"_solved_frac"]=round(mean([x["sv"] for x in v]),4)
            r1,lo,hi=cluster_ratio(a,fa,groups,zlib.crc32(t.encode())%1000+1,B); out[t+"_ratio_full"]=round(r1,4); out[t+"_ratio_full_lo"]=round(lo,4); out[t+"_ratio_full_hi"]=round(hi,4)
            r1,lo,hi=cluster_ratio(w,fw,groups,zlib.crc32(t.encode())%1000+2,B); out[t+"_total_ratio_full"]=round(r1,4); out[t+"_total_ratio_full_lo"]=round(lo,4); out[t+"_total_ratio_full_hi"]=round(hi,4)
            out[t+"_pre_ops"]=round(mean([x["pre"] for x in v]),1)
            cc=cl["%d,%d"%(b,s)]; nv=len(v)
            out[t+"_restarts"]=round(mean([x["restarts"] for x in v]),1); out[t+"_longcyc"]=round(cc["lc"]/nv,4); out[t+"_capped"]=round(cc["cp"]/nv,3); out[t+"_zerodx"]=round(cc["z"]/nv,4); out[t+"_useless"]=round(cc["u"]/nv,4)
        nonfull=[s for s in SS if s]
        def first(cond):
            for s in nonfull:
                if cond(s) and all(cond(q) for q in nonfull if q>s): return s
            return 0
        pt=first(lambda s:out["b%d_s%d_ratio_full"%(b,s)]<=1.05); ci=first(lambda s:out["b%d_s%d_ratio_full_hi"%(b,s)]<=1.05)
        pen=[s for s in nonfull if out["b%d_s%d_ratio_full_lo"%(b,s)]>1.05]; below=max(pen) if pen else 0     # largest s that is certainly more than 5% worse than full
        out["b%d_sstar_point"%b]=pt; out["b%d_sstar_ci"%b]=ci; out["b%d_s_certainly_penalised_max"%b]=below
        nxt=min([s for s in nonfull if s>below],default=0)
        sstar[b]=(below,nxt,ci)
        out["b%d_sstar_minus_half_point"%b]=round(pt-b/2,1)
    # verdict on "s* - bits/2 is constant within 2 bits": the true s* lies in (below, ci]; interval of s*-bits/2 per size
    lo_={b:(sstar[b][1]-b/2 if sstar[b][0] else -99.0) for b in SIZES}; hi_={b:(sstar[b][2]-b/2 if sstar[b][2] else 99.0) for b in SIZES}
    out["sstar_gap_minus_half_lower_max"]=round(max(lo_.values()),1); out["sstar_gap_minus_half_upper_min"]=round(min(hi_.values()),1)
    out["sstar_gap_minus_half_upper_max"]=round(max(hi_.values()),1); out["sstar_gap_minus_half_lower_min"]=round(min(lo_.values()),1)
    refuted=max(lo_.values())-min(hi_.values())>2; accepted=max(hi_.values())-min(lo_.values())<=2
    out["verdict_half_size_claim"]="refuted" if refuted else ("accepted" if accepted else "unresolved")
    # first-crossing estimator of s*: smallest grid s <= 12 whose ratio is <= 1.05 together with every larger grid s <= 12 (13 = none); cluster bootstrap over curves and targets,
    # resampling identical (curve, target) draws in all cells of a size (cells keep the draws whose target index is inside their sample)
    GRID=(1,2,3,4,5,6,8,12)
    def cross(ratios):
        for s in GRID:
            if all(ratios[q]<=1.05 for q in GRID if q>=s): return s
        return 13
    cr={}; BB=400; rng=random.Random(2025)
    for b in SIZES:
        full={(x["curve"],x["inst"]):x["adds"] for x in cells[(b,0)]}; sqr={i:math.sqrt(curves[b][i]["r"]) for i in range(20)}
        tab={s:{(x["curve"],x["inst"]):(x["adds"],full[(x["curve"],x["inst"])]) for x in cells[(b,s)]} for s in GRID}
        ntmax=max(len({k[1] for k in tab[s]}) for s in GRID)
        pt={s:sum(a/sqr[k[0]] for k,(a,f) in tab[s].items())/sum(f/sqr[k[0]] for k,(a,f) in tab[s].items()) for s in GRID}
        cr[b]=[cross(pt)]
        for _ in range(BB):
            draws=[]
            for _c in range(20):
                c_=int(rng.random()*20); draws+=[(c_,int(rng.random()*ntmax)) for _i in range(ntmax)]
            rt={}
            for s in GRID:
                nsum=dsum=0.0
                for k in draws:
                    e=tab[s].get(k)
                    if e is not None: nsum+=e[0]/sqr[k[0]]; dsum+=e[1]/sqr[k[0]]
                rt[s]=nsum/dsum
            cr[b].append(cross(rt))
        out["b%d_cross_point"%b]=cr[b][0]; bs=sorted(cr[b][1:]); out["b%d_cross_boot_lo"%b]=bs[int(.025*BB)]; out["b%d_cross_boot_hi"%b]=bs[int(.975*BB)-1]
    d=[cr[44][i]-cr[32][i] for i in range(BB+1)]
    out["cross_shift_44_minus_32_point"]=d[0]; out["cross_shift_44_minus_32_boot_lo"]=sorted(d[1:])[int(.025*BB)]; out["cross_shift_44_minus_32_boot_hi"]=sorted(d[1:])[int(.975*BB)-1]
    out["cross_p_shift_at_least_4"]=round(sum(1 for x in d[1:] if x>=4)/BB,3)       # the half-size claim implies a shift of about 6 bits (4 to 8) between 32 and 44 bits
    spread=[max(cr[b][i]-b/2 for b in SIZES)-min(cr[b][i]-b/2 for b in SIZES) for i in range(BB+1)]
    out["cross_spread_point"]=spread[0]; out["cross_p_spread_le_2"]=round(sum(1 for x in spread[1:] if x<=2)/BB,3)
    # implication test of the half-size claim. If the penalty (ratio to full - 1) were governed by s - bits/2 (its threshold moving by bits/2 within 2 bits), and a longer coefficient never hurts,
    # then for sizes b1 < b2 and delta = (b2-b1)/2 - 2: penalty_b2(s) >= penalty_b1(s - delta) for every s with both on the grid. A violation = the 95% CI of the left side lies below the 95% CI of the right side.
    viol=[]; ntest=0
    for i1,b1 in enumerate(SIZES):
        for b2 in SIZES[i1+1:]:
            delta=(b2-b1)//2-2
            if delta<=0: continue
            for s in SS:
                if s==0 or (s-delta) not in SS or s-delta<=0: continue
                ntest+=1; hi2=out["b%d_s%d_ratio_full_hi"%(b2,s)]; lo1=out["b%d_s%d_ratio_full_lo"%(b1,s-delta)]
                if hi2<lo1: viol.append("%d_%d_s%d"%(b1,b2,s))
    out["implication_tests"]=ntest; out["implication_violations"]=len(viol); out["implication_violating_cells"]="|".join(viol)
    out["verdict_collapse_claim"]="refuted" if viol else "unresolved"
    pyc=json.load(open(os.path.join(H,"curves24.json"))); okp=True; res={}
    for ci,c in enumerate(pyc):
        certify(c)
        for s in (4,8,12,0):
            for t in range(6):
                n,f,cost=sim24(c,100*ci+t+1,s); okp=okp and f==n; res.setdefault(s,[]).append(cost/math.sqrt(c["r"]))
    out["py24_solves"]=sum(len(v) for v in res.values()); out["py24_all_ok"]=okp
    for s,v in sorted(res.items()): out["py24_s%d_cost"%s]=round(mean(v),3)
    out["ok"]=bool(okp)
    print(json.dumps(out,sort_keys=True,separators=(",",":")))
if __name__=="__main__": main()
