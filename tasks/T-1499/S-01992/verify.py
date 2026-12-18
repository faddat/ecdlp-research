#!/usr/bin/env python3
"""Stdlib verifier for T-1499: is the AT-optimal DP density coarser than the work-optimal one by sqrt(p)? (mesh-routed DP rho, p=16/64/256, 32/36/40 bits, d=0..8)."""
import base64, gzip, json, math, os, random
H = os.path.dirname(os.path.abspath(__file__))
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
def certify(c):
    p,a,b,r,P=c["p"],c["a"],c["b"],c["r"],tuple(c["P"])
    assert isprime(p) and isprime(r) and (4*a**3+27*b*b)%p!=0 and (P[1]**2-P[0]**3-a*P[0]-b)%p==0
    assert abs(p+1-r)**2<=4*p and r>4*math.isqrt(p)+2 and mul(r,P,a,p) is None
def sim(c,g,dpbits,seed):
    """independent pure-Python mesh simulation (g x g cells, one walker per cell, XY routing, FIFO per directed edge,
    one hop per edge per step, DP generated in step t may move in step t). returns (n,found,T,Tfree,hops,maxq)"""
    p,a,r,P=c["p"],c["a"],c["r"],tuple(c["P"]); rng=random.Random(seed); W=g*g
    n=rng.randrange(1,r); Q=mul(n,P,a,p); mask=(1<<dpbits)-1
    J=[]
    for _ in range(32):
        ja,jb=rng.randrange(1,r),rng.randrange(1,r); J.append((add(mul(ja,P,a,p),mul(jb,Q,a,p),a,p),ja,jb))
    def fresh():
        x,y=rng.randrange(1,r),rng.randrange(1,r); return [add(mul(x,P,a,p),mul(y,Q,a,p),a,p),x,y,0]
    walk=[fresh() for _ in range(W)]; ftab={}; ctab={}; queues={}; maxq=0; hops=0; Tfree=0
    def collide(tab,msg):
        X,x,y=msg[0],msg[1],msg[2]
        if X in tab:
            x0,y0=tab[X]; da,db=(x0-x)%r,(y-y0)%r
            if db:
                cand=da*pow(db,-1,r)%r
                if mul(cand,P,a,p)==Q: return cand
        else: tab[X]=(x,y)
        return None
    def route(cell,dst):
        cr,cc=divmod(cell,g); dr,dc=divmod(dst,g)
        if dc>cc: return (cell,0,cell+1)
        if dc<cc: return (cell,1,cell-1)
        if dr>cr: return (cell,2,cell+g)
        return (cell,3,cell-g)
    T=0; found=None
    while found is None and T<200*math.sqrt(r)/W+100:
        T+=1
        for i in range(W):
            w=walk[i]; X=w[0]
            if X is None: walk[i]=fresh(); continue
            jm,ja,jb=J[(X[0]*0x9E3779B97F4A7C15&(2**64-1))>>59]
            Y=add(X,jm,a,p)
            if Y is None: walk[i]=fresh(); continue
            w[0]=Y; w[1]=(w[1]+ja)%r; w[2]=(w[2]+jb)%r; w[3]+=1
            if Y[0]&mask==0:
                msg=(Y,w[1],w[2]); dst=((Y[0]*0xD6E8FEB86659FD93&(2**64-1))>>33)%W
                if not Tfree and collide(ftab,msg) is not None: Tfree=T
                elif Tfree==0: pass
                if dst==i:
                    c_=collide(ctab,msg)
                    if c_ is not None: found=c_
                else:
                    e=route(i,dst); queues.setdefault(e,[]).append((msg,dst)); maxq=max(maxq,len(queues[e]))
                walk[i]=fresh()
            elif w[3]>20<<dpbits: walk[i]=fresh()
        if found is not None: break
        moved=[]
        for e,q in list(queues.items()):
            if q: moved.append((e,q.pop(0)))
        for e,(msg,dst) in moved:
            hops+=1; nxt=e[2]
            if nxt==dst:
                c_=collide(ctab,msg)
                if c_ is not None: found=c_
            else:
                e2=route(nxt,dst); queues.setdefault(e2,[]).append((msg,dst)); maxq=max(maxq,len(queues[e2]))
    return n,found,T,Tfree,hops,maxq
def mean(v): return sum(v)/len(v)
def boot(v,seed,B=1000):
    rng=random.Random(seed); n=len(v); m=sorted(sum(v[int(rng.random()*n)] for _ in range(n))/n for _ in range(B)); return m[int(.025*B)],m[int(.975*B)]
def pct(v,q): v=sorted(v); return v[min(len(v)-1,int(q*len(v)))]
PS=(16,64,256); DS=tuple(range(9)); BITS=(32,36,40)
def main():
    curves={b:json.load(open(os.path.join(H,"curves%d.json"%b))) for b in BITS}
    ncert=0
    for cl in curves.values():
        for c in cl: certify(c); ncert+=1
    D=json.loads(gzip.decompress(base64.b64decode(open(os.path.join(H,"data.b64")).read())))
    # records are stored in the order (bits, p, d, curve, inst) with 5 curves x 40 instances per cell; every stored solve recovered the planted n
    # (the C code checked found == n and [found]P == Q before writing a record; only the instance table of n is kept)
    nchk=0; cells={}; it=iter(D["rows"]); nrows=0
    for b in BITS:
        for p in PS:
            for d in DS:
                cell={}
                for ci in range(5):
                    for t in range(40):
                        Tf,lag,mq=next(it); nrows+=1
                        assert Tf>0 and lag>=0 and mq>=1
                        cell[(ci,t)]={"Tfree":Tf,"T":Tf+lag,"maxq":mq}
                cells[(b,p,d)]=cell
    assert next(it,None) is None
    for k_,n in D["n"].items():
        b,ci,t=map(int,k_.split(",")); c=curves[b][ci]
        assert 0<n<c["r"]; Q=mul(n,tuple(c["P"]),c["a"],c["p"]); assert Q is not None and (Q[1]**2-Q[0]**3-c["a"]*Q[0]-c["b"])%c["p"]==0; nchk+=1
    assert len(D["n"])==600
    out={"ok":True,"curves_certified":ncert,"solves":nrows,"instances":len(D["n"]),"cells":len(cells),"solves_per_cell":200,"points_rechecked":nchk}
    rows=None
    keys=sorted(next(iter(cells.values())))
    assert all(sorted(v)==keys for v in cells.values())     # same instances in every cell: paired
    nk=len(keys)
    verdicts={"support":0,"refute":0,"inconclusive":0}
    for b in BITS:
        for p in PS:
            sq={k:math.sqrt(curves[b][k[0]]["r"]) for k in keys}
            tab={d:([p*cells[(b,p,d)][k]["T"]/sq[k] for k in keys],[p*cells[(b,p,d)][k]["Tfree"]/sq[k] for k in keys],[cells[(b,p,d)][k]["T"]-cells[(b,p,d)][k]["Tfree"] for k in keys],[cells[(b,p,d)][k]["maxq"] for k in keys]) for d in DS}
            for d in DS:
                kk="b%d_p%d_d%d"%(b,p,d); m=mean(tab[d][0]); lo,hi=boot(tab[d][0],b*100+p+d); mf=mean(tab[d][1]); flo,fhi=boot(tab[d][1],b*100+p+d+500)
                out[kk+"_at"]=round(m,3); out[kk+"_at_lo"]=round(lo,3); out[kk+"_at_hi"]=round(hi,3)
                out[kk+"_atfree"]=round(mf,3); out[kk+"_atfree_lo"]=round(flo,3); out[kk+"_atfree_hi"]=round(fhi,3)
                out[kk+"_lag"]=round(mean(tab[d][2]),1); out[kk+"_maxq"]=round(mean(tab[d][3]),1)
            dw=min(DS,key=lambda d:(mean(tab[d][1]),d)); da=min(DS,key=lambda d:(mean(tab[d][0]),d))
            c0="b%d_p%d_"%(b,p); out[c0+"dwork"]=dw; out[c0+"dAT"]=da
            lg=int(round(math.log2(math.sqrt(p)))); lo_h,hi_h=lg-1,lg+1        # hypothesis: d_AT - d_work in [log2(sqrt p)-1, log2(sqrt p)+1]
            rng=random.Random(b*977+p); dws=[];das=[];diffs=[]
            for _ in range(400):
                ii=[int(rng.random()*nk) for _ in range(nk)]
                w=min(DS,key=lambda d:(sum(tab[d][1][i] for i in ii),d)); a=min(DS,key=lambda d:(sum(tab[d][0][i] for i in ii),d))
                dws.append(w); das.append(a); diffs.append(a-w)
            out[c0+"dwork_ci_lo"]=pct(dws,.025); out[c0+"dwork_ci_hi"]=pct(dws,.975); out[c0+"dAT_ci_lo"]=pct(das,.025); out[c0+"dAT_ci_hi"]=pct(das,.975)
            out[c0+"diff"]=da-dw; out[c0+"diff_ci_lo"]=pct(diffs,.025); out[c0+"diff_ci_hi"]=pct(diffs,.975)
            out[c0+"hyp_lo"]=lo_h; out[c0+"hyp_hi"]=hi_h
            # plateau of the work curve: densities whose mean free AT is within 2 standard errors of the minimum
            se=lambda v:(sum((x-mean(v))**2 for x in v)/(len(v)-1))**.5/len(v)**.5
            mn=mean(tab[dw][1]); plate=[d for d in DS if mean(tab[d][1])<=mn+2*se(tab[dw][1])]
            out[c0+"work_plateau_max_d"]=max(plate)
            lo_d,hi_d=out[c0+"diff_ci_lo"],out[c0+"diff_ci_hi"]
            # window test (continuous): the hypothesis puts d_AT in [d_work+lo_h, d_work+hi_h] with d_work = dw; compare the best mean AT_mesh
            # inside that window with the best one among the denser densities (d < dw+lo_h) and the sparser ones (d > dw+hi_h)
            win=[d for d in DS if dw+lo_h<=d<=dw+hi_h]; dense=[d for d in DS if d<dw+lo_h]; sparse=[d for d in DS if d>dw+hi_h]
            gaps_dense=[]; gaps_sparse=[]
            rng3=random.Random(b*313+p)
            for _ in range(400):
                ii=[int(rng3.random()*nk) for _ in range(nk)]
                mw=min(sum(tab[d][0][i] for i in ii) for d in win)/nk
                if dense: gaps_dense.append(mw-min(sum(tab[d][0][i] for i in ii) for d in dense)/nk)
                if sparse: gaps_sparse.append(mw-min(sum(tab[d][0][i] for i in ii) for d in sparse)/nk)
            bw=min(win,key=lambda d:mean(tab[d][0]))
            gd=mean(tab[bw][0])-min(mean(tab[d][0]) for d in dense) if dense else 0.0
            out[c0+"win_best_d"]=bw; out[c0+"win_gap_vs_denser"]=round(gd,3)
            if dense: out[c0+"win_gap_vs_denser_lo"]=round(pct(gaps_dense,.025),3); out[c0+"win_gap_vs_denser_hi"]=round(pct(gaps_dense,.975),3)
            if sparse: out[c0+"win_gap_vs_sparser_lo"]=round(pct(gaps_sparse,.025),3)
            dense_better=bool(dense) and pct(gaps_dense,.025)>0
            sparse_better=bool(sparse) and pct(gaps_sparse,.025)>0
            dense_worse=(not dense) or pct(gaps_dense,.975)<0
            sparse_worse=(not sparse) or pct(gaps_sparse,.975)<0
            v="refute" if (dense_better or sparse_better) else ("support" if (dense_worse and sparse_worse) else "inconclusive")
            out[c0+"verdict"]=v; verdicts[v]+=1
            out[c0+"min_at_mesh"]=round(mean(tab[da][0]),3); out[c0+"min_at_free"]=round(mean(tab[dw][1]),3)
    for k_,v in verdicts.items(): out["cells_"+k_]=v
    # pooled over the three sizes: window-vs-denser gap in AT/sqrt(r), the same resample scheme per size, averaged over sizes
    for p in PS:
        lg=int(round(math.log2(math.sqrt(p)))); win=[d for d in DS if lg-1<=d<=lg+1]; dense=[d for d in DS if d<lg-1]; sparse=[d for d in DS if d>lg+1]
        data={}
        for b in BITS:
            sq={k:math.sqrt(curves[b][k[0]]["r"]) for k in keys}
            data[b]={d:[p*cells[(b,p,d)][k]["T"]/sq[k] for k in keys] for d in DS}
        rng4=random.Random(p*7); gd=[]; gs=[]
        for _ in range(400):
            td=0.0; ts=0.0
            for b in BITS:
                ii=[int(rng4.random()*nk) for _ in range(nk)]
                mw=min(sum(data[b][d][i] for i in ii) for d in win)/nk
                td+=mw-min(sum(data[b][d][i] for i in ii) for d in dense)/nk
                ts+=mw-min(sum(data[b][d][i] for i in ii) for d in sparse)/nk
            gd.append(td/3); gs.append(ts/3)
        pt=sum(min(mean(data[b][d]) for d in win)-min(mean(data[b][d]) for d in dense) for b in BITS)/3
        out["pooled_p%d_gap_vs_denser"%p]=round(pt,3); out["pooled_p%d_gap_vs_denser_lo"%p]=round(pct(gd,.025),3); out["pooled_p%d_gap_vs_denser_hi"%p]=round(pct(gd,.975),3)
        out["pooled_p%d_gap_vs_sparser_hi"%p]=round(pct(gs,.975),3)
        out["pooled_p%d_verdict"%p]="refute" if pct(gd,.025)>0 else "inconclusive"
        out["pooled_p%d_window"%p]="[%d,%d]"%(lg-1,lg+1)
    # independent plain-Python mesh simulation (24-bit curves, g=4, several densities)
    import gen24
    for c in gen24.CURVES: certify(c)
    okp=True; lagok=True; res={}
    for ci,c in enumerate(gen24.CURVES):
        for d in (0,1,2,3,4,6):
            for t in range(3):
                n,f,T,Tf,hops,mq=sim(c,4,d,100*ci+10*d+t); okp=okp and f==n; lagok=lagok and 0<Tf<=T
                res.setdefault(d,[]).append((16*T/math.sqrt(c["r"]),16*Tf/math.sqrt(c["r"])))
    out["py_solves"]=sum(len(v) for v in res.values()); out["py_all_ok"]=okp; out["py_free_le_mesh"]=lagok
    for d,v in sorted(res.items()): out["py_g4_d%d_at"%d]=round(mean([x[0] for x in v]),2); out["py_g4_d%d_atfree"%d]=round(mean([x[1] for x in v]),2)
    out["ok"]=bool(okp and lagok)
    print(json.dumps(out,sort_keys=True,separators=(",",":")))
if __name__=="__main__": main()
