#!/usr/bin/env python3
"""Stdlib verifier for T-1767: mixed escape rule (random branch with probability q, otherwise index+1) in the negation-map DP walk, 44-bit j=0 curves.
Re-certifies the 20 curves, regenerates every planted scalar and checks found == n, recomputes costs (additions / sqrt r), cluster bootstrap over curves,
random-branch fractions, cap-event counts and the chi-squared tests, and prints one JSON line."""
import base64, gzip, json, math, os, random
H = os.path.dirname(os.path.abspath(__file__)); M64 = (1 << 64) - 1
def isprime(n):
    if n < 2: return False
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % q == 0: return n == q
    d = n-1; s = 0
    while d % 2 == 0: d //= 2; s += 1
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
    p,b,r,P,beta,lam=c["p"],c["b"],c["r"],tuple(c["P"]),c["beta"],c["lam"]
    assert isprime(p) and isprime(r) and p%3==1 and (P[1]**2-P[0]**3-b)%p==0
    assert abs(p+1-r)<=2*math.isqrt(p)+1 and r>4*math.isqrt(p)+2 and mul(r,P,p) is None
    assert (beta*beta+beta+1)%p==0 and (lam*lam+lam+1)%r==0 and mul(lam,P,p)==((beta*P[0])%p,P[1])
def planted_n(r,seed,t):
    s=(seed*0xD1B54A32D192ED03 ^ ((t+1)*0x9E3779B97F4A7C15&M64))&M64
    s=(s+0x9E3779B97F4A7C15)&M64; z=s; z=((z^(z>>30))*0xBF58476D1CE4E5B9)&M64; z=((z^(z>>27))*0x94D049BB133111EB)&M64; z^=z>>31
    return 1+z%(r-1)
def main():
    curves=json.load(open(os.path.join(H,"curves44.json")))
    for c in curves: certify(c)
    D=json.loads(gzip.decompress(base64.b64decode(open(os.path.join(H,"data.b64")).read())))
    N=len(D["J"]); mism=0
    for i in range(N):
        c=curves[D["curve"][i]]
        if planted_n(c["r"],44000+D["curve"][i]+1,D["inst"][i])!=D["n"][i] or D["found"][i]!=D["n"][i] or D["ok"][i]!=1: mism+=1
    cells={}
    for i in range(N):
        k=(D["J"][i],D["db"][i],D["q"][i]); c=cells.setdefault(k,{"S":{},"n":{},"er":0,"ed":0,"ab":0,"cnt":0,"cyc2":0,"cyc3":0,"cyc4":0})
        cu=D["curve"][i]; sr=math.sqrt(curves[cu]["r"])
        c["S"][cu]=c["S"].get(cu,0.0)+D["a16"][i]*16/sr; c["n"][cu]=c["n"].get(cu,0)+1
        c["er"]+=D["er"][i]; c["ed"]+=D["ed"][i]; c["ab"]+=D["ab"][i]; c["cnt"]+=1
        c["cyc2"]+=D["cyc2"][i]; c["cyc3"]+=D["cyc3"][i]; c["cyc4"]+=D["cyc4"][i]
    B=2000; rng=random.Random(1767); cu=list(range(len(curves)))
    boots=[[rng.choice(cu) for _ in cu] for _ in range(B)]
    sq=math.sqrt(math.pi/4); out={"runs":N,"mismatches":mism,"curves":len(curves)}
    for (J,db) in sorted({k[:2] for k in cells}):
        x=2**db/(2*J); qs=sorted(k[2] for k in cells if k[:2]==(J,db)); rows=[]
        c0=cells[(J,db,0)]; cost0=sum(c0["S"].values())/sum(c0["n"].values())
        for q in qs:
            c=cells[(J,db,q)]; S,n=c["S"],c["n"]; pt=sum(S.values())/sum(n.values())
            bs=sorted(sum(S[i] for i in b)/sum(n[i] for i in b) for b in boots)
            sd=(sum((v-pt)**2 for v in bs)/B)**.5
            rel=sorted(sum(S[i] for i in b)/sum(n[i] for i in b)/(sum(c0["S"][i] for i in b)/sum(c0["n"][i] for i in b)) for b in boots)
            rows.append((q/1000,pt,bs[int(.025*B)],bs[int(.975*B)],sd,pt/cost0,rel[int(.025*B)],rel[int(.975*B)],c["er"]/max(1,c["er"]+c["ed"]),c["ab"],c["cnt"]))
        tag="J%d_DB%d"%(J,db)
        m1=lambda q:sq*math.sqrt(1+q*x)
        m4=lambda q:sq*math.sqrt(1+x*(1-(1-q)**2))
        step=lambda q:sq if q==0 else sq*math.sqrt(1+x)
        wts=[1/r[4]**2 for r in rows]; cm=sum(w*r[1] for w,r in zip(wts,rows))/sum(wts)
        chi=lambda f:sum(((r[1]-f(r[0]))/r[4])**2 for r in rows)
        out[tag]={"x":x,"chi2_sqrt_1_plus_qx":round(chi(m1),1),"chi2_step_in_x_alone":round(chi(step),1),"chi2_constant_1_param":round(sum(((r[1]-cm)/r[4])**2 for r in rows),1),
                  "chi2_sqrt_1_plus_x_1_minus_1minusq_sq":round(chi(m4),1),"df":len(rows)}
        for r in rows:
            k="q%03d"%round(r[0]*1000)
            out[tag][k]={"cost":round(r[1],3),"ci":[round(r[2],3),round(r[3],3)],"rel_to_q0":round(r[5],3),"rel_ci":[round(r[6],3),round(r[7],3)],"pred_rel_qx":round(math.sqrt(1+r[0]*x),3),
                         "pred_rel_posthoc":round(math.sqrt(1+x*(1-(1-r[0])**2)),3),"random_fraction":round(r[8],4),"cap_aborts":r[9],"solves":r[10]}
    # collapse test at equal q*x = 8: (J=256, q=1, x=8) against (J=64, q=0.25, x=32)
    a=out["J256_DB12"]["q1000"]; b=out["J64_DB12"]["q250"]
    out["collapse_qx8"]={"rel_x8_q1":a["rel_to_q0"],"rel_x32_q025":b["rel_to_q0"]}
    flat={}
    def fl(d,pre):
        for k,v in d.items():
            if isinstance(v,dict): fl(v,pre+k+"_")
            elif isinstance(v,list): flat[pre+k]=v
            else: flat[pre+k]=v
    fl(out,"")
    print(json.dumps(flat,sort_keys=True,separators=(",",":")))
main()
