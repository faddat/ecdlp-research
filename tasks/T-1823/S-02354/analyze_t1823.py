#!/usr/bin/env python3
"""T-1823 verifier: certifies curves, checks every solve [k]P==Q, computes analytic wasted trail length W per rule and tests additions = B + K*W."""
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
inst={};rows=[];sec=None
for ln in txt:
    if not ln: continue
    if ln[0]=='@': sec=ln[1:].split(); continue
    t=ln.split()
    if sec[0]=='inst': inst[int(t[0])]=[int(x) for x in t]
    else:
        t[10]='0'; rows.append((sec[1],int(sec[2]),[int(x) for x in t]))
certc={};nc=0
for idx,f in inst.items():
    _,p,a,r,px,py,qx,qy,seed,b=f
    if (p,b) not in certc:
        assert isprime(p) and isprime(r) and abs(p+1-r)<=2*math.isqrt(p)+2
        assert (py*py-px**3-a*px-b)%p==0 and mul(r,(px,py),a,p) is None
        certc[(p,b)]=len(certc)
    assert (qy*qy-qx**3-a*qx-b)%p==0
cell={};ver=0
for arm,db,f in rows:
    idx=f[0]; _,p,a,r,px,py,qx,qy,seed,b=inst[idx]
    assert f[4]==r and f[3]==db
    k=f[11]; ok=k>=0 and mul(k,(px,py),a,p)==(qx,qy); ver+=ok
    cell.setdefault((arm,db),[]).append(dict(idx=idx,cu=certc[(p,b)],ok=ok,adds=f[5],r=r,ncyc=f[31],ntr=f[29],nbrk=f[30],tesc=f[37],tclean=f[38],tcap=f[36],pesc=f[33],pclean=f[34],pcap=f[32]))
A=2;J=256
def waste(rule,db,gam):
    lam=2.0**-db
    # wasted = E[L*1{L>tau}] = E[(tau+1/lam)e^{-lam tau}]
    if rule in ('G','I'):
        return gam/(gam+lam)**2+gam/(lam*(gam+lam))
    T={'P512':512,'P1024':1024}[rule]; s=gam+lam
    part=gam*((1/s**2)*(1-math.exp(-s*T)*(1+s*T))+(1/(lam*s))*(1-math.exp(-s*T)))
    return part+math.exp(-gam*T)*(T+1/lam)*math.exp(-lam*T)
rules=('G','I','P512','P1024'); dbs=(10,12,14)
rnd=random.Random(1823)
def cellstat(rs): return sum(x['adds'] for x in rs)/len(rs)
def fit(Bv,means,Wd,rl):
    # K_rule: through-origin LS of (mean-B) on W over the 3 DB cells; K_shared over all 12
    Ks={};num=den=0
    for rule in rl:
        n=sum((means[(rule,d)]-Bv[d])*Wd[(rule,d)] for d in dbs); dd=sum(Wd[(rule,d)]**2 for d in dbs)
        Ks[rule]=n/dd; num+=n; den+=dd
    return Ks,num/den
def evaluate(sel,gamma_mode):
    # sel: dict (arm,db)->list of rows
    means={k:cellstat(v) for k,v in sel.items()}
    Bv={d:means[('Z16',d)] for d in dbs}
    Wd={}
    for rule in rules:
        for d in dbs:
            gam=1/(A*J) if gamma_mode=='nominal' else sum(x['ncyc'] for x in sel[(rule,d)])/sum(x['adds'] for x in sel[(rule,d)])
            Wd[(rule,d)]=waste(rule,d,gam)
    Ks,Ksh=fit(Bv,means,Wd,rules)
    return means,Bv,Wd,Ks,Ksh
def curve_boot(B=1000):
    cus=sorted({x['cu'] for v in cell.values() for x in v}); out=[]
    for _ in range(B):
        pick=[rnd.choice(cus) for _ in cus]
        sel={}
        for k,v in cell.items():
            byc={}
            for x in v: byc.setdefault(x['cu'],[]).append(x)
            sel[k]=[x for c in pick for x in byc.get(c,[])]
        out.append(sel)
    return out
print('verified solves',ver,'of',len(rows),'curves certified',len(certc))
for k in sorted(cell): print(k,'n',len(cell[k]),'solved',sum(x['ok'] for x in cell[k]))
res={}
for gm in ('nominal','measured'):
    means,Bv,Wd,Ks,Ksh=evaluate(cell,gm)
    bs=[evaluate(s,gm) for s in curve_boot()]
    def ci(vals): v=sorted(vals); return v[25],v[974]
    print('--- gamma =',gm)
    print('B(DB):',{d:round(Bv[d]) for d in dbs})
    for rule in rules:
        print(rule,'K=%.1f [%.1f,%.1f]'%(Ks[rule],*ci([b[3][rule] for b in bs])),' W:',{d:round(Wd[(rule,d)],1) for d in dbs})
    print('K_shared=%.1f [%.1f,%.1f]'%(Ksh,*ci([b[4] for b in bs])))
    print('cell: mean adds [CI], fitted B+Ksh*W, covered?, fit/mean, ratio to B (sqrt(1+x) form pred)')
    ncov=0
    for rule in rules:
        for d in dbs:
            lo,hi=ci([b[0][(rule,d)] for b in bs]); fit_=Bv[d]+Ksh*Wd[(rule,d)]; cov=lo<=fit_<=hi; ncov+=cov
            x=2**d/(A*J); print(' ',rule,d,'mean %.0f [%.0f,%.0f] fit %.0f %s fit/mean %.3f  mean/B %.3f sqrt(1+x) %.3f'%(means[(rule,d)],lo,hi,fit_,'covered' if cov else 'MISSED',fit_/means[(rule,d)],means[(rule,d)]/Bv[d],math.sqrt(1+x)))
    if gm=='nominal':
        print('alternative: cost/B vs usable-fraction law f^-1/2, f = P(DP before first break) (index+1 treated as f=1, merge-preserving)')
        for rule in rules:
            for d in dbs:
                lam=2.0**-d; gam=1/(A*J)
                if rule=='G': f=lam/(lam+gam)
                elif rule=='I': f=1.0
                else:
                    T={'P512':512,'P1024':1024}[rule]; f=lam/(lam+gam)*(1-math.exp(-(lam+gam)*T))
                rr=[b[0][(rule,d)]/b[1][d]*f**0.5 for b in bs]; lo,hi=ci(rr)
                print('  %s %d f=%.4f  (cost/B)*sqrt(f) = %.3f [%.3f,%.3f]'%(rule,d,f,means[(rule,d)]/Bv[d]*f**0.5,lo,hi))
    # pairwise K differences
    pairs=[]
    for i,a in enumerate(rules):
        for b in rules[i+1:]:
            lo,hi=ci([bb[3][a]-bb[3][b] for bb in bs]); pairs.append((a,b,Ks[a]-Ks[b],lo,hi,lo>0 or hi<0))
    for a,b,dv,lo,hi,sig in pairs: print('  K(%s)-K(%s)=%.1f [%.1f,%.1f] %s'%(a,b,dv,lo,hi,'DIFFER' if sig else 'ok'))
    res[gm]=dict(covered=ncov,pairs_differ=sum(p[5] for p in pairs),K_shared=round(Ksh,1))
print('RESULT',json.dumps({'verified':ver,'rows':len(rows),'curves':len(certc),'nominal':res['nominal'],'measured':res['measured']},sort_keys=True))
