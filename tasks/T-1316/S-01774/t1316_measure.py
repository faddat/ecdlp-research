#!/usr/bin/env python3
"""T-1316: fixed degree<=3 coordinate-predicate measurements on 24/28/32-bit curves.
Zero sets of predicates are generated exactly as unions of secant lines (degree 1,2,3).
Pure stdlib, deterministic seeds.
"""
import json,math,random,time

CURVES={
24: dict(p=16777213,b=1394026,r=16770451,P=[15216488,5912187]),
28: dict(p=268435147,b=109223235,r=268402669,P=[41696324,160333878]),
32: dict(p=4294966981,b=1262420551,r=4294939651,P=[3659832132,1812025548])}

def inv(a,p): return pow(a,-1,p)
def add(P,Q,p):
    if P is None:return Q
    if Q is None:return P
    x1,y1=P;x2,y2=Q
    if x1==x2:
        if (y1+y2)%p==0:return None
        m=3*x1*x1*inv((2*y1)%p,p)%p
    else: m=(y2-y1)*inv((x2-x1)%p,p)%p
    x3=(m*m-x1-x2)%p
    return x3,(m*(x1-x3)-y1)%p
def mul(k,P,p):
    R=None
    while k:
        if k&1:R=add(R,P,p)
        P=add(P,P,p);k>>=1
    return R

def make_line(p,A,B):
    x1,y1=A;x2,y2=B
    if x1==x2: return None
    m=(y2-y1)*inv((x2-x1)%p,p)%p      # line: y = m*x + c
    c=(m*x1-y1)%p                  # y - m*x + c = 0, c=m*x1-y1
    x3=(m*m-x1-x2)%p
    y3=(m*(x3-x1)+y1)%p
    # zero set represented as coefficients (a,b,c) for a*x+b*y+c=0: (-m,1,c)
    return [-m%p,1,c], {A,B,(x3,y3)}

def build_family(r,p,P,seed):
    rng=random.Random(seed); fam=[]
    for D,npred in [(1,8),(2,4),(3,4)]:
        for j in range(npred):
            factors=[]; zeros=set()
            while len(factors)<D:
                A=mul(rng.randrange(1,r),P,p); B=mul(rng.randrange(1,r),P,p)
                if A is None or B is None or A==B: continue
                L,z=make_line(p,A,B)
                if L is None: continue
                factors.append(L); zeros|=z
            for (xx,yy) in zeros:
                assert any((a*xx+b*yy+cc)%p==0 for a,b,cc in factors),(p,factors,xx,yy)
            fam.append({'id':f'D{D}_{j}','D':D,'factors':factors,'zero_points':[[x,y] for x,y in sorted(zeros)],'zero_count':len(zeros)})
    return fam

def eval_family(pt,fam,p):
    x,y=pt; return [any((a*x+b*y+c)%p==0 for a,b,c in f['factors']) for f in fam]

def run():
    out={'grid':{'bits':[24,28,32]},'trials':20000,'curves':{}}
    for bits,cv in CURVES.items():
        p,r,P=cv['p'],cv['r'],tuple(cv['P'])
        fam=build_family(r,p,P,0x131600+bits)
        # exact zero counts and R30.1 structural checks
        for f in fam: assert f['zero_count']<=3*f['D']
        rng=random.Random(0x1316a0+bits); counts=[0]*len(fam)
        for j in range(out['trials']):
            pt=mul(rng.randrange(1,r),P,p)
            ev=eval_family(pt,fam,p)
            for i,v in enumerate(ev):
                if v: counts[i]+=1
        for f,cnt in zip(fam,counts):
            f['sample_count']=cnt
            f['sample_prob']=cnt/out['trials']
            f['analytic_zero_prob']=f['zero_count']/r
            f['pair_both_zero']=f['zero_count']*(f['zero_count']-1)/(r*(r-1))
            f['bias_vs_R301_bound']=3*f['D']/r
        out['curves'][str(bits)]={'p':p,'b':cv['b'],'r':r,'P':list(P),'family':fam,
            'zero_count_max':max(f['zero_count'] for f in fam),
            'total_zero_events_sample':sum(counts)}
    # adaptive bound vs rho
    from math import sqrt
    tab={}
    for bits in (24,28,32):
        r=CURVES[bits]['r']; rows=[]
        for t in (10,100,1000):
            N=1+sum(min(9,2**j) for j in range(t))
            rows.append({'t':t,'N_bound':N,'succ_bound':N/r})
        rh=sqrt(math.pi*r/12); tro=int(rh)
        Nrho=1+sum(min(9,2**j) for j in range(tro))
        need=(r//2+20+8)//9
        rows.append({'rho_expected_additions_50pct':rh,'t_at_rho':tro,'bound_success_at_rho':Nrho/r,'t_for_bound_half':need,'ratio_needed_over_rho':need/rh})
        tab[str(bits)]=rows
    out['adaptive_bound_vs_rho']=tab
    out['ok']=True
    json.dump(out,open('t1316_results.json','w'),separators=(',',':'))
    for bits,c in out['curves'].items():
        print(bits,'n_family',len(c['family']),'zero max',c['zero_count_max'],'sample events',c['total_zero_events_sample'])
    print('done')
if __name__=='__main__': run()
