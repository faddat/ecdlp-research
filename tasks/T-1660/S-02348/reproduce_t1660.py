#!/usr/bin/env python3
"""T-1660 reproduce script (stdlib only, <120 s, deterministic seed).
1) Re-certifies the 40 T-1596 curves (p,r prime, P on y^2=x^3+b, [r]P=O).
2) Re-verifies every reported k by [k]P == Q with Q recomputed from planted k.
3) Recomputes per (size, DB, rule): additions/sqrt(r), DPs per solve, restarts
   per solve, censored count, cycle events per 1e5 additions by lag, and the
   deterministic/random ratio per (size, DB) with cluster-by-curve bootstrap
   95% CIs (ratios of sums over paired instances).
Final line: ECDLP_RESULT_JSON {...}
"""
import glob, json, math, os, random, re, sys
from collections import defaultdict

BS = 3000
def add(P,Q,p):
    if P is None: return Q
    if Q is None: return P
    if P[0]==Q[0]:
        if (P[1]+Q[1])%p==0: return None
        m=3*P[0]*P[0]*pow(2*P[1],-1,p)%p
    else:
        m=(Q[1]-P[1])*pow(Q[0]-P[0],-1,p)%p
    x=(m*m-P[0]-Q[0])%p
    return (x,(m*(P[0]-x)-P[1])%p)
def mul(k,P,p):
    R=None;A=P
    while k:
        if k&1: R=add(R,A,p)
        A=add(A,A,p);k>>=1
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
        ok=False
        for _ in range(s-1):
            x=x*x%n
            if x==n-1: ok=True;break
        if not ok: return False
    return True

def main():
    curves={}
    for l in open('curves.txt'):
        f=list(map(int,l.split())); curves[f[0]]=f[1:]
    insts=[list(map(int,l.split())) for l in open('inst.txt') if l.strip()]
    bad=0; total=0; ncur=0
    for cid,(p,b,r,Px,Py) in curves.items():
        if not (isprime(p) and isprime(r)): bad+=1
        if mul(r,(Px,Py),p) is not None: bad+=1
        ncur+=1
    cells=defaultdict(list)
    for path in sorted(glob.glob('runs/f*_DB*_*.txt')):
        m=re.search(r'f(\d+)_DB(\d+)_(d|r)\.txt$',path)
        if not m: continue
        first,DB,rule=int(m.group(1)),int(m.group(2)),m.group(3)
        size=44 if first==0 else 48
        for line in open(path):
            f=list(map(int,line.split()))
            if len(f)!=11: bad+=1; continue
            gi,k,adds,capped,rest,use,c2,c3,c4,c5,dp=f
            if k==0:
                if not capped: bad+=1
                cells[(size,DB,rule)].append(dict(gi=gi,k=0,adds=adds,capped=1,rest=rest,
                    use=use,c2=c2,c3=c3,c4=c4,c5=c5,dp=dp,r=curves[insts[gi][0]][2],cid=insts[gi][0]))
                total+=1
                continue
            cid=insts[gi][0]
            p=curves[cid][0]; Px=curves[cid][3]; Py=curves[cid][4]
            Q=mul(insts[gi][1],(Px,Py),p)
            if mul(k,(Px,Py),p)!=Q: bad+=1
            total+=1
            cells[(size,DB,rule)].append(dict(gi=gi,k=k,adds=adds,capped=capped,rest=rest,
                use=use,c2=c2,c3=c3,c4=c4,c5=c5,dp=dp,r=r,cid=cid))
    rnd=random.Random(20261219)
    res={}
    dbs={44:[6,8,10,12,14],48:[8,10,12,14,16]}
    for size in (44,48):
        for DB in dbs[size]:
            ent={}
            for rule in ('d','r'):
                rows=cells[(size,DB,rule)]
                solved=[x for x in rows if x['k']!=0]
                capped=sum(x['capped'] for x in rows)
                mean=lambda d: sum(d)/len(d) if d else 0
                ent[rule]=dict(
                    n=len(rows), solved=len(solved), censored=capped,
                    mean_additions_over_sqrtr=round(mean([x['adds']/math.isqrt(x['r']) for x in solved]),4),
                    mean_dps=round(mean([x['dp'] for x in solved]),1),
                    mean_restarts=round(mean([x['rest'] for x in solved]),2),
                    useless=sum(x['use'] for x in solved),
                    cycle_events_per_1e5={str(L): round(sum(x['c%d'%L] for x in solved)/max(1,sum(x['adds'] for x in solved))*1e5,2)
                                          for L in (2,3,4,5)})
            drows=cells[(size,DB,'d')]; rrows=cells[(size,DB,'r')]
            dby={x['gi']:x for x in drows if x['k']!=0}
            rby={x['gi']:x for x in rrows if x['k']!=0}
            gis=sorted(set(dby)&set(rby))
            num=sum(dby[g]['adds']/math.isqrt(dby[g]['r']) for g in gis)
            den=sum(rby[g]['adds']/math.isqrt(rby[g]['r']) for g in gis)
            ratio=num/den if den else float('nan')
            cids={x['gi']:x['cid'] for x in drows}
            cl=defaultdict(list)
            for i,g in enumerate(gis): cl[cids[g]].append(i)
            clusters=list(cl.values())
            nums=[dby[g]['adds']/math.isqrt(dby[g]['r']) for g in gis]
            dens=[rby[g]['adds']/math.isqrt(rby[g]['r']) for g in gis]
            vals=[]
            for _ in range(BS):
                nv=0.0;dv=0.0
                for _c in range(len(clusters)):
                    p=clusters[rnd.randrange(len(clusters))]
                    for i in p: nv+=nums[i]; dv+=dens[i]
                vals.append(nv/dv if dv else float('nan'))
            vals.sort()
            ent['ratio_det_random']=round(ratio,4)
            ent['ratio_ci95']=[round(vals[int(0.025*BS)],4),round(vals[int(0.975*BS)],4)]
            ent['paired_instances']=len(gis)
            res['s%d_DB%d'%(size,DB)]=ent
    out=dict(curves_certified=ncur, bad=bad, total_checked=total, cells=res)
    print(json.dumps(out))
    print("ECDLP_RESULT_JSON "+json.dumps(out))
    sys.exit(1 if bad else 0)
if __name__=='__main__':
    main()
