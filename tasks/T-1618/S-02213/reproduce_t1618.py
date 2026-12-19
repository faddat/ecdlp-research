#!/usr/bin/env python3
"""T-1618 reproduce script (stdlib only, <120 s).
1) Re-verifies every reported k by [k]P == Q in pure Python.
2) Recomputes the cell statistics and bootstrap CIs.
Final line: ECDLP_RESULT_JSON {...} (expected summary).
"""
import glob, json, math, random, re, sys
from collections import defaultdict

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
    R=None; A=P
    while k:
        if k&1: R=add(R,A,p)
        A=add(A,A,p); k>>=1
    return R

BASE={44:10,48:12}
BS=3000

def main():
    curves={}
    for line in open('curves.txt'):
        f=list(map(int,line.split())); curves[f[0]]=f[:8]
    insts={}
    for gi,line in enumerate(open('inst.txt')):
        f=list(map(int,line.split())); insts[gi]=f
    r_by={}; cid_by={}
    for gi,(cid,k) in insts.items():
        cid_by[gi]=cid; r_by[gi]=curves[cid][3]
    Qcache={}
    bad=0; total=0
    cells=defaultdict(list)
    for path in glob.glob('runs/cell_f*.txt')+glob.glob('runs/part_f*.txt'):
        m=re.search(r'(?:cell|part)_f(\d+)_J(\d+)_DB(\d+)\.txt',path)
        first,J,DB=int(m.group(1)),int(m.group(2)),int(m.group(3))
        size=44 if first==0 else 48
        for line in open(path):
            f=list(map(int,line.split()))
            if len(f)!=12: continue
            gi,j,k,adds,capped,rest,use,c2,c3,c4,win,dp=f
            if j!=J: bad+=1; continue
            if k==0: bad+=1
            else:
                cid=insts[gi][0]
                p=curves[cid][1]; Px=curves[cid][4]; Py=curves[cid][5]
                Q=Qcache.get(gi) or mul(insts[gi][1],(Px,Py),p)
                Qcache[gi]=Q
                if mul(k,(Px,Py),p)!=Q: bad+=1
            total+=1
            cells[(size,J,DB)].append(dict(gi=gi,k=k,adds=adds,capped=capped,
                use=use,c2=c2,c3=c3,c4=c4,dp=dp,r=r_by[gi],cid=cid))
    rnd=random.Random(20261219)
    res={}
    for (size,J,DB),rows in sorted(cells.items()):
        solved=[x for x in rows if x['k']!=0]
        mean=lambda d: sum(d)/len(d)
        perf=[x['adds']/math.isqrt(x['r']) for x in solved]
        base=cells[(size,J,BASE[size])]
        bsolved=[x for x in base if x['k']!=0]
        bperf={x['gi']:x['adds']/math.isqrt(x['r']) for x in bsolved}
        bygi={x['gi']:x for x in solved}
        gis=sorted(set(bygi)&set(bperf))
        num=[bygi[g]['adds']/math.isqrt(bygi[g]['r']) for g in gis]
        den=[bperf[g] for g in gis]
        tot=sum(num)/sum(den)
        cidof={x['gi']:x['cid'] for x in solved}
        cl=defaultdict(list)
        for i,g in enumerate(gis): cl[cidof[g]].append(i)
        clusters=list(cl.values())
        vals=[]
        for _ in range(BS):
            numv=0.0; denv=0.0
            for _c in range(len(clusters)):
                p=clusters[rnd.randrange(len(clusters))]
                for i in p:
                    numv+=num[i]; denv+=den[i]
            vals.append(numv/denv)
        vals.sort()
        steps=sum(x['adds'] for x in solved)
        res[f"s{size}_J{J}_DB{DB}"]=dict(
            n=len(rows), solved=len(solved),
            capped=sum(x['capped'] for x in rows),
            mean_additions_over_sqrtr=round(mean(perf),4),
            ratio_vs_baseline=round(tot,4),
            ratio_ci95=[round(vals[int(0.025*BS)],4),round(vals[int(0.975*BS)],4)],
            mean_dp_table=round(mean([x['dp'] for x in solved]),1),
            useless_collisions=sum(x['use'] for x in solved),
            cycle_events_per_1e5={str(L): round(sum(x[f'c{L}'] for x in solved)/steps*1e5,3)
                                  for L in (2,3,4)})
    out=dict(bad=bad,total_checked=total,cells=res)
    print(json.dumps(out))
    print("ECDLP_RESULT_JSON "+json.dumps(out))
    sys.exit(1 if bad else 0)

if __name__=='__main__':
    main()
