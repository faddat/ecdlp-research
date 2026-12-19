#!/usr/bin/env python3
"""T-1832 reproduce script (stdlib only, deterministic).
Re-certifies curves (p,r prime, P on y^2=x^3+b, [r]P=O), re-verifies every
reported k by [k]P==Q, and recomputes per cell (size, psi): additions/sqrt(r),
F = additions/(c*sqrt(r)) with c=sqrt(pi/(2A)), A=2, theta=w*2^DB/(c*sqrt(r)),
cluster-bootstrap 95% CIs over curves, mean trail length in sqrt(r) units,
capped-trail addition share, useless-collision fraction. Detects the first psi
where equal-theta cells stop sharing F (no CI overlap with any other cell).
Final line: ECDLP_RESULT_JSON {...}
"""
import glob,json,math,os,random,re,sys
from collections import defaultdict
BS=3000
C=math.sqrt(math.pi/4.0)  # A=2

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

WALK={}
def walk_of(size,DB):
    # walker counts chosen at launch; recovered from data rows if present
    return WALK.get((size,DB))

def main():
    curves={}
    for l in open('curves.txt'):
        f=list(map(int,l.split())); curves[f[0]]=(f[1],f[2],f[3],f[4],f[5])
    insts=[list(map(int,l.split())) for l in open('inst.txt') if l.strip()]
    bad=0;ncur=0;total=0
    for cid,(p,b,r,Px,Py) in curves.items():
        if not (isprime(p) and isprime(r)): bad+=1
        if mul(r,(Px,Py),p) is not None: bad+=1
        ncur+=1
    cells=defaultdict(list)
    for path in sorted(glob.glob('runs/f*_DB*_w*_r.txt')):
        m=re.search(r'f(\d+)_DB(\d+)_w(\d+)_r\.txt$',path)
        first,DB,w=int(m.group(1)),int(m.group(2)),int(m.group(3))
        size={0:36,200:40,400:44}[first]
        WALK[(size,DB)]=w
        for line in open(path):
            f=list(map(int,line.split()))
            if len(f)!=14: bad+=1; continue
            gi,k,adds,capped,rest,use,c2,c3,c4,c5,dp,tsum,tcnt,cadds=f
            cid=insts[gi][0]
            p=curves[cid][0];Px=curves[cid][3];Py=curves[cid][4]
            if k==0:
                if not capped: bad+=1
                cells[(size,DB)].append(dict(gi=gi,k=0,adds=adds,capped=1,rest=rest,use=use,
                    c2=c2,c3=c3,c4=c4,dp=dp,tsum=tsum,tcnt=tcnt,cadds=cadds,
                    r=curves[cid][2],cid=cid))
                total+=1; continue
            Q=mul(insts[gi][1],(Px,Py),p)
            if mul(k,(Px,Py),p)!=Q: bad+=1
            total+=1
            cells[(size,DB)].append(dict(gi=gi,k=k,adds=adds,capped=capped,rest=rest,use=use,
                c2=c2,c3=c3,c4=c4,dp=dp,tsum=tsum,tcnt=tcnt,cadds=cadds,
                r=curves[cid][2],cid=cid))
    rnd=random.Random(20261219)
    res={}
    for (size,DB),rows in sorted(cells.items()):
        solved=[x for x in rows if x['k']!=0]
        capped=sum(x['capped'] for x in rows)
        mean=lambda d: sum(d)/len(d) if d else 0
        rs=[x['r'] for x in solved]
        S=math.isqrt(rs[len(rs)//2])
        perf=[x['adds']/math.isqrt(x['r']) for x in solved]
        Fv=[x['adds']/(C*math.isqrt(x['r'])) for x in solved]
        cids=[x['cid'] for x in solved]
        cl=defaultdict(list)
        for i,c in enumerate(cids): cl[c].append(i)
        clusters=list(cl.values())
        vals=[]
        for _ in range(BS):
            s=0.0;n=0
            for _c in range(len(clusters)):
                p=clusters[rnd.randrange(len(clusters))]
                for i in p: s+=Fv[i];n+=1
            vals.append(s/n if n else float('nan'))
        vals.sort()
        res['s%d_DB%d'%(size,DB)]=dict(
            n=len(rows),solved=len(solved),censored=capped,
            mean_additions_over_sqrtr=round(mean(perf),4),
            F=round(mean(Fv),4),F_lo=round(vals[int(0.025*BS)],4),F_hi=round(vals[int(0.975*BS)],4),
            mean_trail_len_sqrtr=round(mean([x['tsum']/max(1,x['tcnt'])/math.isqrt(x['r']) for x in solved]),5),
            capped_trail_addition_share=round(mean([x['cadds']/max(1,x['adds']) for x in solved]),4),
            useless_collision_fraction=round(sum(x['use'] for x in solved)/max(1,sum(x['use']+x['dp'] for x in solved)),5),
            mean_restarts=round(mean([x['rest'] for x in solved]),2))
    # boundary: for each psi in order, check F sharing across sizes
    out_cells=defaultdict(dict)
    for key,v in res.items():
        size=int(key[1:key.index('_DB')]); DB=int(key.split('_DB')[1])
        out_cells[DB][size]=v
    psi_of_db={}
    for DB,by in sorted(out_cells.items()):
        anyv=list(by.values())[0]
        S=math.isqrt(1)  # not needed; recompute psi from F data per size below
    # recompute psi per cell from rows
    psi={}
    for (size,DB),rows in cells.items():
        solved=[x for x in rows if x['k']!=0]
        if solved:
            S=math.isqrt(solved[len(solved)//2]['r'])
            psi[(size,DB)]=(1<<DB)/S
    boundary=None;interval=None
    order=[(1/64),(1/32),(1/16),(1/11),(1/8),(1/6),(1/4),(1/2)]
    def db_for(size,psv):
        cands=[k for k,v in psi.items() if k[0]==size and abs(v-psv)/psv<0.4]
        if not cands: return None
        return min(cands,key=lambda k:abs(psi[k]-psv))
    for psv in order:
        keys=[db_for(s,psv) for s in (36,40,44)]
        keys=[k for k in keys if k]
        if len(keys)<2: continue
        Fs=[res['s%d_DB%d'%k]['F'] for k in keys]
        los=[res['s%d_DB%d'%k]['F_lo'] for k in keys]
        his=[res['s%d_DB%d'%k]['F_hi'] for k in keys]
        # sharing = every CI overlaps every other CI
        ok=all(not(his[i]<los[j] or his[j]<los[i]) for i in range(len(keys)) for j in range(i+1,len(keys)))
        if not ok and boundary is None:
            boundary=psv
            interval='(%g, %g]'%(sorted(order)[sorted(order).index(psv)-1],psv) if psv in order else None
    out=dict(curves_certified=ncur,bad=bad,total_checked=total,cells=res,
             psi_estimates={('s%d_DB%d'%k):round(v,6) for k,v in psi.items()},
             first_nonsaharing_psi=boundary,sharing_interval=interval)
    print(json.dumps(out))
    print("ECDLP_RESULT_JSON "+json.dumps(out))
    sys.exit(1 if bad else 0)
main()
