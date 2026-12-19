#!/usr/bin/env python3
"""T-1618 solve verifier (stdlib only): re-checks every reported k by [k]P == Q.
Reads all runs/cell_f*.txt; prints counts and exits nonzero on any failure.
"""
import glob, re, sys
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

def main():
    curves={}
    for line in open('curves.txt'):
        f=list(map(int,line.split()))
        curves[f[0]]=f
    insts={}
    for line in open('inst.txt'):
        f=list(map(int,line.split()))
        insts[f[0]]=f[1]
    Qcache={}
    total=0; bad=0; unsolved=0
    percell=defaultdict(lambda:[0,0])
    for path in sorted(glob.glob('runs/cell_f*.txt')):
        m=re.search(r'cell_f(\d+)_J(\d+)_DB(\d+)\.txt',path)
        for line in open(path):
            f=line.split()
            if len(f)!=12: continue
            gi=int(f[0]); k=int(f[2])
            cell=m.group(0)
            percell[cell][0]+=1
            if k==0:
                unsolved+=1; bad+=1; percell[cell][1]+=1; continue
            cid=insts[gi]
            _,p,b,r,Px,Py,beta,lam=curves[cid]
            if gi in Qcache: Q=Qcache[gi]
            else:
                Q=mul(insts[gi],(Px,Py),p); Qcache[gi]=Q
            R=mul(k,(Px,Py),p)
            if R!=Q: bad+=1; percell[cell][1]+=1
            total+=1
    print(f"verified={total} bad={bad} unsolved={unsolved}")
    for c,(n,b) in sorted(percell.items()):
        print(c, n, "bad", b)
    sys.exit(1 if bad else 0)

if __name__=='__main__':
    main()
