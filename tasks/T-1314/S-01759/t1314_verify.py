#!/usr/bin/env python3
"""T-1314 numeric kernel: zero-count bound and adaptive predicate-tree count on small curves."""
import json,math,itertools

def isp(n):return n>1 and all(n%d for d in range(2,math.isqrt(n)+1))
def add(P,Q,a,p):
 if P is None:return Q
 if Q is None:return P
 x1,y1=P;x2,y2=Q
 if (x1-x2)%p==0:
  if (y1+y2)%p==0:return None
  m=(3*x1*x1+a)*pow(2*y1,-1,p)%p
 else:m=(y2-y1)*pow(x2-x1,-1,p)%p
 x3=(m*m-x1-x2)%p;return x3,(m*(x1-x3)-y1)%p
def mul(k,P,a,p):
 R=None
 while k:
  if k&1:R=add(R,P,a,p)
  P=add(P,P,a,p);k>>=1
 return R
def countE(a,b,p):
 s=0
 for x in range(p):
  y2=(x*x*x+a*x+b)%p
  if y2:s+=1 if pow(y2,(p-1)//2,p)==1 else -1
 return p+1+s
def tree_bound(D,t,g2=False):
 C=2*D if g2 else 3*D
 return 1+sum(min(C,1<<(t-i)) for i in range(1,t+1))
def main():
 curves=[]
 for p in (5,7,11,13,17,19,23,29,31):
  for a in range(p):
   for b in range(p):
    if (4*a*a*a+27*b*b)%p==0:continue
    r=countE(a,b,p)
    if isp(r) and r>=5:
     # find generator
     P=next(((x,y) for x in range(p) for y in range(p) if (y*y-x*x*x-a*x-b)%p==0),None)
     if P and mul(r,P,a,p) is None:curves.append((p,a,b,r,P))
    # one example per p
    if any(c[0]==p for c in curves):break
   if any(c[0]==p for c in curves):break
 assert len(curves)>=4,curves
 maxzeros={}; checked=0
 for p,a,b,r,P in curves[:4]:
  pts=[(x,y) for x in range(p) for y in range(p) if (y*y-x*x*x-a*x-b)%p==0]
  for D in (1,2):
   mons=[(i,j) for i in range(D+1) for j in range(D+1-i)]
   # Exhaustive F_p^6 enumeration only at p=5,7; deterministic samples thereafter.
   if p<=7:
    vecs=itertools.product(range(p),repeat=len(mons)); ex=True
   else:
    import random
    rr=random.Random(1314+p); vecs=[tuple(rr.randrange(p) for _ in mons) for _ in range(1500)]; ex=False
   for co in vecs:
    if not any(co):continue
    vals=[sum(c*(x**i)*(y**j) for c,(i,j) in zip(co,mons))%p for x,y in pts]
    if all(v==0 for v in vals):continue
    z=sum(1 for v in vals if v==0)
    assert z<=3*D,(p,a,b,D,co,z)
    checked+=1
    maxzeros[str(D)]=max(maxzeros.get(str(D),0),z)
    # G2-invariant iff polynomial in x alone (i.e. coefficients with j>0 zero)
    if all(j==0 for j,c in zip(mons,co) if c%p):
      assert z<=2*D,(p,a,b,D,co,z)
 for D in (1,2,4,8):assert tree_bound(D,1)==2
 for t in range(1,7):
  for D in (1,2,4,8):
   assert tree_bound(D,t)<=1<<t
   assert tree_bound(D,t)<=1+3*D*t
 print(json.dumps({'ok':True,'curves_checked':len(curves[:4]),'polynomial_zero_counts_checked':checked,'max_zero_count_by_D':maxzeros,
   'tree_bounds_D1':[tree_bound(1,t) for t in range(1,7)],'tree_bounds_D2':[tree_bound(2,t) for t in range(1,7)],
   'curves':[[p,a,b,r] for p,a,b,r,P in curves[:4]]},separators=(',',':')))
if __name__=='__main__':main()
