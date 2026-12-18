#!/usr/bin/env python3
"""T-1308 / R25.2: exact small-curve Frobenius-defect p-adic lift census.

For p=2^k-c (k=4..10,c odd <=31), all b with prime j=0 order r:
D(P)=[p]P-[t-1]P=[r]P in E(Z/p^2), t=p+1-r.  Lift x -> x+p*xk and Hensel-lift y.
For t!=1, test whether the formal parameter z=-XZ/Y of D(P) is a p-unit (v=1),
then whether zQ/zP mod p recovers n for Q=nP.  We never use n in detecting the lift;
n is only the correctness check."""
import json,math,sys
def isp(n):return n>1 and all(n%d for d in range(2,math.isqrt(n)+1))
def count_num(p,b):
 s=0
 for x in range(p):
  y=(x*x*x+b)%p
  if y:s+=1 if pow(y,(p-1)//2,p)==1 else -1
 return p+1+s
def first_point(p,b):
 for x in range(p):
  y2=(x*x*x+b)%p
  if y2==0:return (x,0)
  if pow(y2,(p-1)//2,p)==1:
   for y in range(p):
    if y*y%p==y2:return(x,y)
 raise RuntimeError

def addp(P,Q,p):
 if P is None:return Q
 if Q is None:return P
 x1,y1=P;x2,y2=Q
 if (x1-x2)%p==0:
  if (y1+y2)%p==0:return None
  m=3*x1*x1*pow(2*y1,-1,p)%p
 else:m=(y2-y1)*pow(x2-x1,-1,p)%p
 x3=(m*m-x1-x2)%p;return x3,(m*(x1-x3)-y1)%p
def mulp(k,P,p):
 R=None
 while k:
  if k&1:R=addp(R,P,p)
  P=addp(P,P,p);k>>=1
 return R
def jdbl(P,mod):
 X,Y,Z=P
 if Z==0 or Y==0:return (0,0,0)
 A=X*X%mod;B=Y*Y%mod;C=B*B%mod;S=4*X*B%mod;M=3*A%mod
 X3=(M*M-2*S)%mod;Y3=(M*(S-X3)-8*C)%mod;Z3=2*Y*Z%mod
 return X3,Y3,Z3
def jadd(P,Q,mod):
 X1,Y1,Z1=P;X2,Y2,Z2=Q
 if Z1==0:return Q
 if Z2==0:return P
 Z22=Z2*Z2%mod;Z12=Z1*Z1%mod;U1=X1*Z22%mod;U2=X2*Z12%mod
 S1=Y1*Z22%mod*Z2%mod;S2=Y2*Z12%mod*Z1%mod;H=(U2-U1)%mod;r=(S2-S1)%mod
 if H==0:return jdbl(P,mod) if r==0 else (0,0,0)
 HH=H*H%mod;HHH=HH*H%mod;V=U1*HH%mod
 X3=(r*r-HHH-2*V)%mod;Y3=(r*(V-X3)-S1*HHH)%mod;Z3=H*Z1%mod*Z2%mod
 return X3,Y3,Z3
def jmul(k,P,mod):
 Q=(0,0,0)
 while k:
  if k&1:Q=jadd(Q,P,mod)
  P=jdbl(P,mod);k>>=1
 return Q
def jneg(P,mod):return (P[0],(-P[1])%mod,P[2])
def liftx(P,b,p,xk):
 mod=p*p;x=(P[0]+xk*p)%mod;y=P[1]
 for _ in range(2): y=(y-(y*y-(x*x*x+b))*pow(2*y,-1,mod))%mod
 assert (y*y-x*x*x-b)%mod==0
 return (x,y,1)
def formal(R,mod,p):
 X,Y,Z=R
 if Y%p==0:return None
 return (-X*Z*pow(Y,-1,mod))%mod
def val(z,p):
 for v in range(3):
  if z%p==0:z//=p
  else:return v
 return 3

def main():
 ps=set()
 for k in range(4,11):
  for c in range(1,32,2):
   p=(1<<k)-c
   if isp(p) and p%3==1:ps.add(p)
 rows=[]; statistics={'t1':0,'nonanom_curves':0,'defect_v1':0,'attempts':0,'successes':0,'vge2':0,'v0':0,'formal_none':0}
 for p in sorted(ps):
  for b in range(1,p):
   r=count_num(p,b)
   if r<5 or not isp(r):continue
   t=p+1-r
   if t==1:statistics['t1']+=1;continue
   P=first_point(p,b)
   # all nontrivial points have order r because #E=r prime
   assert mulp(r,P,p) is None and P is not None
   statistics['nonanom_curves']+=1
   rec={'p':p,'k':p.bit_length(),'c':(1<<p.bit_length())-p,'b':b,'r':r,'t':t,'tests':[]}
   for xk in (0,1,2):
    for n in (3,5,7):
     if n>=r:continue
     Q=mulp(n,P,p); mod=p*p;PP=liftx(P,b,p,xk);QQ=liftx(Q,b,p,xk)
     dP=jadd(jmul(p,PP,mod),jneg(jmul((t-1)%r,PP,mod),mod),mod)
     dQ=jadd(jmul(p,QQ,mod),jneg(jmul((t-1)%r,QQ,mod),mod),mod)
     zP=formal(dP,mod,p);zQ=formal(dQ,mod,p)
     rec['tests'].append([xk,n,None if zP is None else (val(zP,p),None if zQ is None else val(zQ,p),zP,zQ)])
     statistics['attempts']+=1
     if zP is None or zQ is None:statistics['formal_none']+=1;continue
     vP,vQ=val(zP,p),val(zQ,p)
     if vP==1:statistics['defect_v1']+=1
     elif vP>=2:statistics['vge2']+=1
     else:statistics['v0']+=1
     if vP==1 and vQ==1:
      cand=(zQ//p)*pow((zP//p)%p,-1,p)%p
      if cand==n and mulp(cand,P,p)==Q:statistics['successes']+=1
   rows.append(rec)
 out={'ok':True,'range':{'k':[4,10],'c_odd':[1,31]},'primes':sorted(ps),'statistics':statistics,'rows':rows}
 json.dump(out,open('t1308_census.json','w'),separators=(',',':'))
 print(json.dumps({'ok':True,'primes':sorted(ps),'statistics':statistics,'curves':len(rows)},separators=(',',':')))
if __name__=='__main__':main()
