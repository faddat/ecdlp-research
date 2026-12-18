#!/usr/bin/env python3
"""Small-r executable checks for T-1298's two exceptional reductions.
Checks: (A) p=7,b=5 is a j=0 anomalous curve #E=7 and P=(3,2) has order 7;
(B) p=13,b=6, r=7 has kappa=ord_7(13)=2, #E(F_169)=147 and E[7] is full
(49 points) over F_169, with Frobenius eigenvalue 13 on a non-rational T.
Also prints the heuristic NFS-vs-G6 embedding-degree thresholds (not a proof)."""
import json,math

def isp(n): return n>1 and all(n%d for d in range(2,int(n**.5)+1))
def cnt(p,b):
 s=0
 for x in range(p):
  y=(x*x*x+b)%p
  if y: s+=1 if pow(y,(p-1)//2,p)==1 else -1
 return p+1+s

# F_p elliptic curve affine law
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

def anomalous_check():
 p=7;b=5;r=cnt(p,b);assert r==p and isp(p) and p%3==1
 pts=[None]+[(x,y) for x in range(p) for y in range(p) if (y*y-x*x*x-b)%p==0]
 assert len(pts)==7
 P=(3,2);assert mulp(7,P,p) is None and mulp(1,P,p)==P
 allpt=set(pts); assert all(mulp(k,P,p) in allpt for k in range(7))
 assert len({mulp(k,P,p) for k in range(7)})==7
 return {'p':p,'b':b,'r':r,'trace':p+1-r,'P':P,'all_group_points':len(pts)}

# F_{13^2}=F13[s]/(s^2-2)
p=13;d=2
def fa(a,b):return ((a[0]+b[0])%p,(a[1]+b[1])%p)
def fs(a,b):return ((a[0]-b[0])%p,(a[1]-b[1])%p)
def fm(a,b):return ((a[0]*b[0]+d*a[1]*b[1])%p,(a[0]*b[1]+a[1]*b[0])%p)
def fi(a):
 den=(a[0]*a[0]-d*a[1]*a[1])%p;z=pow(den,-1,p)
 return (a[0]*z%p,(-a[1])*z%p)
def fpow(a,n):
 r=(1,0)
 while n:
  if n&1:r=fm(r,a)
  a=fm(a,a);n>>=1
 return r
def addf(P,Q):
 if P is None:return Q
 if Q is None:return P
 x1,y1=P;x2,y2=Q
 if x1==x2:
  if fa(y1,y2)==(0,0):return None
  m=fm((3,0),fm(x1,x1));m=fm(m,fi(fa(y1,y1)))
 else:m=fm(fs(y2,y1),fi(fs(x2,x1)))
 x3=fs(fs(fm(m,m),x1),x2)
 return x3,fs(fm(m,fs(x1,x3)),y1)
def mulf(k,P):
 R=None
 while k:
  if k&1:R=addf(R,P)
  P=addf(P,P);k>>=1
 return R
def inbox(P):return P[0][1]==0 and P[1][1]==0

def embedding_check():
 b=6;r=cnt(p,b);assert r==7 and isp(r) and p%3==1
 t=p+1-r;assert pow(p,1,r)!=1 and pow(p,2,r)==1 # kappa=2
 # enumerate E(F13^2); q=169
 els=[(i,j) for i in range(p) for j in range(p)]
 pts=[]
 for x in els:
  f=fa(fm(fm(x,x),x),(b,0))
  for y in els:
   if fm(y,y)==f:pts.append((x,y))
 assert len(pts)+1==147 and 49==7*7
 assert (p*p+1-(t*t-2*p))==147
 # full E[7]: includes identity + 48 affine points
 seven=1+sum(1 for pt in pts if mulf(7,pt) is None)
 assert seven==49
 T=next(pt for pt in pts if mulf(7,pt) is None and not inbox(pt))
 assert mulf(7,T) is None and not inbox(T)
 piT=(fpow(T[0],13),fpow(T[1],13))
 assert piT==mulf(13,T)==mulf(6,T)
 return {'p':p,'b':b,'r':r,'trace':t,'kappa':2,'EFp2_order':147,'E7_points':seven,'T':T,'pi_T_eq_13T':True}

c=(64/9)**(1/3)
def L(p_bits,k):
 L=math.log(2**p_bits);return c*(k*L)**(1/3)*math.log(k*L)**(2/3)
def threshold(p_bits):
 L0=math.log(2**p_bits);return max([k for k in range(1,1000) if c*(k*L0)**(1/3)*math.log(k*L0)**(2/3) < .5*L0],default=0)

def main():
 a=anomalous_check();b=embedding_check()
 tab={str(k):threshold(k) for k in (24,28,32,40,48,64,96,128,256)}
 out={'ok':True,'anomalous':a,'embedding':b,'heuristic_kappa_critical':tab,
      'nfs_c':c,'g6_baseline':'sqrt(pi*r/12) expected elliptic-curve additions'}
 print(json.dumps(out,separators=(',',':')))
if __name__=='__main__':main()
