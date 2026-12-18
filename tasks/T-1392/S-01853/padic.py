import math, random
def isprime(n): return n>1 and all(n%q for q in range(2,int(n**.5)+1))
def leg(v,p):
    v%=p; return 0 if v==0 else (1 if pow(v,(p-1)//2,p)==1 else -1)
def count(p,a,b): return p+1+sum(leg(x**3+a*x+b,p) for x in range(p))
def sqrtp(v,p):
    v%=p
    if p%4==3: return pow(v,(p+1)//4,p)
    for y in range(p):
        if y*y%p==v: return y
class Lift:
    """E: y^2=x^3+ax+b over Z/p^6 (a,b integer representatives in [0,p)), projective complete arithmetic (Renes-Costello-Batina Alg.1)."""
    def __init__(s,p,a,b,e=6):
        s.p,s.a,s.b,s.e=p,a,b,e; s.M=p**e; s.b3=3*b%s.M
        s.c5=2*a*pow(5,-1,s.M)%s.M     # 2a/5 (p>7)
    def add(s,P,Q):
        M=s.M;a=s.a;b3=s.b3
        X1,Y1,Z1=P;X2,Y2,Z2=Q
        t0=X1*X2%M;t1=Y1*Y2%M;t2=Z1*Z2%M
        t3=(X1+Y1)*(X2+Y2)%M-(t0+t1)
        t4=(X1+Z1)*(X2+Z2)%M-(t0+t2)
        t5=(Y1+Z1)*(Y2+Z2)%M-(t1+t2)
        Z3=(a*t4+b3*t2)%M
        X3=(t1-Z3)%M; Z3=(t1+Z3)%M
        Y3=X3*Z3%M
        t1=(3*t0+a*t2)%M
        t2=a*(t0-a*t2)%M
        t4=(b3*t4+t2)%M
        Y3=(Y3+t1*t4)%M
        X3=(t3*X3-t5*t4)%M
        Z3=(t5*Z3+t3*t1)%M
        return (X3,Y3,Z3)
    def mul(s,k,P):
        R=(0,1,0)
        for bit in bin(k)[2:]:
            R=s.add(R,R)
            if bit=='1': R=s.add(R,P)
        return R
    def oncurve(s,P):
        X,Y,Z=P;M=s.M
        return (Y*Y*Z-X**3-s.a*X*Z*Z-s.b*Z**3)%M==0
    def lift_point(s,x,y):
        """Hensel-lift (x,y) in E(F_p) (integer reps, y!=0) to y mod p^e with x fixed."""
        M=s.M;p=s.p;f=(x**3+s.a*x+s.b)%M;Y=y
        for _ in range(8):
            Y=(Y-(Y*Y-f)*pow(2*Y,-1,M))%M
        assert (Y*Y-f)%M==0 and Y%p==y%p
        return (x%M,Y,1)
    def t_of(s,P):
        X,Y,Z=P; assert Y%s.p!=0
        return (-X*pow(Y,-1,s.M))%s.M
    def flog(s,t,linear_only=False):
        M=s.M
        return (t+(0 if linear_only else s.c5*pow(t,5,M)))%M
