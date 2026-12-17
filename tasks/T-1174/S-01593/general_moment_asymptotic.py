"""Leading degree and coefficient for the ordered factorial moment at equal threshold r."""
from collections import defaultdict
from fractions import Fraction
from math import comb, factorial, gcd


def falling(n,j):
    return comb(n,j)*factorial(j) if j<=n else 0


def path_constant(n,r):
    """Large-order term. The paths in this function have no repeated edge."""
    out=Fraction(0)
    for shared in (0,1):
        quota=r-shared
        states={(0,0,0):Fraction(1)}
        kinds=[(k,k,Fraction(1)) for k in range(1,quota+1)]
        for k in range(quota):
            kinds.extend([(k+1,k,Fraction(1,2)),(k,k+1,Fraction(1,2))])
        for rr,bb,weight in kinds:
            nxt=defaultdict(Fraction)
            for (a,b,u),value in states.items():
                k=0
                while a+k*rr<=quota and b+k*bb<=quota:
                    nxt[a+k*rr,b+k*bb,u+k]+=value*weight**k/factorial(k)
                    k+=1
            states=nxt
        out+=sum(v*falling(n,2*r+u) for (a,b,u),v in states.items() if a==b==quota)/2**shared
    return out


def square_constant(q,n,r):
    k=r//2
    if r%2==0:
        num=falling(n,2*r)
    else:
        num=(Fraction((q%2)*falling(n,2*r),2)+falling(n,2*r+1)+Fraction(falling(n,2*r+2),4))
    return Fraction(num,4**k*factorial(k))


def leading(q,n,r):
    """(power of q, coefficient); None denotes an identically zero moment on the subsequence."""
    assert n>=0 and r>=1
    if n<2*r:return None
    if r==1:return 2,Fraction(comb(n,2)**2)
    if r in (2,3):
        coeff=path_constant(n,r)+square_constant(q,n,r)
        if r==3: coeff+=Fraction(falling(n,6),6)
        return 4-2*r,coeff
    if n>2*r or r%2==0 or q%2:
        return 3-2*r+r//2,square_constant(q,n,r)
    # Odd r, q even, 2r vertices. Only complete cycles and possibly the split
    # shared edge fit. Order d>1 here is odd and semisimple.
    classes=[]
    for shared,allowed in ((0,q*q-1),(1,q-1)):
        quota=r-shared
        for d in range(2,quota+1):
            if quota%d or allowed%d: continue
            c=quota//d
            phi=sum(gcd(i,d)==1 for i in range(1,d+1))
            classes.append((c,Fraction(phi*factorial(2*r),2*(2*d)**c*factorial(c))))
    if not classes: return None
    c=max(x for x,_ in classes)
    return 3-2*r+c,sum(v for x,v in classes if x==c)


def exact_boundary(q,r):
    """Closed specialization of the graph-array moment to n=2r, without transfer matrices."""
    from conic_general_center_moments import prime_characteristic,pair_graphs
    total=0
    for signature,pairs in pair_graphs(q,prime_characteristic(q)).items():
        shared=any(kind=="shared" for kind,*_ in signature)
        cyclic=next(((size//2,count) for kind,size,_,count in signature if kind=="cycle"),None)
        for used in range(1+shared):
            quota=r-used
            if quota==0: total+=pairs
            elif cyclic:
                d,count=cyclic
                if quota%d==0: total+=pairs*comb(count,quota//d)
    return Fraction(total,comb(q+1,2*r))


if __name__=="__main__":
    from conic_general_center_moments import moment_totals
    tests=0
    for q in (5,7,8,9,11,13,16,17,19,25,27,32):
        for r in range(1,min(6,(q+1)//2)+1):
            n=2*r
            den,_,_,num=moment_totals(q,[n],r)[n]
            assert exact_boundary(q,r)==Fraction(num,den)
            if leading(q,n,r) is None: assert num==0
            tests+=1
    assert all(path_constant(n,1)==comb(n,2)**2 for n in range(2,11))
    assert leading(101,7,3)==(-2,10290)
    assert leading(64,7,3)==(-2,9660)
    assert leading(2**9,10,5) is None
    assert leading(2**10,10,5)[0]==-6
    print({"boundary_checks":tests,"leading_n7_r3_odd":10290,"leading_n7_r3_even":9660})
